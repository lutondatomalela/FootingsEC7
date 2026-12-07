"""Inventory of exact wall, column and beam-end demands for D-regions.
No assumed resistant topology, no guessed anchorage, no strength approval.
Rebuilds source actions with the frozen reference catalog; beam forces from
verified projection. The original OpenSees solver is not called here.
"""
import argparse,csv,importlib.util,json,sys,os
from pathlib import Path
from hashlib import sha256
from math import hypot,isfinite


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('reference_program',type=Path);p.add_argument('project',type=Path);p.add_argument('reference_config',type=Path);p.add_argument('projection',type=Path);p.add_argument('output',type=Path);p.add_argument('--scenario',choices=['A','B'],required=True);a=p.parse_args()
    root=Path(__file__).resolve().parents[1];sys.path.insert(0,str(a.reference_program.resolve()))
    from footingsec7.data import ProjectData,VERSION
    from footingsec7.response_checkpoint import code_digest
    from footingsec7.scenario_audit import paired_configs
    from footingsec7.network_catalog import solve_registered_network
    from footingsec7.variant_coverage import compare_variant_ids
    from footingsec7 import network_opensees3d
    lock_spec=importlib.util.spec_from_file_location('reference_lock',root/'footingsec7/reference_lock.py');lock=importlib.util.module_from_spec(lock_spec);lock_spec.loader.exec_module(lock);lock.require_reference(VERSION,code_digest())
    pr=json.loads(a.projection.read_text());lock.require_reference(pr['reference_version'],pr['reference_code_digest']);raw=a.project.read_bytes()
    if sha256(raw).hexdigest()!=pr['input_sha256']:raise ValueError('Projeto de origem não coincide.')
    project=ProjectData.from_dict(json.loads(raw.decode('utf-8-sig')));ref=json.loads(a.reference_config.read_text());cfgs={('B' if k=='B' else c['members'][0]['name'] if len(c['members'])==1 else 'A'):c for k,c in paired_configs(ref)};cfg=cfgs[a.scenario];cfg.update(contact_policy='Contact3D',mesh_nx=12,mesh_ny=12,auto_mesh_recovery=False,recover_plate_sections=True)
    if cfg!=pr['config']:raise ValueError('Configuração de origem não coincide.')
    out=[];by={r['name']:r for r in project.foundation_registry};expected=[(r['case'],r['kind']) for r in pr['inventory']]
    if len(set(expected))!=len(expected) or not compare_variant_ids(expected,[(r['case'],r['kind']) for r in pr['cases']])['variant_identity_ok']:raise ValueError('Inventário inconsistente.')
    class Done(Exception):pass
    def capture(*args,**kwargs):
        sources=kwargs['spatial_actions'];seen=set()
        for s in sources:
            if s.shape not in ('point','line'):continue
            if (s.case,s.kind) not in expected:raise ValueError('Fonte de combinação inesperada.')
            key=s.case,s.kind,s.pad,s.source
            if key in seen:raise ValueError('Fonte repetida: '+str(key))
            seen.add(key)
            thick=None;length=None
            if s.shape=='line':
                length=hypot(s.x2-s.x1,s.y2-s.y1)
                if length<=0:raise ValueError('Troço de parede degenerado.')
                ext=by[s.pad]['extended']
                if s.source.startswith('REACAO_LINEAR:'):
                    idx=int(s.source.rsplit(':SEG',1)[1])-1;wall=ext['walls'][idx]
                    if s.source.split(':')[1]!=str(wall['source_id']):raise ValueError('Troço não corresponde à parede declarada.')
                    thick=float(wall['thickness'])
                elif s.source.startswith('REACAO_LINEAR_UNIFORME:'):thick=float(ext['wall_thickness'])
                if thick is not None and (not isfinite(thick) or thick<=0):raise ValueError('Espessura física inválida.')
            out.append(dict(case=s.case,kind=s.kind,element=s.pad,source=s.source,shape=s.shape,x1_m=s.x1,y1_m=s.y1,x2_m=s.x2 if s.shape=='line' else None,y2_m=s.y2 if s.shape=='line' else None,length_m=length,wall_thickness_m=thick,wall_face_nominal_area_m2=length*thick if length and thick else None,Fx_kN=s.Hx_kN,Fy_kN=s.Hy_kN,Fz_kN=-s.N_kN,Mx_kNm=-s.Mx_kNm,My_kNm=s.My_kNm,Mz_kNm=s.Mz_kNm,origin='Centro físico da fonte, plano de referência das cascas; momentos de origem por confirmar.'))
        raise Done
    solve0=network_opensees3d.solve_network_opensees;network_opensees3d.solve_network_opensees=capture
    try:solve_registered_network(cfg,project.foundation_registry,project)
    except Done:pass
    finally:network_opensees3d.solve_network_opensees=solve0
    if not out:raise ValueError('Sem fontes espaciais recuperadas.')
    for c in pr['cases']:
        for b in c['beam_actions']:
            if b['internal_rib']:raise ValueError('Nervura interna: ações compostas indisponíveis.')
            for end,side in [('A','start'),('B','end')]:
                f=b['global_force_'+end];xy=b['global_'+end]
                if len(f)!=6 or not all(isfinite(x) for x in f):raise ValueError('Torsor de ligação inválido.')
                out.append(dict(case=c['case'],kind=c['kind'],element=b[side],source=b['name']+'/'+end,shape='beam_end',x1_m=xy[0],y1_m=xy[1],x2_m=None,y2_m=None,length_m=None,wall_thickness_m=None,wall_face_nominal_area_m2=None,**dict(zip(('Fx_kN','Fy_kN','Fz_kN','Mx_kNm','My_kNm','Mz_kNm'),[-x for x in f])),origin='Ação da viga sobre a placa: oposto das forças globais resistentes do elemento, no ponto de ligação.'))
    # All source identities must exist in every variant; no missing demand
    # can be interpreted as a zero. Case coverage, not topology approval.
    groups={}
    for r in out:
        k=(r['element'],r['source'],r['shape']);groups.setdefault(k,[]).append((r['case'],r['kind']))
    bad=[k for k,v in groups.items() if not compare_variant_ids(expected,v)['variant_identity_ok']]
    if bad:raise ValueError('Cobertura de fontes incompleta: '+str(bad[:5]))
    a.output.parent.mkdir(exist_ok=True,parents=True);tmp=a.output.with_suffix('.tmp')
    with tmp.open('w',encoding='utf-8-sig',newline='') as f:w=csv.DictWriter(f,fieldnames=list(out[0]));w.writeheader();w.writerows(out)
    os.replace(tmp,a.output)
    summary=dict(reference_version=VERSION,reference_code_digest=code_digest(),input_sha256=pr['input_sha256'],projection_sha256=sha256(a.projection.read_bytes()).hexdigest(),csv_sha256=sha256(a.output.read_bytes()).hexdigest(),cases=len(expected),sources_by_type={k:sum(g[2]==k for g in groups) for k in ('line','point','beam_end')},rows=len(out),scope='Inventário de ações para futuras regiões D. As áreas de parede são nominais, não áreas resistentes de escoras/nós. Não representa torsor de fronteira de volume fechado nem dimensionamento STM; armaduras/amarração e equivalência física continuam pendentes.')
    a.output.with_suffix('.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2));print(summary,flush=True)
if __name__=='__main__':main()
