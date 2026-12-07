"""Reassess common beam candidates using pinned reference actions, not a new MEF.
The catalogue is the existing single symmetric layer per face. Keep ELS and
preliminary checks, then test all recovered ELU sections with the new biaxial
and longitudinal reserve comparison. No anchorage/regions D or STR approval.
"""
import argparse,json,sys,hashlib,os
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from footingsec7.data import ProjectData,VERSION
from footingsec7.reference_lock import require_reference
from footingsec7.network_beam_search import choose_beam_candidate
from footingsec7.section_biaxial import check_candidate_biaxial
from footingsec7.beam_longitudinal_reserve import longitudinal_reserve
from footingsec7.beam_span_actions import beam_action_points
from footingsec7.variant_coverage import compare_variant_ids

def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('project',type=Path);p.add_argument('projection',type=Path);p.add_argument('envelope',type=Path);p.add_argument('audit',type=Path);p.add_argument('output',type=Path);a=p.parse_args()
    pr=json.loads(a.projection.read_text());e=json.loads(a.envelope.read_text());audit=json.loads(a.audit.read_text());require_reference(pr['reference_version'],pr['reference_code_digest']);require_reference(e['reference_version'],e['reference_code_digest']);require_reference(audit['reference_version'],audit['reference_code_digest'])
    if pr['input_sha256']!=digest(a.project) or e['projection_sha256']!=digest(a.projection) or audit['projection_sha256']!=digest(a.projection) or audit['envelope_sha256']!=digest(a.envelope):raise ValueError('Origem não coincide.')
    if not compare_variant_ids([(r['case'],r['kind']) for r in pr['inventory']],[(r['case'],r['kind']) for r in pr['cases']])['variant_identity_ok']:raise ValueError('Conjunto de variantes incompleto.')
    project=ProjectData.from_dict(json.loads(a.project.read_text(encoding='utf-8-sig')));mat,geo=project.materials,project.geometry;cover=geo.c_nom;out=[]
    for b in pr['config']['beams']:
        name=b['name'];c=next(r for r in e['design_screen'] if r['element']==name and r['section'].startswith('Viga'));s=audit['summary'][name];record=dict(beam=name,previous_bars=c['bars'],previous_stirrups=c['stirrups'],previous_screen=c['screen_utilization'],expected_points=s['points']);out.append(record)
        if c['screen_utilization']>1+1e-9:
            record.update(status='SEM CANDIDATO FAVORÁVEL NA TRIAGEM ORIGINAL',reason='A pesquisa original do mesmo catálogo já não encontrou disposição favorável My/ELS/Vy–Vz–T. Não é prova de impossibilidade da secção.');continue
        if s['all_screens_satisfied']==s['points']:
            record.update(status='MANTER CANDIDATO — COMPARAÇÕES SATISFEITAS',candidate=c,checked_points=s['points']);continue
        bykind={}
        for case in pr['cases']:
            beam=next(v for v in case['beam_actions'] if v['name']==name)
            bykind.setdefault(case['kind'],[]).extend((case['case'],where,list(acts)) for acts,where in beam_action_points(beam))
        el=bykind['ELU'];qp=bykind['ELS_QP'];els=[v for k,g in bykind.items() if k.startswith('ELS') for v in g];assert len(el)==s['points']
        cat=choose_beam_candidate([v[2] for v in el],[v[2] for v in qp],[v[2] for v in els],b['b'],b['h'],cover,geo,mat,return_catalogue=True)
        # Always check the previously failed positions first, then all the
        # remaining actual concomitant actions. No sample-only acceptance.
        previous=[r for r in audit['rows'] if r['beam']==name];bad={(r['case'],r['section']['section']+' (x='+format(r['section']['x_m'],'.6g')+' m)') for r in previous if not r.get('nm_satisfied') or not r.get('reserve',{}).get('passed') or r['reserve']['concrete_screen']>1+1e-9 or r['reserve']['stirrup_ratio']>1+1e-9}
        order=sorted(el,key=lambda x:(0 if x[:2] in bad else 1,-abs(x[2][4])-abs(x[2][5])-abs(x[2][3])))
        print(name,'catálogo',len(cat),flush=True);record['catalogue_count']=len(cat);attempts=[];record['attempts']=attempts
        for candidate in cat:
            checks=0;failure=None
            for case,where,actions in order:
                checks+=1
                try:
                    v=check_candidate_biaxial(b,candidate,cover,mat,actions);q=longitudinal_reserve(b,candidate,cover,mat,actions,v)
                    if not q['passed'] or q['concrete_screen']>1+1e-9 or q['stirrup_ratio']>1+1e-9:
                        failure=dict(case=case,section=where,actions=actions,reason='Comparação biaxial ou reserva não demonstrada.',nm_satisfied=all(r['equilibrium_ok'] and r['strain_domain_ok'] for r in v['checks']),reserve_satisfied=q['passed']);break
                except (ValueError,TypeError,KeyError,ArithmeticError) as exc:failure=dict(case=case,section=where,reason=str(exc));break
            attempts.append(dict(bars=candidate['bars'],stirrups=candidate['stirrups'],checked=checks,failure=failure))
            if failure is None:
                record.update(status='NOVO CANDIDATO — COMPARAÇÕES SATISFEITAS',candidate=candidate,checked_points=checks);break
        else:record.update(status='NENHUM CANDIDATO DEMONSTRADO NO CATÁLOGO',reason='Camada simétrica única por face e triagens disponíveis. Não demonstra impossibilidade de outra disposição física.')
        print(name,record['status'],len(attempts),flush=True)
    result=dict(reference_version=pr['reference_version'],reference_code_digest=pr['reference_code_digest'],postprocess_version=VERSION,projection_sha256=digest(a.projection),envelope_sha256=digest(a.envelope),audit_sha256=digest(a.audit),beams=out,scope='Revisão comum de armaduras; não adotadas automaticamente. ELS My e triagem de betão/estribos do método original, N–My–Mz e reserva longitudinal em todos os pontos recuperados. Amarração, regiões D e interação integral por verificar.')
    tmp=a.output.with_suffix('.tmp');tmp.write_text(json.dumps(result,ensure_ascii=False,allow_nan=False,indent=2));os.replace(tmp,a.output)
if __name__=='__main__':main()
