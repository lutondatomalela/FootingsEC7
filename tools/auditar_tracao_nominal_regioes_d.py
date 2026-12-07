"""Offline nominal-end screening from archived signed actions and hypothetical hooks."""
import argparse,hashlib,json,sys
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from footingsec7.data import VERSION
from footingsec7.reference_lock import require_reference
from footingsec7.joint_nominal_tension import nominal_actions,tension_lower_bound,relaxed_bar_equilibrium


def run(implantation,equilibrium,sections,hooks):
    for r in (implantation,equilibrium):require_reference(r['reference_version'],r['reference_code_digest'])
    for k in ('input_sha256','projection_sha256'):
        if implantation[k]!=equilibrium[k]:raise ValueError('Proveniência divergente.')
    if hooks['input_sha256']!=implantation['input_sha256'] or hooks['reference_version']!=implantation['reference_version'] or hooks['adopted'] is not False:raise ValueError('Arquivo de dobras incompatível.')
    geo={(j['member'],p['beam'],p['side']):p for j in implantation['joints'] for p in j['ports']}
    expected={(m,k,s,c) for m,k,s in geo for c in [f'{i} {v}' for i in [*range(101,118),*range(201,217)] for v in ('C1 G_fav','C1 G_unf','C2 G_A2')]}
    archived={}
    for r in equilibrium['rows']:
        if not r['passed'] or r['kind']!='ELU':raise ValueError('Equilíbrio original não confirmado.')
        for p in r['incident_beams']:
            key=(r['member'],p['beam'],p['side'],r['case'])
            if key in archived:raise ValueError('Torsor repetido.')
            archived[key]=p
    if set(archived)!=expected or len(geo)!=6:raise ValueError('Cobertura original incompleta.')
    section_map={}
    for r in sections:
        key=tuple(r[k] for k in ('member','beam','side','case'))
        if key in section_map or key not in archived:raise ValueError('Secção repetida/desconhecida.')
        p=archived[key]; w=np.array(r['source_wrench'],float)
        if not np.allclose(w,p['force_moment_at_node'],rtol=0,atol=1e-8):raise ValueError('Torsor divergente.')
        xyz=np.asarray(r['xyz_m'],float);f=np.asarray(r['forces_kN'],float);o=np.array([*p['xy_m'],0.])
        if xyz.shape!=(4,3) or f.shape!=(4,3) or not np.allclose(xyz.mean(axis=0),o,rtol=0,atol=1e-8) or not np.allclose(np.r_[f.sum(axis=0),np.cross(xyz-o,f).sum(axis=0)],w,rtol=0,atol=1e-8):raise ValueError('Equivalência nominal divergente.')
        section_map[key]=w
    if set(section_map)!=expected:raise ValueError('Cobertura nominal incompleta.')
    out=[]
    for key,w in sorted(section_map.items()):
        p=geo[key[:3]];b,h=p['beam_width_m'],p['beam_height_m'];a=nominal_actions(w,p['span_direction_xy'])
        out.append(dict(member=key[0],beam=key[1],side=key[2],case=key[3],**a,tension_lower_bound_kN=tension_lower_bound(a['N_kN'],a['Mt_kNm'],a['Mz_kNm'],b,h)))
    trials=[]; seen=set()
    for r in hooks['rows']:
        ident=(r['member'],r['beam'],r['phi_mm'],r['spacing_mm'])
        if ident in seen:raise ValueError('Configuração repetida.')
        seen.add(ident);p=[p for k,p in geo.items() if k[:2]==ident[:2] and p['role']=='outra viga incidente']
        if len(p)!=1:raise ValueError('Viga de estudo inválida.')
        p=p[0]; b,h=p['beam_width_m'],p['beam_height_m'];g=r['centered_study'];group=g['group']
        trial=dict(member=ident[0],beam=ident[1],phi_mm=ident[2],spacing_mm=ident[3],adopted=False)
        if group is None:trials.append(dict(**trial,status='SEM TRAJETO NO MODELO ANTERIOR',cases=[]));continue
        rows=g['rows']; paths=group['paths']; z=h/2-g['z_start_mm']/1000
        if len(rows)!=group['count'] or len(paths)!=len(rows) or z<=0:raise ValueError('Geometria de camada inconsistente.')
        # Optimistic reflection: no credit of actual simultaneous installation.
        bars=[(rr['offset_mm']/1000,sign*z,path['force_limit_kN']) for sign in (-1,1) for rr,path in zip(rows,paths)]
        cases=[]
        for a in out:
            if (a['member'],a['beam'])!=ident[:2]:continue
            v=relaxed_bar_equilibrium(a['N_kN'],a['Mt_kNm'],a['Mz_kNm'],b,h,bars)
            cases.append(dict(case=a['case'],**v))
        if len(cases)!=99:raise ValueError('Casos incompletos.')
        worst=max(cases,key=lambda q:q['min_peak_ratio'])
        trials.append(dict(**trial,status='INSUFICIENTE NO MODELO NOMINAL RELAXADO' if not worst['relaxed_within_limits'] else 'POR VERIFICAR — MODELO RELAXADO',bars=bars,case_count=len(cases),within_limits=sum(c['relaxed_within_limits'] for c in cases),max_ratio=worst['min_peak_ratio'],governing_case=worst['case'],cases=cases))
    if len(trials)!=36:raise ValueError('Catálogo incompleto.')
    return dict(version=VERSION,input_sha256=implantation['input_sha256'],projection_sha256=implantation['projection_sha256'],reference_version=implantation['reference_version'],nominal_cases=out,trials=trials,adopted=False,ec2_design_eligibility='NÃO',scope='Secção nominal centrada no nó MEF, não face resistente. Compressão ilimitada nos cantos, sem tração do betão, sem corte/torção e sem compatibilidade. Duas camadas espelhadas hipotéticas, sem montagem nem transferência de forças comprovadas. Nenhum resultado é resistência ou reprovação regulamentar da ligação.')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('implantation','equilibrium','sections','hooks','output'):p.add_argument(k,type=Path)
    a=p.parse_args();paths=[a.implantation,a.equilibrium,a.sections,a.hooks];data=[json.loads(p.read_bytes()) for p in paths]
    if data[3]['implantation_sha256']!=hashlib.sha256(paths[0].read_bytes()).hexdigest():raise ValueError('Implantação não coincide com arquivo de dobras.')
    r=run(*data);r['source_sha256']={k:hashlib.sha256(v.read_bytes()).hexdigest() for k,v in zip(('implantation','equilibrium','sections','hooks'),paths)}
    a.output.write_text(json.dumps(r,ensure_ascii=False,allow_nan=False,indent=2));print(len(r['nominal_cases']),len(r['trials']),sum(len(t['cases']) for t in r['trials']))
