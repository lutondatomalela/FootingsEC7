"""Common candidate sizing on complete, verified concomitant cases.

This is the existing preliminary My/ELS/Vz–T and plate-moment screen, NOT
an integral STR verification. Projection is exact for these observables only;
it cannot replace the original MEF fields for punching, regions D or other
resistance mechanisms. Inputs to the archival audit must first pass the
original solver's physical checkpoint identity checks.
"""
from dataclasses import replace
from math import cos,sin,radians,isfinite
from collections import Counter
from .variant_coverage import compare_variant_ids
from .beam_span_actions import beam_action_points


def project_case(case,config):
    """Retain *actual* signed shell rows governing each direction of the
    existing moment/shear screens. Never synthesize a simultaneous vector.
    Beam actions (including in-span sections) are retained without reduction.
    """
    if case.status!='VERIFICAR' or not case.pads:raise ValueError('Resposta numérica não aceite.')
    angles={p['name']:radians(p.get('angle_deg',0.)) for p in config.get('members',[])}
    maxima={}
    for e in case.plate_elements:
        name=e['pad'];a=angles.get(name,0.);u,v=cos(a),sin(a)
        x,y,t=(float(e[k]) for k in ('Mxx_kNm_m','Myy_kNm_m','Mxy_kNm_m'))
        if not all(isfinite(w) for w in (x,y,t)):raise ValueError('Momento de placa inválido.')
        mxy=(y-x)*u*v+t*(u*u-v*v)
        measures={'mx':abs(x*u*u+y*v*v+2*t*u*v)+abs(mxy),'my':abs(x*v*v+y*u*u-2*t*u*v)+abs(mxy)}
        if 'Vx_kN_m' in e and 'Vy_kN_m' in e:
            qx,qy=e['Vx_kN_m'],e['Vy_kN_m'];measures.update(vx=abs(qx*u+qy*v),vy=abs(-qx*v+qy*u))
        for k,w in measures.items():
            if not isfinite(w):raise ValueError('Resultante de placa inválida.')
            if (name,k) not in maxima or w>maxima[name,k][0]:maxima[name,k]=(w,e)
    selected={}
    for _,e in maxima.values():
        key=e['pad'],e['element'];selected.setdefault(key,{k:e[k] for k in ('pad','element','Mxx_kNm_m','Myy_kNm_m','Mxy_kNm_m','Vx_kN_m','Vy_kN_m') if k in e})
    # Match the original ordering in the case of ties in an envelope.
    rows=[selected[e['pad'],e['element']] for e in case.plate_elements if (e['pad'],e['element']) in selected]
    return replace(case,plate_elements=rows,contact_points=[],applied_loads=[],horizontal_audit={},plate_sections=[],rib_profiles=[],rib_plate_pairs=[],subdomain_balance=[],nodal_equilibrium={},conforming_cuts=[],physical_section_audit=[],local_control_volumes=[])


def coverage_by_element(cases,config):
    """No element is complete just because the case list is complete.
    In particular, adaptive/merged shells can have no eligible plate fields.
    """
    count=Counter();expected=Counter(c.kind for c in cases);invalid=[]
    for c in cases:
        if c.status!='VERIFICAR' or not c.pads:continue
        names={e['pad'] for e in c.plate_elements}
        for name in names:count['plate',name,c.kind]+=1
        beams=Counter(b.get('name') for b in c.beam_actions)
        for b in c.beam_actions:
            n=b.get('name')
            if beams[n]!=1 or b.get('internal_rib') or not b.get('span_sections'):
                invalid.append((c.case,n));continue
            p=beam_action_points(b)
            if not p or any(len(a)!=6 or not all(isfinite(x) for x in a) for a,_ in p):invalid.append((c.case,n));continue
            count['beam',n,c.kind]+=1
    rows=[]
    for kind,group in [('plate','members'),('beam','beams')]:
        for r in config.get(group,[]):
            name=r.get('name') if kind=='beam' else r['name'];found={k:count[kind,name,k] if name else 0 for k in expected}
            rows.append(dict(element=name,kind=kind,expected=dict(expected),found=found,complete=bool(expected and found==dict(expected))))
    return rows,invalid


def apply_element_coverage(result,config):
    rows,invalid=coverage_by_element(result.cases,config)
    from .plate_field_coverage import physical_coverage
    physical=physical_coverage(result,config)
    if physical is not None:
        result.mesh_audit['plate_field_coverage']=physical
        rows=physical['nominal']+[r for r in rows if r['kind']=='beam']
    individual=result.mesh_audit.get('individual_design')
    if individual:
        zones=individual.get('zone_coverage',[])
        nominal=[dict(element=z['members'][0],kind='plate',physical_plate=z['physical'],expected=z['expected'],found=z['found'],complete=z['complete'],reason='Cobertura da zona exclusiva; zona comum sem crédito resistente.',design_eligible=False) for z in zones if not z['common']]
        if physical is not None:physical['nominal']=nominal
        rows=nominal+[r for r in rows if r['kind']=='beam']
    lookup={(r['element'],r['kind']):r for r in rows}
    for r in result.design_screen:
        s=r.get('section','');kind='beam' if s.startswith('Viga') else 'plate' if (s.startswith(('x —','y —')) or r.get('face')) else None
        if kind is None:continue
        evidence=lookup.get((r['element'],kind))
        r['element_case_coverage']=evidence
        if not evidence or not evidence['complete']:
            r['complete']=False;r['reason']=r.get('reason','')+' '+(evidence.get('reason') if evidence and evidence.get('reason') else 'Recuperação dos esforços do elemento incompleta nas variantes solicitadas.')
    return rows,invalid


def evaluate(cases,expected_ids,config,entries,project):
    """All variants in one selection; recompute the existing candidate checks.
    Do not merge candidates dimensioned on partial case sets.
    """
    from .foundation_network import NetworkResult
    from .network_design_screen import design_screen
    from .network_design_checks import candidate_checks
    cases=list(cases);identity=compare_variant_ids(expected_ids,[(c.case,c.kind) for c in cases])
    if not identity['variant_identity_ok'] or any(c.status!='VERIFICAR' or not c.pads for c in cases):raise ValueError(f'Envolvente comum bloqueada: {identity}')
    if not any(c.kind=='ELU' for c in cases) or not any(c.kind=='ELS_QP' for c in cases) or not any(c.kind=='ELS_C' for c in cases):raise ValueError('ELU, ELS QP e ELS característicos obrigatórios.')
    result=NetworkResult(config.get('name','Modelo'),cases)
    result.design_screen=design_screen(result,config,entries,project)
    coverage,invalid=apply_element_coverage(result,config)
    candidate_checks(result,config,project)
    return dict(status='COMPARAÇÕES COMUNS — NÃO DIMENSIONAMENTO INTEGRAL',identity=identity,element_coverage=coverage,invalid_beam_actions=invalid,design_screen=result.design_screen,checks=[dict(case=c.case,kind=c.kind,checks=c.horizontal_audit.get('ec2_candidate_checks',[])) for c in cases],limitations='Flexão simples My/ELS/Vz–T e corte de placa por médias Gauss. Não cobre todas as secções, punçoamento, interação N–My–Mz/Vy, aço longitudinal de torção, amarração, regiões D ou GEO.')
