"""Common-zone diagnostics for already selected nominal reinforcement.

Each member's base cage is an ALTERNATIVE over the one physical common zone.
No superposition of capacities, reassignment of soil loads, P99 reduction,
local reinforcement credit, implied bar continuation or adoption. Peak
uniaxial N-M is an additional sampled comparison, not a complete shell
membrane/flexure interaction check. Actual bar phases, relative levels and
anchorage are unknown; a numerical pass is never a common-zone solution.
"""
from collections import Counter,defaultdict
from dataclasses import replace
from itertools import combinations
from math import fsum,isfinite,radians

SCOPE='Zona comum única: gaiolas de base alternativas, RAW/Gauss em eixos de cada membro; sem soma de resistência, sem crédito de reforço local, sem adoção.'


def common_member_demands(zone,weighted_rows,members,case,kind):
    from .individual_plate_design import FACES,FIELDS,local_resultants,wood_armer_shell
    if len(zone['members'])<2 or not weighted_rows:raise ValueError('Zona comum vazia ou sem múltiplos membros.')
    if len({e['element'] for e,w in weighted_rows})!=len(weighted_rows) or any(not isfinite(w) or w<=0 or e['pad']!=zone['physical'] for e,w in weighted_rows):raise ValueError('Propriedade/área de zona comum inválida.')
    area=fsum(w for _,w in weighted_rows)
    if abs(area-zone['geometry'].area)>max(1e-8,1e-7*area):raise ValueError('Área da zona comum não conservada.')
    # Full intersecting-cell Gauss extremes are a conservative sampling
    # reference, not a claim that the Gauss point lies in the clipped zone.
    raw=[]
    for e,w in weighted_rows:
        raw.append((e['element'],-1,tuple(float(e[k]) for k in FIELDS)))
        gp=e['global_gauss']
        if len(gp)!=4:raise ValueError('Campo Gauss incompleto.')
        raw.extend((e['element'],j,tuple(g)) for j,g in enumerate(gp))
    out=[]
    for member in sorted(zone['members']):
        angle=float(members[member].get('angle_deg',0.));samples=[]
        for tag,j,g in raw:
            local=local_resultants(g,radians(angle));wa=wood_armer_shell(*local[3:6]);samples.append((tag,j,local,wa))
        for i,face in enumerate(FACES):
            peak=lambda rr:max(rr,key=lambda v:(v[3][i],-v[0],-v[1]))
            mean=peak(v for v in samples if v[1]==-1);gauss=peak(v for v in samples if v[1]>=0);gov=peak((mean,gauss))
            out.append(dict(zone=zone['id'],physical=zone['physical'],element=member,face=face,case=case,kind=kind,angle_deg=angle,area_m2=area,raw=mean[3][i],raw_tag=mean[0],gauss_raw=gauss[3][i],gauss_tag=gauss[0],gauss_index=gauss[1],MEd=gov[3][i],governing_tag=gov[0],governing_gauss_index=None if gov[1]==-1 else gov[1],concomitant=gov[2],design_eligible=False))
    return out


def _base(row,h):
    if row is None or row.get('complete') is not True:return None
    a=row.get('base_candidate')
    if not a:return None
    keys=('As_mm2_m','d_mm','diameter_mm','spacing_mm','MRd_kNm_m')
    if not all(isinstance(a.get(k),(float,int)) and not isinstance(a[k],bool) and isfinite(a[k]) and a[k]>0 for k in keys) or a['d_mm']>=h or a['spacing_mm']<=a['diameter_mm']:
        raise ValueError('Armadura de base inválida.')
    return a


def screen_peak(row,stats,faces,geo,mat,*,scope=SCOPE):
    from .data import Reinforcement
    from .calc import _crack_width
    from .section_nm import nm_capacity
    h=geo.h*1000.;face=stats['face'];kind=stats['kind'];M=stats['MEd'];r={**stats,'scope':scope,'base_comparison':'POR VERIFICAR','nm_status':'NÃO AVALIÁVEL','design_eligible':False,'adopted':False}
    try:
        if not isfinite(M) or M<0:raise ValueError('Solicitação RAW inválida.')
        a=_base(row,h)
        if a is None:raise ValueError('Face sem candidato de base completo.')
        r.update(As_mm2_m=a['As_mm2_m'],d_mm=a['d_mm'],diameter_mm=a['diameter_mm'],spacing_mm=a['spacing_mm'],candidate_cage_compatible=bool(row.get('candidate_cage_compatible')))
        if kind=='ELU':
            r.update(MRd_kNm_m=a['MRd_kNm_m'],utilization=M/a['MRd_kNm_m'])
        else:
            rebar=Reinforcement(face,M,0.,0.,0.,a['diameter_mm'],a['spacing_mm'],a['As_mm2_m'],a['d_mm'],0.,0.,0.)
            c=_crack_width(M,rebar,geo,mat,kind=='ELS_QP');u=max(c['sigma_s_MPa']/(mat.steel_stress_limit_ratio*mat.fyk),c['sigma_c_MPa']/(mat.concrete_stress_limit_ratio*mat.fck),c['wk_mm']/mat.crack_width_limit_mm if kind=='ELS_QP' else 0.)
            r.update(wk_mm=c['wk_mm'],sigma_s_MPa=c['sigma_s_MPa'],sigma_c_MPa=c['sigma_c_MPa'],utilization=u,wk_limit_applied=kind=='ELS_QP',els_scope='Flexão simples equivalente; tensões de membrana/fendilhação biaxial não abrangidas.')
            # Keep unfavorable numerical comparisons, but never present an
            # extrapolated elastic crack formula as a physical crack prediction.
            r['els_stress_limits_satisfied']=bool(c['sigma_s_MPa']<=mat.steel_stress_limit_ratio*mat.fyk and c['sigma_c_MPa']<=mat.concrete_stress_limit_ratio*mat.fck)
            r['elastic_reference_exceeded']=bool(c['sigma_s_MPa']>mat.fyk or c['sigma_c_MPa']>mat.fck)
            r['wk_scope']='Extrapolação da secção fendilhada linear; não previsão física de abertura de fenda.' if r['elastic_reference_exceeded'] else 'Comparação indicativa em flexão simples; sem membrana, continuidade, reforço local ou adoção.'
        if not isfinite(r['utilization']):
            r.pop('utilization',None);raise ValueError('Utilização inválida.')
        r['base_comparison']='LIMITE SATISFEITO — POR VERIFICAR' if r['utilization']<=1+1e-9 else 'CANDIDATO DESFAVORÁVEL'
        if kind=='ELU':
            direction=face[0];low=faces.get(direction+'_inf');high=faces.get(direction+'_sup');ab=_base(low,h);at=_base(high,h)
            if ab is not None and at is not None and low.get('candidate_cage_compatible') and high.get('candidate_cage_compatible'):
                i=0 if direction=='x' else 1;v=stats['concomitant'];N=float(v[i]);Mdirect=-float(v[3+i])
                nm=nm_capacity(b_mm=1000.,h_mm=h,As_top_mm2=at['As_mm2_m'],As_bottom_mm2=ab['As_mm2_m'],a_top_mm=h-at['d_mm'],a_bottom_mm=h-ab['d_mm'],materials=mat,N_tension_kN=N,M_bottom_kNm=Mdirect,apply_min_eccentricity=False)
                r.update(nm_status=nm['status'],nm=nm,nm_scope='Apenas N e M direto assinados no ponto governante WA, mesma amostra, sem Mxy/Nxy e sem verificação integral da envolvente N–M.')
            else:r['nm_reason']='Duas faces com gaiola geometricamente compatível não demonstradas.'
    except (ValueError,TypeError,KeyError,ArithmeticError) as exc:r['reason']=str(exc)
    return r


def audit_common_cages(stats,coverage,candidates,members,project,expected):
    from .individual_plate_design import FACES
    member_lookup={m['name']:m for m in members};zone_lookup={z['zone']:z for z in coverage if z['common']};exp=set(map(tuple,expected));stats=list(stats);candidate_lookup={}
    for row in candidates:
        if row.get('face') not in FACES:continue
        key=(row['element'],row['face'])
        if key in candidate_lookup:raise ValueError('Candidato duplicado na auditoria de zonas comuns.')
        candidate_lookup[key]=row
    inventory=Counter((s['zone'],s['element'],s['face'],s['case'],s['kind']) for s in stats)
    required={(z,n,f,c,k) for z,v in zone_lookup.items() for n in v['members'] for f in FACES for c,k in exp}
    if set(inventory)-required or any(v!=1 for v in inventory.values()):raise ValueError('Inventário comum duplicado ou inesperado.')
    rows=[];by_option=defaultdict(list)
    for s in stats:
        z=zone_lookup[s['zone']];m=member_lookup[s['element']]
        if s['physical']!=z['physical'] or abs(s['area_m2']-z['area_m2'])>max(1e-8,1e-7*z['area_m2']) or s['angle_deg']!=float(m.get('angle_deg',0.)) or s.get('design_eligible') is not False:
            raise ValueError('Identidade física da zona comum divergente.')
        geo=replace(project.geometry,B=m['B'],L=m['L'],h=m['h']);faces={f:candidate_lookup.get((s['element'],f)) for f in FACES}
        r=screen_peak(faces[s['face']],s,faces,geo,project.materials);rows.append(r);by_option[s['zone'],s['element']].append(r)
    options=[];interfaces=[]
    for zone,z in sorted(zone_lookup.items()):
        for n in z['members']:
            rs=by_option[zone,n];states=Counter(r['base_comparison'] for r in rs);nm=Counter(r['nm_status'] for r in rs if r['kind']=='ELU');found=len(rs);target=4*len(exp);u=[r for r in rs if r.get('utilization') is not None];gov=max(u,key=lambda r:(r['utilization'],r['case'],r['face'])) if u else None
            options.append(dict(zone=zone,element=n,physical=z['physical'],area_m2=z['area_m2'],found=found,expected=target,complete=found==target and z['complete'],comparison_states=dict(states),nm_states=dict(nm),governing_utilization=gov['utilization'] if gov else None,governing_case=gov['case'] if gov else None,governing_face=gov['face'] if gov else None,all_base_limits_satisfied=bool(found==target and z['complete'] and states['LIMITE SATISFEITO — POR VERIFICAR']==target),status='POR VERIFICAR — alternativa não adotada',adopted=False,design_eligible=False))
        for a,b in combinations(sorted(z['members']),2):
            diff=abs((float(member_lookup[a].get('angle_deg',0.))-float(member_lookup[b].get('angle_deg',0.))+45.)%90.-45.)
            interfaces.append(dict(zone=zone,physical=z['physical'],members=[a,b],area_m2=z['area_m2'],orthogonal_grid_misalignment_deg=diff,parallel_grid_axes=diff<=1e-7,continuity_demonstrated=False,status='POR VERIFICAR',reason='Eixos de grelha não coincidentes; definir transição e amarração.' if diff>1e-7 else 'Eixos paralelos não demonstram posição, fases, cotas ou continuidade dos varões.',design_eligible=False))
    return dict(scope=SCOPE,rows=rows,options=options,interfaces=interfaces,expected_rows=len(required),found_rows=len(rows),coverage_complete=set(inventory)==required and all(z['complete'] for z in zone_lookup.values()),adopted_zones=0,design_eligible=False)
