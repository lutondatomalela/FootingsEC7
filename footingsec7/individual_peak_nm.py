"""Per-case signed uniaxial N-M and ELS diagnostic at existing nominal WA peaks.

No new envelope of independent N/M, no artificial N=0, no P99 reduction,
no reinforcement search or credit for unadopted local steel. A sampled check
of the direct uniaxial components at a WA governing point is NOT the full
interaction envelope or biaxial membrane/flexure capacity of a shell.
"""
from collections import Counter,defaultdict
from dataclasses import replace
from math import isfinite
from .individual_common_design import screen_peak

SCOPE='Zona nominal exclusiva: RAW/Gauss governante por variante e face, N e M direto concomitantes; base fixa, sem crédito de reforço não adotado, sem interação integral de casca ou aprovação.'


def nominal_peak(row):
    from .individual_plate_design import FACES,wood_armer_shell
    face=row['face'];i=FACES.index(face);raw=float(row['raw']);gp=float(row['gauss_raw']);means=tuple(row['raw_concomitant']);gauss=tuple(row['gauss_concomitant'])
    if len(means)!=8 or len(gauss)!=8 or not all(isfinite(x) for x in (*means,*gauss,raw,gp)) or min(raw,gp)<0:raise ValueError('Vetor concomitante inválido.')
    if abs(wood_armer_shell(*means[3:6])[i]-raw)>max(1e-8,1e-9*raw) or abs(wood_armer_shell(*gauss[3:6])[i]-gp)>max(1e-8,1e-9*gp):raise ValueError('Momento equivalente não corresponde à amostra N/M/V.')
    j=row['gauss_index'];a=row['raw_tag'];b=row['gauss_tag']
    if type(j) is not int or j not in range(4) or type(a) is not int or type(b) is not int:raise ValueError('Proveniência de Gauss/elemento inválida.')
    # Deterministic tie rule: actual mean preferred for same tag, then
    # smaller physical element tag. Never mix the component vectors.
    use_gp=(gp,-b,-j)>(raw,-a,1)
    return dict(element=row['element'],physical=row['physical'],zone=row['zone'],face=face,case=row['case'],kind=row['kind'],raw=raw,gauss_raw=gp,raw_tag=a,gauss_tag=b,gauss_index=j,MEd=gp if use_gp else raw,governing_tag=b if use_gp else a,governing_gauss_index=j if use_gp else None,concomitant=gauss if use_gp else means,area_m2=row['area_m2'],design_eligible=False)


def audit_nominal_peaks(stats,coverage,candidates,members,project,expected):
    from .individual_plate_design import FACES
    member_lookup={m['name']:m for m in members};zone_lookup={z['zone']:z for z in coverage if not z['common']};exp=set(map(tuple,expected));stats=list(stats);candidate_lookup={}
    if set(zone_lookup)!=set(member_lookup):raise ValueError('Cadastro nominal exclusivo divergente.')
    for r in candidates:
        if r.get('face') not in FACES:continue
        key=r['element'],r['face']
        if key in candidate_lookup:raise ValueError('Candidato nominal duplicado.')
        candidate_lookup[key]=r
    pop=Counter((r['element'],r['face'],r['case'],r['kind']) for r in stats);required={(n,f,c,k) for n in member_lookup for f in FACES for c,k in exp}
    if set(pop)-required or any(v!=1 for v in pop.values()):raise ValueError('Inventário nominal duplicado ou inesperado.')
    out=[];by_face=defaultdict(list)
    for r in stats:
        n=r['element'];m=member_lookup[n];z=zone_lookup[n]
        if r['zone']!=n or z['physical']!=r['physical'] or abs(r['area_m2']-z['area_m2'])>max(1e-8,1e-7*z['area_m2']):raise ValueError('Identidade da zona exclusiva divergente.')
        s=nominal_peak(r);geo=replace(project.geometry,B=m['B'],L=m['L'],h=m['h']);faces={f:candidate_lookup.get((n,f)) for f in FACES}
        v=screen_peak(faces[s['face']],s,faces,geo,project.materials,scope=SCOPE);out.append(v);by_face[n,s['face']].append(v)
    summary=[]
    for n in member_lookup:
        for face in FACES:
            rr=by_face[n,face];base=Counter(v['base_comparison'] for v in rr);nm=Counter(v['nm_status'] for v in rr if v['kind']=='ELU');wk=[v for v in rr if v.get('wk_limit_applied') and v.get('wk_mm') is not None];gov=max(wk,key=lambda v:(v['wk_mm'],v['case'])) if wk else None
            summary.append(dict(element=n,face=face,physical=zone_lookup[n]['physical'],found=len(rr),expected=len(exp),complete=len(rr)==len(exp) and zone_lookup[n]['complete'],base_states=dict(base),nm_states=dict(nm),qp_wk_mm=gov['wk_mm'] if gov else None,qp_wk_case=gov['case'] if gov else None,qp_wk_limit_mm=project.materials.crack_width_limit_mm,status='POR VERIFICAR — amostragem',adopted=False,design_eligible=False))
    return dict(scope=SCOPE,rows=out,faces=summary,expected_rows=len(required),found_rows=len(out),coverage_complete=set(pop)==required and all(z['complete'] for z in zone_lookup.values()),design_eligible=False)
