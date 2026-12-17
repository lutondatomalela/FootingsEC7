"""All mean/Gauss ELU vectors. Uniaxial direct N-M only; no adoption."""
from math import radians,cos,sin,fsum
import numpy as np
from .individual_plate_design import FIELDS
from .individual_common_design import _base
from .section_nm_batch import nm_batch
SCOPE='Todos os vetores médios/Gauss ELU por zona e direção; N/M direto concomitante; base fixa; sem interação biaxial, reforço local ou adoção.'

def _samples(zone,weighted_rows,member):
    if not weighted_rows or member['name'] not in zone['members']:raise ValueError('Zona sem campo ou proprietário inválido.')
    if len({e['element'] for e,w in weighted_rows})!=len(weighted_rows) or any(e['pad']!=zone['physical'] or not np.isfinite(w) or w<=0 for e,w in weighted_rows):raise ValueError('Propriedade/peso inválido.')
    area=fsum(w for _,w in weighted_rows)
    if abs(area-zone['geometry'].area)>max(1e-8,1e-7*area):raise ValueError('Cobertura da zona incompleta.')
    tags=[];gpids=[];vectors=[]
    for e,w in sorted(weighted_rows,key=lambda v:v[0]['element']):
        gp=np.asarray(e['global_gauss'],float);weights=np.asarray(e['gauss_area_weights_m2'],float);mean=np.asarray([e[k] for k in FIELDS],float)
        if gp.shape!=(4,8) or weights.shape!=(4,) or not np.isfinite(gp).all() or not np.isfinite(weights).all() or np.any(weights<=0) or not np.isclose(weights.sum(),e['area_m2'],atol=1e-9,rtol=1e-8) or not np.allclose(np.average(gp,axis=0,weights=weights),mean,atol=1e-8,rtol=1e-9):raise ValueError('Campo Gauss/média inválido.')
        tags.extend([e['element']]*5);gpids.extend([-1,0,1,2,3]);vectors.extend([mean,*gp])
    return area,tags,gpids,np.asarray(vectors)


def _local_direct(v,angle,j):
    c,s=cos(angle),sin(angle)
    if j==0:return v[:,0]*c*c+v[:,1]*s*s+2*v[:,2]*c*s,-(v[:,3]*c*c+v[:,4]*s*s+2*v[:,5]*c*s)
    return v[:,0]*s*s+v[:,1]*c*c-2*v[:,2]*c*s,-(v[:,3]*s*s+v[:,4]*c*c-2*v[:,5]*c*s)


def audit_field_zone(zone,weighted_rows,member,faces,materials,case,kind):
    if kind!='ELU':return []
    area,tags,gpids,v=_samples(zone,weighted_rows,member);a=radians(member.get('angle_deg',0.));h=member['h']*1000;out=[]
    for direction,j in [('x',0),('y',1)]:
        lo,hi=faces.get(direction+'_inf'),faces.get(direction+'_sup');ab,at=_base(lo,h),_base(hi,h)
        r=dict(zone=zone['id'],physical=zone['physical'],element=member['name'],direction=direction,case=case,kind=kind,area_m2=area,samples=len(v),mean_samples=len(weighted_rows),gauss_samples=4*len(weighted_rows),satisfied=0,unfavorable=0,not_evaluable=0,axial_outside=0,adopted=False,design_eligible=False,scope=SCOPE)
        if ab is None or at is None or not lo.get('candidate_cage_compatible') or not hi.get('candidate_cage_compatible'):
            r.update(not_evaluable=len(v),reason='Gaiola de duas faces indisponível/incompatível.');out.append(r);continue
        N,M=_local_direct(v,a,j)
        nm=nm_batch(N,M,h=h,at=at['As_mm2_m'],ab=ab['As_mm2_m'],ct=h-at['d_mm'],cb=h-ab['d_mm'],materials=materials)
        valid=nm['axial_valid'];ok=nm['ok'];r.update(satisfied=int(ok.sum()),unfavorable=int((~ok).sum()),axial_outside=int((~valid).sum()),N_min_kN_m=nm['N_min'],N_max_kN_m=nm['N_max'])
        def point(i):return dict(tag=tags[i],gauss_index=None if gpids[i]<0 else gpids[i],N_kN_m=float(N[i]),M_bottom_kNm_m=float(M[i]),global_concomitant=v[i].tolist(),M_min_kNm_m=float(nm['lower'][i]) if valid[i] else None,M_max_kNm_m=float(nm['upper'][i]) if valid[i] else None)
        ax=np.maximum(N-nm['N_max'],nm['N_min']-N);iv=int(np.argmax(ax));r['axial_governing']=dict(**point(iv),exceedance_kN_m=max(0.,float(ax[iv])))
        if np.any(valid):
            md=np.where(valid,np.maximum(M-nm['upper'],nm['lower']-M),-np.inf);im=int(np.argmax(md));r['bending_governing']=dict(**point(im),exceedance_kNm_m=max(0.,float(md[im])))
        out.append(r)
    return out

SERVICE_SCOPE='Todos os vetores médios/Gauss ELS por zona e direção; tensões diretas de secção fendilhada N–M; wk QP apenas no domínio de uma camada tracionada e tensões admissíveis. Não abrange interação biaxial, retração impedida, reforço local ou adoção.'


def audit_service_zone(zone,weighted_rows,member,faces,materials,case,kind):
    from .section_els_batch import els_batch,crack_single_face
    if kind not in ('ELS_C','ELS_F','ELS_QP'):return []
    area,tags,gpids,v=_samples(zone,weighted_rows,member);a=radians(member.get('angle_deg',0.));h=member['h']*1000;out=[]
    for direction,j in [('x',0),('y',1)]:
        lo,hi=faces.get(direction+'_inf'),faces.get(direction+'_sup');ab,at=_base(lo,h),_base(hi,h)
        n=len(v);r=dict(zone=zone['id'],physical=zone['physical'],element=member['name'],direction=direction,case=case,kind=kind,area_m2=area,samples=n,mean_samples=len(weighted_rows),gauss_samples=4*len(weighted_rows),stress_satisfied=0,stress_unfavorable=0,stress_not_evaluable=0,elastic_reference_exceeded=0,wk_applicable=kind=='ELS_QP',wk_satisfied=0,wk_unfavorable=0,wk_not_evaluable=0,wk_no_direct_tension=0,wk_blocked_stress=0,wk_other_scope=0,adopted=False,design_eligible=False,scope=SERVICE_SCOPE)
        if ab is None or at is None or not lo.get('candidate_cage_compatible') or not hi.get('candidate_cage_compatible'):
            r.update(stress_not_evaluable=n,wk_not_evaluable=n if kind=='ELS_QP' else 0,reason='Gaiola de duas faces indisponível/incompatível.');out.append(r);continue
        N,M=_local_direct(v,a,j);e=els_batch(N,M,h=h,at=at['As_mm2_m'],ab=ab['As_mm2_m'],ct=h-at['d_mm'],cb=h-ab['d_mm'],materials=materials);valid=e['valid'];ok=e['stress_limits_satisfied']
        r.update(stress_satisfied=int(ok.sum()),stress_unfavorable=int((valid&~ok).sum()),stress_not_evaluable=int((~valid).sum()),elastic_reference_exceeded=int((valid&~e['elastic_reference_satisfied']).sum()))
        def point(i):return dict(tag=tags[i],gauss_index=None if gpids[i]<0 else gpids[i],N_kN_m=float(N[i]),M_bottom_kNm_m=float(M[i]),global_concomitant=v[i].tolist(),sigma_c_MPa=float(e['concrete_max_MPa'][i]),sigma_s_top_MPa=float(e['steel_top_MPa'][i]),sigma_s_bottom_MPa=float(e['steel_bottom_MPa'][i]),elastic_reference_satisfied=bool(e['elastic_reference_satisfied'][i]))
        if valid.any():
            util=np.maximum(e['concrete_max_MPa']/(materials.concrete_stress_limit_ratio*materials.fck),e['steel_max_abs_MPa']/(materials.steel_stress_limit_ratio*materials.fyk));i=int(np.argmax(np.where(valid,util,-np.inf)));r['stress_governing']=dict(**point(i),utilization=float(util[i]))
        if kind=='ELS_QP':
            w=crack_single_face(e,h=h,top=at,bottom=ab,materials=materials);evaluated=w['evaluated'];ok=w['within_limit'];blocked=~e['stress_limits_satisfied']|~e['elastic_reference_satisfied'];r.update(wk_satisfied=int(ok.sum()),wk_unfavorable=int((evaluated&~ok).sum()),wk_not_evaluable=int((~evaluated).sum()),wk_no_direct_tension=int(w['no_direct_tension'].sum()),wk_blocked_stress=int((~evaluated&blocked).sum()),wk_other_scope=int((~evaluated&~blocked).sum()))
            if evaluated.any():
                i=int(np.nanargmax(w['wk_mm']));r['wk_governing']=dict(**point(i),wk_mm=float(w['wk_mm'][i]))
        out.append(r)
    return out


def audit_cases(env,cases,rows,project):
    """Normal network postprocessor; explicit per-case/zone coverage. Stream
    existing responses only. A missing field has unknown sample population;
    it is not counted as a zero-effort successful comparison.
    """
    from collections import defaultdict,Counter
    from .plate_field_coverage import field_matches
    from .individual_plate_design import FACES
    from .calculation_progress import checkpoint,report
    expected=set(env.expected);lookup={};errors=[];out=[];service=[];shell=[];shell_errors=[];sandwich=[];sandwich_errors=[]
    for r in rows:
        if r.get('face') not in FACES:continue
        key=(r['element'],r['face'])
        if key in lookup:raise ValueError('Candidato duplicado.')
        lookup[key]=r
    if set(cases)-expected or any(len(v)!=1 for v in cases.values()):raise ValueError('Inventário de variantes inválido.')
    for i,(case,kind) in enumerate(sorted(expected)):
        checkpoint();report('Auditoria N–M integral e ELS direto',i,len(expected),case);cs=cases.get((case,kind),[])
        c=cs[0] if cs and cs[0].status=='VERIFICAR' else None;normal=defaultdict(list);adaptive=defaultdict(list)
        if c:
            for e in c.plate_elements:normal[e['pad']].append(e)
            ad=c.horizontal_audit.get('adaptive_shell_fields',[])
            if isinstance(ad,dict):ad=[e for group in ad.values() for e in group]
            for e in ad:adaptive[e['pad']].append(e)
        valid={};invalid={}
        for n,mf in env.manifest.items():
            v=normal[n] or adaptive[n]
            if normal[n] and adaptive[n]:invalid[n]='Campo físico duplicado.';continue
            if not field_matches(v,mf):invalid[n]='Campo físico ausente/incompatível.';continue
            tags={e['element']:tuple(sorted(tuple(round(float(q),10) for q in pt) for pt in e['corners'])) for e in v}
            if tags!=env.tag_geometry.get(n):invalid[n]='Identidade tag/geometria divergente.';continue
            valid[n]=v
        for z in env.zones:
            if z['physical'] not in valid:
                errors.append(dict(case=case,kind=kind,zone=z['id'],physical=z['physical'],reason=invalid.get(z['physical'],'Campo não recuperado.')));continue
            try:
                wr=env._weights(z,valid[z['physical']]);items=[]
                fn=audit_field_zone if kind=='ELU' else audit_service_zone
                for n in z['members']:
                    faces={f:lookup.get((n,f)) for f in FACES};items.extend(fn(z,wr,env.members[n],faces,project.materials,case,kind))
                    if kind=='ELU':
                        from .shell_section_resistance import audit_shell_zone
                        try:shell.append(audit_shell_zone(z,wr,env.members[n],faces,project.materials,case,kind))
                        except (ValueError,TypeError,KeyError,ArithmeticError,RuntimeError) as exc:shell_errors.append(dict(case=case,kind=kind,zone=z['id'],element=n,reason=str(exc)))
                        from .shell_sandwich import audit_zone as audit_sandwich
                        try:sandwich.append(audit_sandwich(z,wr,env.members[n],faces,project.materials,case,kind))
                        except (ValueError,TypeError,KeyError,ArithmeticError,RuntimeError) as exc:sandwich_errors.append(dict(case=case,kind=kind,zone=z['id'],element=n,reason=str(exc)))
                (out if kind=='ELU' else service).extend(items)
            except (ValueError,TypeError,KeyError,ArithmeticError) as exc:errors.append(dict(case=case,kind=kind,zone=z['id'],physical=z['physical'],reason=str(exc)))
    required={(z['id'],n,d,c,k) for z in env.zones for n in z['members'] for d in ('x','y') for c,k in expected};found=Counter((r['zone'],r['element'],r['direction'],r['case'],r['kind']) for r in out+service)
    if set(found)-required or any(v!=1 for v in found.values()):raise ValueError('População N–M/ELS duplicada ou inesperada.')
    if any(r['samples']!=r['satisfied']+r['unfavorable']+r['not_evaluable'] for r in out) or any(r['samples']!=r['stress_satisfied']+r['stress_unfavorable']+r['stress_not_evaluable'] or (r['wk_applicable'] and r['samples']!=r['wk_satisfied']+r['wk_unfavorable']+r['wk_not_evaluable']) for r in service):raise ValueError('Contagem de comparações divergente.')
    summaries=[]
    for key in sorted({k[:3] for k in required}):
        er=[r for r in out if (r['zone'],r['element'],r['direction'])==key];sr=[r for r in service if (r['zone'],r['element'],r['direction'])==key];nreq=sum(k[:3]==key for k in required)
        summaries.append(dict(zone=key[0],element=key[1],direction=key[2],expected_cases=nreq,found_cases=len(er)+len(sr),coverage_complete=len(er)+len(sr)==nreq,elu_samples=sum(r['samples'] for r in er),elu_satisfied=sum(r['satisfied'] for r in er),elu_unfavorable=sum(r['unfavorable'] for r in er),elu_not_evaluable=sum(r['not_evaluable'] for r in er),els_samples=sum(r['samples'] for r in sr),stress_satisfied=sum(r['stress_satisfied'] for r in sr),stress_unfavorable=sum(r['stress_unfavorable'] for r in sr),stress_not_evaluable=sum(r['stress_not_evaluable'] for r in sr),wk_qp_samples=sum(r['samples'] for r in sr if r['wk_applicable']),wk_satisfied=sum(r['wk_satisfied'] for r in sr),wk_unfavorable=sum(r['wk_unfavorable'] for r in sr),wk_not_evaluable=sum(r['wk_not_evaluable'] for r in sr),status='POR VERIFICAR — N–M uniaxial; sem adoção',design_eligible=False))
    from .shell_section_resistance import SCOPE as shell_scope,POLICY
    shell_required={(z['id'],n,c,k) for z in env.zones for n in z['members'] for c,k in expected if k=='ELU'}
    shell_found=Counter((r['zone'],r['element'],r['case'],r['kind']) for r in shell)
    if set(shell_found)-shell_required or any(v!=1 for v in shell_found.values()):raise ValueError('Inventário biaxial repetido/inesperado.')
    biaxial=dict(rows=shell,errors=shell_errors,expected_rows=len(shell_required),found_rows=len(shell_found),coverage_complete=not errors and not shell_errors and set(shell_found)==shell_required,scope=shell_scope,policy=POLICY,design_eligible=False)
    from .shell_sandwich import SCOPE as nmv_scope,POLICY as nmv_policy
    nmv_found=Counter((r['zone'],r['element'],r['case'],r['kind']) for r in sandwich)
    if set(nmv_found)-shell_required or any(v!=1 for v in nmv_found.values()) or any(r['samples']!=sum(r['counts'].values()) for r in sandwich):raise ValueError('Inventário N–M–V divergente.')
    nmv=dict(rows=sandwich,errors=sandwich_errors,expected_rows=len(shell_required),found_rows=len(nmv_found),coverage_complete=not errors and not sandwich_errors and set(nmv_found)==shell_required,scope=nmv_scope,policy=nmv_policy,design_eligible=False)
    return dict(sandwich=nmv,elu=out,els=service,summary=summaries,errors=errors,expected_rows=len(required),found_rows=len(found),coverage_complete=not errors and set(found)==required,design_eligible=False,elu_scope=SCOPE,els_scope=SERVICE_SCOPE,biaxial=biaxial)
