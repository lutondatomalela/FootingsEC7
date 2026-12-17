"""Individual fixed beam cage. Separate signed face sizing; no P99 on beam actions.
All exact interaction/reserve comparisons use an actual simultaneous six-vector.
The catalogue shortlist is not an exhaustive nonlinear optimization or approval.
"""
from dataclasses import replace
from math import pi,sqrt,isfinite,ceil
from itertools import product
import numpy as np
from .data import LONGITUDINAL_BAR_DIAMETERS_MM,STANDARD_REBAR_SPACINGS_MM,Reinforcement
from .foundation import concrete_properties
from .calc import _crack_width,durability_assessment
from .network_design_checks import beam_biaxial_shear_torsion_screen
from .section_biaxial import candidate_bars,check_candidate_biaxial
from .beam_longitudinal_reserve import longitudinal_reserve
from .calculation_progress import checkpoint

FACES=('bottom','top','left','right')
# N tension positive, My=z*N, Mz=-y*N in section_biaxial.
COMP={'bottom':(4,-1),'top':(4,1),'left':(5,1),'right':(5,-1)}

def face_demand(points,face):
    i,sign=COMP[face]
    if not points:return None
    a,case,section=max(points,key=lambda x:sign*x[0][i]);return dict(moment=max(0.,sign*a[i]),case=case,section=section,actions=list(a))

def _face_options(demand,width,depth,edge,phi,counts,geo,mat):
    cp=concrete_properties(mat);fcd,fyd,eta,lam=(cp[k] for k in ('fcd','fyd','eta','lambda'));d=depth-edge
    g=replace(geo,B=width/1000,L=width/1000,h=depth/1000)
    M,QP,ELS=(demand[k]['moment'] if demand[k] is not None else None for k in ('ELU','QP','ELS'))
    out=[]
    for n in counts:
        area=n*pi*phi**2/4;x=area*fyd/(eta*fcd*width*lam)
        if x>(.45 if mat.fck<=50 else .35)*d or area<max(.26*cp['fctm']/mat.fyk,.0013)*width*d:continue
        mr=area*fyd*(d-lam*x/2)/1e6;span=width-2*edge
        r=Reinforcement('beam',M/(width/1000),0,0,0,phi,span/(n-1),area/(width/1000),d,d-lam*x/2,x,0.)
        q=_crack_width(QP/(width/1000),r,g,mat,True) if QP is not None else None
        st=_crack_width(ELS/(width/1000),r,g,mat,False) if ELS is not None else None
        u=max([M/mr,durability_assessment(g,mat,phi)['utilization']]+([q['wk_mm']/mat.crack_width_limit_mm] if q else [])+([st['sigma_s_MPa']/(mat.steel_stress_limit_ratio*mat.fyk),st['sigma_c_MPa']/(mat.concrete_stress_limit_ratio*mat.fck)] if st else []))
        out.append(dict(n=n,As_mm2=area,d_mm=d,MRd_kNm=mr,wk_mm=q['wk_mm'] if q else None,sigma_s_MPa=st['sigma_s_MPa'] if st else None,sigma_c_MPa=st['sigma_c_MPa'] if st else None,utilization=u))
    return out

def choose_individual_beam(beam,elu,qp,els,geo,mat,*,complete=True):
    if not elu or any(len(a)!=6 or not all(isfinite(x) for x in a) for group in (elu,qp,els) for a,_,_ in group):raise ValueError('Secções concomitantes incompletas/inválidas.')
    b,h,c=beam['b']*1000,beam['h']*1000,geo.c_nom*1000
    demands={f:{k:face_demand(v,f) for k,v in [('ELU',elu),('QP',qp),('ELS',els)]} for f in FACES};choices=[]
    # Separate independent face options, then assemble actual centroid layouts.
    # Retain low-weight and higher-reserve alternatives for exact audit; the
    # ranking is a conservative pure bending/service and V/T screen only.
    max_tension=max(max(0.,a[0]) for a,_,_ in elu);fyd=concrete_properties(mat)['fyd'];torsion=max(abs(a[3]) for a,_,_ in elu)>1e-8
    for ds in (10,12,16):
        for phi in LONGITUDINAL_BAR_DIAMETERS_MM:
            checkpoint();edge=c+ds+phi/2;clear=max(20,phi,mat.max_aggregate_mm+5);bx=b-2*edge;hz=h-2*edge
            if min(bx,hz)<=0:continue
            counts=lambda span:range(max(2,ceil(span/350)+1 if torsion else 2),int(1+span/(phi+clear))+1)
            opts={f:_face_options(demands[f],b if f in ('top','bottom') else h,h if f in ('top','bottom') else b,edge,phi,counts(bx if f in ('top','bottom') else hz),geo,mat) for f in FACES}
            if any(not opts[f] for f in FACES):continue
            try:vt=[beam_biaxial_shear_torsion_screen(a,b,h,h-edge,c,ds,phi,mat) for a,_,_ in elu]
            except ValueError:continue
            interaction=max(v['interaction_biaxial_screen'] for v in vt);transverse=max(v['Asw_s_required_closed_loop_mm2_mm'] for v in vt);extra=max(v['Asl_torsion_required_mm2'] for v in vt)
            smax=min(200.,.75*(h-edge),2*(b+h)/8 if torsion else 600.,min(b,h) if torsion else 600.)
            stirrup_choices=[]
            for spacing in STANDARD_REBAR_SPACINGS_MM:
                if spacing>smax:continue
                prov=2*pi*ds**2/(4*spacing);u=max(interaction,transverse/prov)
                stirrup_choices.append((u>1,u if u>1 else 0.,prov,spacing,u))
            if not stirrup_choices:continue
            _,_,prov,spacing,uv=min(stirrup_choices)
            # Pareto-like finite shortlist per diameter/stirrup: best geometry
            # by utilization then steel, plus stronger layouts with reserve.
            local=[]
            for values in product(*(opts[f] for f in FACES)):
                n=dict(zip(FACES,(v['n'] for v in values)));n['left']-=2;n['right']-=2
                area=sum(n.values())*pi*phi**2/4
                if area>.04*b*h:continue
                u=max(uv,max(v['utilization'] for v in values),max_tension*1000/(area*fyd));weight=area+prov*2*(b+h)
                key=(u>1+1e-9,u if u>1+1e-9 else 0.,weight,phi,ds,tuple(n.values()))
                local.append((key,n,values,area,u))
            if not local:continue
            local.sort(key=lambda t:t[0]);select=[local[0]]
            # Larger layouts are distinct alternatives, not automatic approvals.
            for scale in (1.25,1.5,2.):
                target=local[0][3]*scale
                larger=[v for v in local if v[3]>=target]
                if larger:select.append(min(larger,key=lambda v:v[0]))
            for key,n,values,area,u in select:
                candidate=dict(beam_face_counts=n,beam_bar_diameter_mm=phi,beam_stirrup_diameter_mm=ds,beam_stirrup_spacing_mm=spacing,d_mm=h-edge,As_provided=area,As_total_mm2=area,Asw_s_provided_mm2_mm=prov,Asw_s_required_mm2_mm=transverse,Asl_torsion_additional_required_mm2=extra,combined_biaxial_VT_screen=interaction,screen_utilization=u,service_complete=bool(qp and els),face_details=dict(zip(FACES,values)),face_demands=demands,stirrups=f'2Ø{ds}//{spacing} mm (fechados)',bars=f"Inf {n['bottom']}Ø{phi}; Sup {n['top']}Ø{phi}; Laterais adicionais E/D {n['left']}/{n['right']}Ø{phi}",complete=complete and bool(qp and els),status='POR VERIFICAR',design_eligible=False,candidate_search_state='CANDIDATO_DESFAVORAVEL' if u>1+1e-9 else 'CANDIDATO_INDIVIDUAL',scope='Triagem por quatro faces; lados incluem dois cantos já contabilizados nas faces inf/sup. ELS flexão simples; N–My–Mz/V/T, amarração, regiões D por verificar.')
                try:candidate_bars(beam,candidate,geo.c_nom,mat)
                except ValueError:continue
                choices.append((key,candidate))
    choices.sort(key=lambda x:x[0]);out=[];seen=set()
    for _,c in choices:
        k=(c['beam_bar_diameter_mm'],c['beam_stirrup_diameter_mm'],c['beam_stirrup_spacing_mm'],tuple(c['beam_face_counts'].values()))
        if k not in seen:out.append(c);seen.add(k)
    return out

def audit_fixed_beam(beam,candidate,points,geo,mat):
    """One fixed candidate for all supplied points; no mixing or dropping cases."""
    out=[]
    for a,case,section in points:
        checkpoint();r=dict(case=case,section=section,actions=list(a),status='POR VERIFICAR',design_eligible=False)
        try:
            p=check_candidate_biaxial(beam,candidate,geo.c_nom,mat,a);q=longitudinal_reserve(beam,candidate,geo.c_nom,mat,a,p)
            nm=all(x['equilibrium_ok'] and x['strain_domain_ok'] for x in p['checks']);passed=nm and q['passed'] and q['concrete_screen']<=1+1e-9 and q['stirrup_ratio']<=1+1e-9
            r.update(nm_satisfied=nm,reserve_complete=q['complete'],reserve_satisfied=q['passed'],concrete_screen=q['concrete_screen'],stirrup_ratio=q['stirrup_ratio'],max_shortage_mm2=max((v['sum_shortage_mm2'] for v in q['checks']),default=None),comparisons_satisfied=passed,status='COMPARAÇÕES SATISFEITAS — POR VERIFICAR' if passed else 'CANDIDATO NÃO DEMONSTRADO')
        except (ValueError,TypeError,KeyError,ArithmeticError) as exc:r.update(comparisons_satisfied=False,reason=str(exc))
        out.append(r)
    return out


def critical_points(points):
    """Deterministic subset of actual points, never an artificial force vector.
    Only used to rank candidate shortlist. The selected cage is audited on ALL.
    """
    idx=set()
    for i in range(6):
        idx.add(max(range(len(points)),key=lambda j:points[j][0][i]))
        idx.add(min(range(len(points)),key=lambda j:points[j][0][i]))
    a=np.asarray([v[0] for v in points],float);scale=np.maximum(np.max(abs(a),axis=0),1e-12)
    idx.add(int(np.argmax(np.sum(abs(a)/scale,axis=1))))
    return [points[i] for i in sorted(idx)]


def select_and_audit_beam(beam,elu,qp,els,geo,mat,*,complete=True,max_trials=4):
    choices=choose_individual_beam(beam,elu,qp,els,geo,mat,complete=complete)
    if not choices:return dict(element=beam['name'],section='Viga — quatro faces',status='POR VERIFICAR',candidate_search_state='SEM_CANDIDATO_INDIVIDUAL',design_eligible=False,complete=False,reason='Sem gaiola admissível na pesquisa preliminar. Não prova impossibilidade resistente.'),[]
    critical=critical_points(elu);trials=[];best=None
    # The shortlist ranking prefers low weight among acceptable screens, but
    # also inspects stronger distinct layouts (not merely several spacings).
    pool=[choices[0]];first=choices[0]['As_total_mm2']
    for factor in (1.25,1.5,2.):
        other=next((v for v in choices if v['As_total_mm2']>=factor*first and v['screen_utilization']<=max(choices[0]['screen_utilization'],1.)+1e-9 and v not in pool),None)
        if other:pool.append(other)
    for v in choices:
        if len(pool)>=max_trials:break
        if v not in pool:pool.append(v)
    for c in pool[:max_trials]:
        check=audit_fixed_beam(beam,c,critical,geo,mat);fail=sum(not r['comparisons_satisfied'] for r in check)
        trials.append(dict(bars=c['bars'],As_total_mm2=c['As_total_mm2'],screen_utilization=c['screen_utilization'],sections=len(check),unsatisfied=fail))
        key=(c['screen_utilization']>1+1e-9,fail,c['screen_utilization'] if c['screen_utilization']>1+1e-9 else 0.,c['As_total_mm2'])
        if best is None or key<best[0]:best=(key,c)
        if not fail and c['screen_utilization']<=1+1e-9:break
    selected=best[1];checks=audit_fixed_beam(beam,selected,elu,geo,mat);satisfied=sum(r['comparisons_satisfied'] for r in checks)
    selected.update(element=beam['name'],section='Viga — quatro faces',trials=trials,shortlist_count=len(choices),interaction_sections=len(checks),interaction_satisfied=satisfied,interaction_complete=len(checks)==len(elu),all_interaction_comparisons_satisfied=bool(checks and satisfied==len(checks)),reason='Uma disposição fixa; comparação N–My–Mz e reserva V/T em todas as secções fornecidas. Seleção não exaustiva da lista curta; ELS acoplado, amarrações, interfaces e regiões D por demonstrar.')
    return selected,checks
