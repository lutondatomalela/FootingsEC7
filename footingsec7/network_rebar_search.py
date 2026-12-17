"""Discrete EC2 bending/service candidate search for network plates.

This is a rectangular, singly reinforced, pure-bending screen per metre.
No punching, shear, anchorage, membrane interaction or region-D approval.
No geometric/material alterations. Same reinforcement on both faces is assumed.
"""
from math import pi, sqrt, isfinite
from .data import Reinforcement, LONGITUDINAL_BAR_DIAMETERS_MM, STANDARD_REBAR_SPACINGS_MM
from .foundation import concrete_properties
from .calc import _crack_width, durability_assessment


def candidates(m_elu, m_qp, m_els, geo, mat, direction, lower=None):
    """Return catalogue candidates ordered by area, with checks on actual bars."""
    if m_elu is None or not all(x is None or (isfinite(x) and x >= 0) for x in (m_elu, m_qp, m_els)):
        raise ValueError('Momentos não finitos ou negativos na triagem.')
    cp=concrete_properties(mat); h=geo.h*1000; c=geo.c_nom*1000; b=1000.
    fcd,fyd,lam,eta=(cp[k] for k in ('fcd','fyd','lambda','eta'))
    out=[]
    for dia in LONGITUDINAL_BAR_DIAMETERS_MM:
        d=h-c-dia/2-(lower or 0.)
        if d<=0: continue
        # Demand for rectangular stress block, EC2 3.1.7/6.1.
        a=.5*eta*fcd*b*lam**2; bb=-eta*fcd*b*lam*d
        disc=bb**2-4*a*m_elu*1e6
        if disc<0: continue
        xd=(-bb-sqrt(disc))/(2*a) if m_elu else 0.
        if xd>.45*d: continue
        z=d-lam*xd/2
        req=m_elu*1e6/(fyd*z)
        amin=max(.26*cp['fctm']/mat.fyk,.0013)*b*d
        max_s=min(3*h,400.)
        for s in STANDARD_REBAR_SPACINGS_MM:
            if s>max_s or s-dia<max(20.,dia,mat.max_aggregate_mm+5): continue
            area=pi*dia**2/4*1000/s
            if area+1e-8<max(req,amin) or area>.04*b*h: continue
            # A conservative ductility limit for the actual provided section.
            x=area*fyd/(eta*fcd*b*lam)
            if x>.45*d: continue
            mr=area*fyd*(d-lam*x/2)/1e6
            if mr+1e-8<m_elu: continue
            r=Reinforcement(direction+'_bottom',m_elu,req,amin,max(req,amin),dia,s,area,d,z,xd,max_s)
            qp=_crack_width(m_qp,r,geo,mat,True) if m_qp is not None else None
            els=_crack_width(m_els,r,geo,mat,False) if m_els is not None else None
            dur=durability_assessment(geo,mat,dia)
            util=max([m_elu/max(mr,1e-12)]+([qp['wk_mm']/mat.crack_width_limit_mm] if qp else [])+
                     ([els['sigma_s_MPa']/(mat.steel_stress_limit_ratio*mat.fyk),els['sigma_c_MPa']/(mat.concrete_stress_limit_ratio*mat.fck)] if els else []))
            out.append((r,dict(wk_mm=qp['wk_mm'] if qp else None,MRd_kNm_m=mr,screen_utilization=util,
                               sigma_s_MPa=els['sigma_s_MPa'] if els else None,sigma_c_MPa=els['sigma_c_MPa'] if els else None,
                               service_complete=qp is not None and els is not None,cover_utilization=dur['utilization'])))
    return sorted(out,key=lambda item:(item[1]['screen_utilization']>1+1e-9,item[0].As_provided_mm2_per_m,item[0].diameter_mm,-item[0].spacing_mm))


def choose_pair(demands,geo,mat,*,anchorage=None):
    """Joint search, including actual diameter of outer X layer in Y effective depth.

    If no pair meets the checks, retain least-utilised feasible flexural pair as
    a diagnostic rather than label it satisfactory. Missing ELU is handled by caller.
    """
    def options(direction, index, lower=None):
        result=candidates(*demands[index],geo,mat,direction,lower)
        if anchorage is None or not anchorage.get(direction):return result
        import numpy as np
        from .calc import anchorage_bar_area
        width=geo.L if direction=='x' else geo.B
        data=np.asarray(anchorage[direction],dtype=float)
        if data.ndim!=2 or data.shape[1]!=2 or not np.isfinite(data).all() or np.any(data<0):raise ValueError('Perfil de amarração inválido.')
        fbd=2.25*concrete_properties(mat)['fctd'];fyd=concrete_properties(mat)['fyd']
        for r,detail in result:
            _,area=anchorage_bar_area(r,geo,width)
            # profile stores Fs*d in kNm, depth in mm, area in mm².
            sigma=data[:,0]*1e6/(r.d_mm*area)
            lb=np.where(sigma>1e-9,np.maximum.reduce([r.diameter_mm*sigma/(4*fbd),np.full(len(sigma),10*r.diameter_mm),np.full(len(sigma),100.)]),0.)
            util=max(float(np.max(lb/np.maximum(data[:,1],1e-12))),float(np.max(sigma/fyd)))
            detail['anchorage_screen_utilization']=util
            detail['screen_utilization']=max(detail['screen_utilization'],util)
        return result
    xs=options('x',0)
    ys={}; best=None
    for x,dx in xs:
        if x.diameter_mm not in ys:
            ys[x.diameter_mm]=options('y',1,x.diameter_mm)
        for y,dy in ys[x.diameter_mm]:
            # Both orthogonal layers on both faces must fit with a vertical clear gap.
            if geo.h*1000-2*(geo.c_nom*1000+x.diameter_mm+y.diameter_mm)<max(20.,mat.max_aggregate_mm+5.,x.diameter_mm,y.diameter_mm): continue
            u=max(dx['screen_utilization'],dy['screen_utilization'],dx['cover_utilization'],dy['cover_utilization'])
            area=x.As_provided_mm2_per_m+y.As_provided_mm2_per_m
            key=(u>1+1e-9, u if u>1+1e-9 else 0., area,x.diameter_mm+y.diameter_mm)
            if best is None or key<best[0]:best=(key,((x,dx),(y,dy)))
    return best[1] if best else None


def catalogue_diagnostic(demands,geo,mat):
    """Explain absence of a pair without increasing capacity or relaxing constraints.

    Compare both layer orders for diagnosis only. The production search remains
    X outside Y; reverse order cannot be adopted without detailing validation.
    Capacity maxima are catalogue pure-bending screening bounds, NOT EC2
    resistance of the actual footing or a design with compression reinforcement.
    """
    if len(demands)!=2 or any(len(d)!=3 for d in demands):raise ValueError('Esperadas duas direções de momentos.')
    if not all(isfinite(x) and x>=0 for d in demands for x in d):raise ValueError('Momentos inválidos.')
    cp=concrete_properties(mat);h=geo.h*1000;c=geo.c_nom*1000;b=1000.
    fcd,fyd,lam,eta=(cp[k] for k in ('fcd','fyd','lambda','eta'))
    if not all(isfinite(v) and v>0 for v in (h,c,fcd,fyd,lam,eta,mat.fyk)) or not isfinite(mat.max_aggregate_mm) or mat.max_aggregate_mm<0:raise ValueError('Geometria ou materiais inválidos.')
    def layer(lower):
        rows={}
        for dia in LONGITUDINAL_BAR_DIAMETERS_MM:
            d=h-c-dia/2-lower
            if d<=0:continue
            amin=max(.26*cp['fctm']/mat.fyk,.0013)*b*d
            for s in STANDARD_REBAR_SPACINGS_MM:
                if s>min(3*h,400.) or s-dia<max(20.,dia,mat.max_aggregate_mm+5):continue
                A=pi*dia**2/4*b/s;x=A*fyd/(eta*fcd*b*lam)
                if A+1e-8<amin or A>.04*b*h or x>.45*d:continue
                mr=A*fyd*(d-lam*x/2)/1e6
                rows.setdefault(dia,[]).append((s,mr))
        return rows
    def order(outer):
        outer_rows=layer(0.);pairs=0;direction_ok=[0,0];feasible=0;limits=[None,None]
        inner_rows={phi:layer(phi) for phi in outer_rows}
        for phi,values in outer_rows.items():
            for phi2,values2 in inner_rows[phi].items():
                if h-2*(c+phi+phi2)<max(20.,mat.max_aggregate_mm+5.,phi,phi2):continue
                # Independent spacings may be paired once vertical geometry fits.
                for _,v in values:
                    for _,w in values2:
                        capacities=(v,w) if outer==0 else (w,v)
                        pairs+=1;passes=[]
                        for i,capacity in enumerate(capacities):
                            limits[i]=capacity if limits[i] is None else max(limits[i],capacity)
                            ok=capacity+1e-8>=demands[i][0];passes.append(ok);direction_ok[i]+=int(ok)
                        feasible+=int(all(passes))
        return dict(geometric_pairs=pairs,direction_pairs_meeting_moment=direction_ok,flexural_pairs=feasible,max_MRd_kNm_m=limits)
    x=order(0);y=order(1)
    if not x['geometric_pairs']:code='NO_SCREEN_GEOMETRY';reason='Sem disposição que satisfaça simultaneamente os limites geométricos, aço mínimo e ductilidade da triagem.'
    elif not all(x['direction_pairs_meeting_moment']):code='MOMENT_EXCEEDS_SCREEN';reason='Momento ELU superior à capacidade máxima do catálogo de flexão simples na disposição X exterior.'
    elif not x['flexural_pairs']:code='NO_COMMON_PAIR';reason='Existem candidatos separados, mas nenhum par simultâneo para os dois momentos ELU.'
    else:code='FLEXURAL_PAIR_EXISTS';reason='A triagem de capacidade encontrou pares; se a pesquisa falhou, investigar restrições adicionais ou inconsistência.'
    return dict(code=code,reason=reason,demands_MEd_kNm_m=[d[0] for d in demands],x_outer=x,y_outer_diagnostic=y,scope='Limites do catálogo de flexão simples por metro, ambas as faces, x/d ≤ 0,45; não capacidade resistente integral. Y exterior apenas diagnóstico, sem adoção.')
