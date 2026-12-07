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
    if not all(isfinite(x) and x >= 0 for x in (m_elu, m_qp, m_els)):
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
            qp=_crack_width(m_qp,r,geo,mat,True)
            els=_crack_width(m_els,r,geo,mat,False)
            dur=durability_assessment(geo,mat,dia)
            util=max(m_elu/max(mr,1e-12),qp['wk_mm']/mat.crack_width_limit_mm,
                     els['sigma_s_MPa']/(mat.steel_stress_limit_ratio*mat.fyk),
                     els['sigma_c_MPa']/(mat.concrete_stress_limit_ratio*mat.fck))
            out.append((r,dict(wk_mm=qp['wk_mm'],MRd_kNm_m=mr,screen_utilization=util,
                               sigma_s_MPa=els['sigma_s_MPa'],sigma_c_MPa=els['sigma_c_MPa'],
                               cover_utilization=dur['utilization'])))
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
    ys={}; pairs=[]
    for x,dx in xs:
        if x.diameter_mm not in ys:
            ys[x.diameter_mm]=options('y',1,x.diameter_mm)
        for y,dy in ys[x.diameter_mm]:
            # Both orthogonal layers on both faces must fit with a vertical clear gap.
            if geo.h*1000-2*(geo.c_nom*1000+x.diameter_mm+y.diameter_mm)<max(20.,mat.max_aggregate_mm+5.,x.diameter_mm,y.diameter_mm): continue
            u=max(dx['screen_utilization'],dy['screen_utilization'],dx['cover_utilization'],dy['cover_utilization'])
            area=x.As_provided_mm2_per_m+y.As_provided_mm2_per_m
            key=(u>1+1e-9, u if u>1+1e-9 else 0., area,x.diameter_mm+y.diameter_mm)
            pairs.append((key,((x,dx),(y,dy))))
    return min(pairs,key=lambda p:p[0])[1] if pairs else None
