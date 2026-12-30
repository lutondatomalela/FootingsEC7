"""Traceable R03C report data: envelope values from concomitant variants.
No resistance or DA1 qualification is inferred from assumed pressure limits.
Beam actions only, no beam reinforcement design.
"""
from collections import defaultdict
import numpy as np


COMPONENTS=('N','Vy','Vz','T','My','Mz')


def beam_stations(end_actions,length,b,h,unit_weight,factor,*,divisions=1):
    """Signed section actions under the same uniform vertical load as R03C.
    Exact extrema candidates: endpoints and internal stationary My position.
    """
    e=np.asarray(end_actions,float)
    if e.shape!=(12,) or not np.isfinite(np.r_[e,length,b,h,unit_weight,factor]).all() or min(length,b,h,unit_weight)<=0 or factor<0:raise ValueError('Invalid beam envelope inputs')
    q=unit_weight*b*h*factor;N,Vy,Vz,T,My,Mz=-e[:6]
    def at(x):return np.array([N,Vy,Vz+q*x,T,My+Vz*x+q*x*x/2,Mz-Vy*x])
    if np.max(abs(at(length)-e[6:]))>max(1e-5,1e-9*np.max(abs(e))):raise ValueError('Beam end equilibrium not conserved')
    if type(divisions) is not int or not 1<=divisions<=40:
        raise ValueError('Invalid station count')
    stations=[0.,length]+[length*i/divisions for i in range(1,divisions)]
    if q>0 and 0<-Vz/q<length:stations.append(-Vz/q)
    return [(x,at(x)) for x in sorted(set(stations))]


def summarize_analysis(plan,analyses,*,pressure_CAR_kPa,pressure_ELU_kPa,settlement_QP_mm,soil_mu,concrete_weight,designer_pressure_factor=None):
    """Collect envelopes across explicit mesh levels; keep signed extremes and IDs."""
    if not analyses or not np.isfinite([pressure_CAR_kPa,pressure_ELU_kPa,settlement_QP_mm,soil_mu,concrete_weight]).all() or min(pressure_CAR_kPa,pressure_ELU_kPa,settlement_QP_mm,concrete_weight)<=0 or soil_mu<0:raise ValueError('Explicit positive report limits required')
    basis='explicit_assumed_limit_not_derived_from_admissible_pressure'
    if designer_pressure_factor is not None:
        if (type(designer_pressure_factor) not in (int,float)
                or not np.isfinite(designer_pressure_factor) or designer_pressure_factor<=0
                or not np.isclose(pressure_CAR_kPa*designer_pressure_factor,
                                  pressure_ELU_kPa,rtol=1.e-10,atol=1.e-8)):
            raise ValueError('ELU reference inconsistent with designer pressure factor')
        basis='designer_factor_times_admissible_pressure'
    pads={n:{} for n in plan.pads};beams={b['name']:{} for b in plan.beams};sliding={};catalogue=None
    def update(dst,key,val,trace,mode='max'):
        val=float(val)
        if not np.isfinite(val):raise ValueError('Nonfinite report envelope value')
        if key not in dst or (val>dst[key]['value'] if mode=='max' else val<dst[key]['value']):dst[key]=dict(value=val,**trace)
    for mesh,project in analyses.items():
        seen=set();seen_beams=set();local_catalogue=None
        for component in project['components']:
            r=component['analysis'];names=tuple(component['names']);variants=r['variants'];v=tuple((x['case'],x['kind'],x['tag'],x['factor']) for x in variants)
            if not v or (local_catalogue is not None and local_catalogue!=v):raise ValueError('Incomplete component variant catalogue')
            local_catalogue=v
            if seen&set(names):raise ValueError('Duplicate component coverage')
            seen.update(names);geom={b['name']:b for b in r['beam_geometry']}
            if seen_beams&set(geom):raise ValueError('Duplicate beam coverage')
            seen_beams.update(geom)
            for row in variants:
                trace=dict(mesh=mesh,case=row['case'],kind=row['kind'],variant=row['tag']);kind=row['kind']
                if set(row['pads'])!=set(names) or set(row['beams'])!=set(geom):raise ValueError('Incomplete physical results')
                if kind in ('ELU','ELS_C','ELS_QP'):
                    for n,p in row['pads'].items():
                        if kind=='ELU':update(pads[n],'pressure_ELU_kPa',p['qmax_kPa'],trace)
                        elif kind=='ELS_C':update(pads[n],'pressure_CAR_kPa',p['qmax_kPa'],trace)
                        else:update(pads[n],'settlement_QP_mm',p['settle_mm'],trace)
                if kind=='ELU':
                    F=np.asarray(row['applied_wrench'],float)[:3];capacity=soil_mu*(-F[2]);demand=float(np.linalg.norm(F[:2]))
                    if capacity>0:update(sliding.setdefault(' / '.join(names),{}),'friction_ratio',demand/capacity,trace)
                    elif demand>1e-9:raise ValueError('No friction capacity for applied horizontal force')
                for n,end in row['beams'].items():
                    g=geom[n];group=beams[n].setdefault(kind,{})
                    for x,values in beam_stations(end,g['clear_length'],g['b'],g['h'],concrete_weight,row['factor']):
                        actions=dict(zip(COMPONENTS,map(float,values)))
                        station=dict(trace,x_m=float(x),actions=actions,weight_factor=float(row['factor']))
                        for k,val in actions.items():
                            update(group,k+'_min',val,station,mode='min');update(group,k+'_max',val,station)
        if seen!=set(pads) or seen_beams!=set(beams):raise ValueError('Incomplete project coverage')
        if catalogue is None:catalogue=local_catalogue
        if catalogue!=local_catalogue:raise ValueError('Variant catalogue differs between meshes')
    limits=dict(pressure_CAR_kPa=pressure_CAR_kPa,pressure_ELU_kPa=pressure_ELU_kPa,settlement_QP_mm=settlement_QP_mm)
    for n,p in pads.items():
        if set(p)!=set(limits):raise ValueError('Missing ELU/CAR/QP envelope')
        for k,lim in limits.items():p[k].update(limit=lim,utilization=p[k]['value']/lim)
    return dict(pads=pads,beams=beams,sliding=sliding,limits=limits,soil_mu=soil_mu,design_eligible=False,da1_qualified=False,pressure_ELU_basis=basis, designer_pressure_factor=designer_pressure_factor)
