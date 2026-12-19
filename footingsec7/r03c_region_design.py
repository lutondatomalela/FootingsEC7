"""Concomitant reference strip checks for explicitly specified cuts and cages.
The output is a screening record, not a certificate of shell or D-region resistance.
"""
from copy import deepcopy
from dataclasses import dataclass
from math import pi, sqrt, ceil
import numpy as np
import shapely as s
from shapely.geometry import Polygon
from .r03c_section_resistance import interaction, service


@dataclass(frozen=True)
class Layer:
    phi_mm: float
    spacing_mm: float
    depth_mm: float  # from the associated outer face to bar axis

    @property
    def area(self):
        return pi*self.phi_mm**2/4*1000/self.spacing_mm


@dataclass(frozen=True)
class Cut:
    identifier: int
    direction: str
    x: float
    lo: float
    hi: float


def layers(values, h):
    values=tuple(values)
    if not values or any(not np.isfinite([v.phi_mm,v.spacing_mm,v.depth_mm]).all() or v.phi_mm<=0
                         or v.spacing_mm<100 or not v.phi_mm/2<v.depth_mm<h-v.phi_mm/2 for v in values):
        raise ValueError('Invalid reference cage layer')
    if any(b.depth_mm-a.depth_mm<100-1e-8 for a,b in zip(values,values[1:])):raise ValueError('Parallel layers must be at least 100 mm apart')
    return np.array([v.area for v in values]),np.array([v.depth_mm for v in values])


def depth(cage,h):
    if set(cage)!={'X inf','X sup','Y inf','Y sup'}:raise ValueError('All four faces required')
    out={}
    for key,v in cage.items():
        a,z=layers(v,h);out[key]=h-np.dot(a,z)/a.sum()
    for direction in 'XY':
        bottom,top=cage[direction+' inf'],cage[direction+' sup']
        if h-bottom[-1].depth_mm-top[-1].depth_mm<100-1e-8:raise ValueError('Opposing parallel layers too close')
        if sum(v.area for v in (*bottom,*top))>.04*1000*h:raise ValueError('Reference steel area upper bound exceeded')
    return out


def extend_cuts(base, polygon, *, origin, angle_deg, load_geometries, d_m):
    """Append H/I face-near and +/-d cuts to explicit base cuts, preserving IDs."""
    base=list(base)
    if not base or len({c.identifier for c in base})!=len(base) or polygon.geom_type!='Polygon' or polygon.is_empty or not polygon.is_valid or d_m<=0:raise ValueError('Invalid cut catalogue or region')
    a=np.deg2rad(angle_deg);R=np.array([[np.cos(a),np.sin(a)],[-np.sin(a),np.cos(a)]])
    bounds=Polygon((np.array(polygon.exterior.coords)-origin)@R.T).bounds
    sid=max(c.identifier for c in base)+1
    for j in (0,1):
        lo,hi=bounds[j],bounds[j+2];tlo,thi=bounds[1-j],bounds[3-j];positions=[]
        for g in load_geometries:
            if not g.intersects(polygon.buffer(d_m)):continue
            zz=(s.get_coordinates(g)-origin)@R.T
            for x in (zz[:,j].min(),zz[:,j].max()):positions.extend([x-1e-5,x+1e-5,x-d_m,x+d_m])
        bins=np.linspace(tlo,thi,max(1,ceil((thi-tlo)/1.0))+1)
        for x in np.unique(np.round(positions,5)):
            if not lo+1e-5<x<hi-1e-5:continue
            for l,r in zip(bins,bins[1:]):base.append(Cut(sid,'XY'[j],float(x),float(l),float(r)));sid+=1
    return base


class _CutCache:
    """One search only: fixed fields, common cuts, actions and load footprint."""
    def __init__(self):
        self.items={}
        self.checks={}
        self.remaining=64*1024**2

    def add(self,key,value):
        demands,shear,rejected,two_sided,traces=value
        size=sum(a.nbytes for a in demands)+shear.nbytes+512+256*(len(rejected)+len(two_sided))
        size+=sum(m.nbytes+v.nbytes+512 for _,m,v,_,_ in traces.values())
        if size<=self.remaining:
            self.items[key]=value
            self.remaining-=size


def _collect(field,cuts,direction,dr,elu,ids,outer,allow_rejected):
    rejected=[];two_sided=[]
    demands=[[],[]];shears=[];sources={}
    for c in cuts:
        if c.direction!=direction:continue
        try:traces=field.cut_traces(direction,c.x,c.lo,c.hi,d_region=dr,elu=elu,outer_depths_mm=outer)
        except ValueError as exc:
            if not allow_rejected:raise
            rejected.append(dict(cut=c.identifier,reason=str(exc)));continue
        if len(traces)==2:two_sided.append(c.identifier)
        for offset,r in traces:
            sources[c.identifier,offset]=(c,r['moment'],r['shear'],r['b_valid'],r['b_width'])
            for i in range(2):
                demands[i].append(np.vstack([np.c_[r[k],r['shifted_moment'][:,i],ids,np.full(len(ids),c.identifier),np.full(len(ids),offset)] for k in ('normal_plus','normal_minus')]))
            if r['b_valid']:shears.append(np.c_[r['shear'][elu],r['tension'][elu],ids[elu],np.full(elu.sum(),c.identifier),np.full(elu.sum(),offset)])
    if not all(demands):raise ValueError('No valid physical cuts in direction '+direction)
    q=np.concatenate(shears) if shears else np.empty((0,5))
    return tuple(np.concatenate(rows) for rows in demands),q,rejected,two_sided,sources


def check_region(field,cuts,cage,classes,material,*,load_union,fck,asw_by_direction,limits,allow_rejected=False,_cache=None):
    """Evaluate all supplied cuts and variants; keep governing index and cut ID.
    ELU and CAR/QP must be explicitly classified. B shear screening is separate
    from local D-region and punching resistance. Missing B cuts stay unavailable.
    """
    H=1000*field.H;depths=depth(cage,H);classes=np.asarray(classes);cuts=tuple(cuts)
    if (classes.shape!=(len(field.local),) or not set(classes)<={'ELU','ELS_C','ELS_F','ELS_QP'}
            or not {'ELU','ELS_C','ELS_QP'}<=set(classes) or not cuts or len({c.identifier for c in cuts})!=len(cuts)
            or any(c.direction not in 'XY' or len(c.direction)!=1 for c in cuts) or not np.isfinite(fck) or not 0<fck<=50):raise ValueError('Invalid cut or combination catalogue')
    if set(asw_by_direction)!={'X','Y'} or any(not np.isfinite(v) or v<0 for v in asw_by_direction.values()):raise ValueError('Invalid shear steel inputs')
    if set(limits)!={'sigma_c_C','sigma_c_QP','sigma_s_C','wk_QP'} or any(not np.isfinite(v) or v<=0 for v in limits.values()):raise ValueError('Explicit positive service limits required')
    elu=classes=='ELU';car=classes=='ELS_C';qp=classes=='ELS_QP';sls=car|qp;ids=np.arange(len(classes));dr=load_union.buffer(min(depths.values())/1000)
    result={};shear={};rejected=[];two_sided=[]
    for direction in 'XY':
        names=[direction+' inf',direction+' sup'];bs=[tuple(cage[n]) for n in names];ab,zb=layers(bs[0],H);at,zt=layers(bs[1],H)
        outer=(zb[0],zt[0])
        key=(id(field),direction,min(depths.values()),outer)
        cached=None if _cache is None else _cache.items.get(key)
        if cached is None:
            cached=_collect(field,cuts,direction,dr,elu,ids,outer,allow_rejected)
            if _cache is not None:
                _cache.add(key,cached)
        demands,q,failed,both,sources=cached
        rejected.extend(dict(item) for item in failed)
        two_sided.extend(both)
        # Only identical layers on both faces of this direction may share
        # resistance checks. The cut key includes the cage-dependent D zone.
        check_key=(key,tuple(bs))
        if _cache is not None and check_key in _cache.checks:
            faces,shear[direction]=deepcopy(_cache.checks[check_key])
            result.update(faces)
            continue
        d=min(depths[n] for n in names);rho=min(.02,min(ab.sum(),at.sum())/(1000*d));k=min(2,1+sqrt(200/d))
        vrmax=.9*d*.6*(1-fck/250)*material.fcd/2
        if len(q):
            vrd=np.maximum(0,(max(.035*k**1.5*sqrt(fck),.12*k*(100*rho*fck)**(1/3))-.15*q[:,1]/H)*d);vrs=asw_by_direction[direction]*.9*d*material.fyd/1e6
            def gov(values):
                i=int(np.argmax(values));return dict(value=float(values[i]),variant=int(q[i,2]),cut=int(q[i,3]),trace_offset_m=float(q[i,4]))
            shear[direction]=dict(VEd=gov(q[:,0]),strut=gov(q[:,0]/vrmax),unreinforced=gov(q[:,0]/np.maximum(vrd,1e-9)),reinforced=gov(q[:,0]/vrs) if vrs>0 else None,status='screening')
        else:shear[direction]=dict(status='no_B_section')
        for i,n in enumerate(names):
            aa,zz,ao,zo=(ab,zb,at,zt) if i==0 else (at,zt,ab,zb)
            Y=np.r_[H-zz,zo];A=np.r_[aa,ao];p=demands[i];ix=p[:,2].astype(int);U=p[elu[ix]];S=p[sls[ix]];Q=qp[S[:,2].astype(int)];outer=bs[i][0]
            u,_,valid=interaction(H,Y,A,material,U[:,:2]);v=service(H,Y,A,material,S[:,:2],Q,cover=outer.depth_mm-outer.phi_mm/2,spacing=outer.spacing_mm,phi=outer.phi_mm)
            def gov(values,rows):
                j=int(np.argmax(values))
                variant,cut,offset=int(rows[j,2]),int(rows[j,3]),float(rows[j,4])
                c,m,v,valid_b,width=sources[cut,offset]
                before=float(m[variant,i])
                final=float(rows[j,1])
                return dict(value=float(values[j]),variant=variant,cut=cut,trace_offset_m=offset,
                            N=float(rows[j,0]),M=final,station_m=float(c.x),lo_m=float(c.lo),hi_m=float(c.hi),
                            M_before=before,M_shift=final-before,
                            V_shift=float(v[variant]) if valid_b and elu[variant] else None,
                            B_width_m=float(width) if valid_b else None)
            checks=dict(NM=gov(u,U),sigma_c_C=gov(v['sigma_c'][~Q],S[~Q]),sigma_c_QP=gov(v['sigma_c'][Q],S[Q]),sigma_s_C=gov(v['sigma_s'][~Q],S[~Q]),wk_QP=gov(v['wk'][Q],S[Q]))
            util=max(checks['NM']['value'],*(checks[key]['value']/limit for key,limit in limits.items()))
            result[n]=dict(checks=checks,utilization=util,As_mm2_m=float(aa.sum()),invalid_NM_states=int((~valid).sum()),max_service_residual=float(v['residual'].max()),states=len(U)+len(S))
        if _cache is not None and key in _cache.items and _cache.remaining>=16384:
            _cache.checks[check_key]=({n:result[n] for n in names},shear[direction])
            _cache.remaining-=16384
    return dict(faces=result,shear=shear,rejected_cuts=rejected,two_sided_cuts=two_sided,design_eligible=False,complete_cut_screening=not rejected)
