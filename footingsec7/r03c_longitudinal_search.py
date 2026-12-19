"""Finite longitudinal cage search on common physical strips across meshes.
Not a global reinforcement optimum; B shear, punching and D regions do not
become approved by a successful longitudinal screening.
"""
from math import ceil
import numpy as np
import shapely as s
from shapely.geometry import Polygon,box,LineString
from .r03c_region_design import Cut,depth,extend_cuts,check_region,_CutCache


def seed_cuts(polygon, *, origin, angle_deg, d_m, load_geometries):
    """Mesh-independent reference-style regular and loaded-face stations.
    Only rectangles aligned to the physical parent's local axes are supported.
    """
    if not np.isfinite(d_m) or d_m<=0 or polygon.geom_type!='Polygon' or not polygon.is_valid or polygon.is_empty or polygon.interiors:
        raise ValueError('Invalid rectangular design region')
    a=np.deg2rad(angle_deg);R=np.array([[np.cos(a),np.sin(a)],[-np.sin(a),np.cos(a)]])
    local=Polygon((np.array(polygon.exterior.coords)-np.asarray(origin))@R.T);bounds=local.bounds
    if local.symmetric_difference(box(*bounds)).area>max(1e-8,local.area*1e-9):raise ValueError('Design region is not a local rectangle')
    rows=[]
    for j in (0,1):
        lo,hi=bounds[j],bounds[j+2];tlo,thi=bounds[1-j],bounds[3-j]
        if hi-lo<=2e-5 or thi-tlo<=2e-5:raise ValueError('Design region too small')
        pos=list(np.linspace(lo+1e-5,hi-1e-5,max(3,ceil((hi-lo)/(d_m/2))+1)))
        for g in load_geometries:
            if not g.intersects(polygon.buffer(d_m)):continue
            v=(s.get_coordinates(g)-origin)@R.T
            for face,sign in [(v[:,j].min(),-1),(v[:,j].max(),1)]:
                for x in (face,face+sign*d_m):
                    if lo+1e-6<x<hi-1e-6:pos.append(x+sign*1e-6)
        bins=np.linspace(tlo,thi,max(1,ceil(thi-tlo))+1)
        for x in np.unique(np.round(pos,5)):
            if not lo<x<hi:continue
            for l,r in zip(bins,bins[1:]):rows.append(Cut(len(rows)+1,'XY'[j],float(x),float(l),float(r)))
    return rows


def select_longitudinal(fields, classes, candidates, material, *, polygon, origin, angle_deg,
                        load_geometries, fck, fyk, asw_by_direction, limits, base=None,
                        max_cuts=100000, seed_support_polygon=None):
    """Choose least total As among supplied complete cages satisfying the strip screening.
    All candidates use the union of their physical cuts, on every supplied mesh.
    Invalid/rejected candidates remain visible; no geometry or project is modified.
    """
    if not fields or not candidates or not np.isfinite(fyk) or fyk<=0 or type(max_cuts)!=int or max_cuts<=0:
        raise ValueError('Invalid search input')
    fields=dict(fields);candidates=dict(candidates);H=1000*next(iter(fields.values())).H
    origin=np.asarray(origin,float);a=np.deg2rad(angle_deg);R=np.array([[np.cos(a),np.sin(a)],[-np.sin(a),np.cos(a)]])
    if (origin.shape!=(2,) or not np.isfinite(np.r_[origin,angle_deg]).all() or any(abs(f.H-H/1000)>1e-10 or not np.allclose(f.origin,origin,rtol=0,atol=1e-9) or not np.allclose(f.R,R,rtol=0,atol=1e-12) for f in fields.values())):raise ValueError('Physical region frame and thickness must be identical across meshes')
    if any(not isinstance(n,str) or not n for n in candidates):raise ValueError('Candidate IDs must be nonempty text')
    loads=list(load_geometries);load_union=s.union_all(loads);eligible={};records={};unique={}
    base=None if base is None else tuple(base)
    support=polygon if seed_support_polygon is None else seed_support_polygon
    if not support.is_valid or support.is_empty or polygon.difference(support.buffer(1e-6)).area>1e-8:raise ValueError('Invalid explicit seed support domain')
    outside_region=0
    if base is not None:
        for c in base:
            if c.direction not in ('X','Y') or c.hi<=c.lo:raise ValueError('Invalid seed cut')
            ends=np.array([[c.x,c.lo],[c.x,c.hi]] if c.direction=='X' else [[c.lo,c.x],[c.hi,c.x]])@R+origin
            line=LineString(ends)
            if line.difference(support.buffer(1e-6)).length>1e-7:raise ValueError('Seed cut outside design region or explicit support domain')
            outside_region+=int(line.difference(polygon.buffer(1e-6)).length>1e-7)
    for name,cage in candidates.items():
        try:
            ds=depth(cage,H);area={k:sum(l.area for l in v) for k,v in cage.items()}
            minimum={k:max(.26*material.fct/fyk*1000*d,.0013*1000*d) for k,d in ds.items()}
            if any(area[k]<minimum[k]-1e-8 for k in area):raise ValueError('Minimum longitudinal reinforcement not met')
            d=min(ds.values())/1000
            seed=list(base) if base is not None else seed_cuts(polygon,origin=origin,angle_deg=angle_deg,d_m=d,load_geometries=loads)
            cuts=extend_cuts(seed,polygon,origin=origin,angle_deg=angle_deg,load_geometries=loads,d_m=d)
            for c in cuts:
                key=(c.direction,round(c.x,10),round(c.lo,10),round(c.hi,10))
                unique.setdefault(key,c)
            eligible[name]=(cage,sum(area.values()),minimum)
        except ValueError as exc:records[name]=dict(status='rejected_input',reason=str(exc))
    if len(unique)>max_cuts:raise ValueError('Common physical cut budget exceeded')
    common=[Cut(i+1,c.direction,c.x,c.lo,c.hi) for i,c in enumerate(unique.values())]
    cache=_CutCache()
    for name,(cage,area,minimum) in eligible.items():
        checks={};worst=None;ok=True
        for mesh,field in fields.items():
            try:r=check_region(field,common,cage,classes,material,load_union=load_union,fck=fck,asw_by_direction=asw_by_direction,limits=limits,allow_rejected=True,_cache=cache)
            except (ValueError,RuntimeError) as exc:
                checks[mesh]=dict(status='rejected',reason=str(exc));ok=False;continue
            util=max(v['utilization'] for v in r['faces'].values());worst=util if worst is None else max(worst,util);ok=ok and r['complete_cut_screening'] and util<=1
            checks[mesh]=dict(status='screening',utilization=util,detail=r)
        records[name]=dict(status='longitudinal_screen_satisfied' if ok else 'longitudinal_screen_not_demonstrated',As_total_mm2_m=area,As_min_mm2_m=minimum,max_utilization=worst,meshes=checks)
    passing=[n for n in eligible if records[n]['status']=='longitudinal_screen_satisfied']
    selected=min(passing,key=lambda n:(records[n]['As_total_mm2_m'],records[n]['max_utilization'],n)) if passing else None
    return dict(selected=selected,candidates=records,cuts=common,design_eligible=False,scope='longitudinal_NM_ELS_screen_only',seed_cuts_outside_region=outside_region)
