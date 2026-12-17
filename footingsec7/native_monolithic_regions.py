"""Experimental planar region arrangement, native OpenSees connectivity only.
Region boundaries are geometric constraints, never meshed in Python. Shared
line tags are reused across regions. No inference of slab levels or thickness
compatibility; the caller must explicitly establish the physical hypothesis.
"""
from collections import Counter,defaultdict
from math import ceil,dist
from types import SimpleNamespace
import numpy as np
from shapely.geometry import Polygon,Point,LineString
from shapely.geometry.polygon import orient
from shapely.ops import unary_union
from .foundation_network import NetworkError
from .network_native_conforming import _key,_edge,require_quality_sectors,native_conforming_plate
from .native_feature_grading import grade_by_features

POLICY='NATIVE_MONOLITHIC_REGIONS_DEV41_1'

def prepare_regions(regions,h,*,max_nodes=60000):
    if not regions or not np.isfinite(h) or h<=0:raise NetworkError('Monolithic: invalid region/step.')
    if any(p.geom_type!='Polygon' for p in regions):raise NetworkError('Monolithic: polygon regions required.')
    regions=[orient(p,1.) for p in regions]
    if any(p.geom_type!='Polygon' or not p.is_valid or p.interiors or p.area<=1e-10 for p in regions):raise NetworkError('Monolithic: invalid or perforated region.')
    poly=unary_union(regions);tol=max(1e-8,poly.area*1e-8)
    if poly.geom_type!='Polygon' or not poly.is_valid or abs(sum(p.area for p in regions)-poly.area)>tol:raise NetworkError('Monolithic: overlap or disconnected union.')
    angle=require_quality_sectors(regions);coords={}
    def add(q):
        q=tuple(map(float,q));k=_key(q)
        if k in coords and dist(coords[k],q)>2e-10:raise NetworkError('Monolithic: coordinate key collision.')
        coords.setdefault(k,q);return k
    allv={add(q) for p in regions for q in list(p.exterior.coords)[:-1]};rings=[]
    for p in regions:
        raw=list(p.exterior.coords)[:-1];ring=[]
        for a,b in zip(raw,raw[1:]+raw[:1]):
            seg=LineString([a,b]);ring.append(add(a))
            interior=sorted((seg.project(Point(coords[k])),k) for k in allv if seg.distance(Point(coords[k]))<=1e-10 and dist(coords[k],a)>1e-9 and dist(coords[k],b)>1e-9)
            ring.extend(k for _,k in interior)
        if len(set(ring))!=len(ring):raise NetworkError('Monolithic: repeated ring vertex.')
        rings.append(ring)
    counts=Counter(_edge(a,b) for r in rings for a,b in zip(r,r[1:]+r[:1]));neighbors=defaultdict(list)
    for a,b in counts:
        L=dist(coords[a],coords[b]);neighbors[a].append(L);neighbors[b].append(L)
        if L<=1e-9:raise NetworkError('Monolithic: degenerate segment.')
    if any(n not in (1,2) for n in counts.values()):raise NetworkError('Monolithic: nonmanifold arrangement.')
    bd=unary_union([LineString([coords[a],coords[b]]) for (a,b),c in counts.items() if c==1]);shared=unary_union([LineString([coords[a],coords[b]]) for (a,b),c in counts.items() if c==2]);expected=unary_union([p.boundary for p in regions]).difference(poly.boundary)
    if bd.difference(poly.boundary.buffer(1e-8)).length>1e-7 or poly.boundary.difference(bd.buffer(1e-8)).length>1e-7 or expected.difference(shared.buffer(1e-8)).length>1e-7 or shared.difference(expected.buffer(1e-8)).length>1e-7:raise NetworkError('Monolithic: region arrangement incomplete.')
    graded={};steps={}
    for a,b in counts:
        va=np.array(coords[a]);vb=np.array(coords[b]);L=dist(va,vb);ts={0.,1.}
        for sign,key in ((1,a),(-1,b)):
            d=min(h,min(neighbors[key]))
            while d<min(h,L/2):ts.add(d/L if sign==1 else 1-d/L);d*=2
        pp=[add((1-t)*va+t*vb) for t in sorted(ts)];es=[]
        for u,v in zip(pp,pp[1:]):
            e=_edge(u,v);steps[e]=min(h,dist(coords[u],coords[v])/2);es.append(e)
        graded[(a,b)]=es
    de=[[e for a,b in zip(r,r[1:]+r[:1]) for e in graded[_edge(a,b)]] for r in rings]
    anchor=coords[rings[0][0]];est=int(ceil(3*poly.area/h**2+sum(ceil(dist(coords[a],coords[b])/s)+1 for (a,b),s in steps.items())+100*len(regions)))
    if est>max_nodes:raise NetworkError('Monolithic: preventive node budget exceeded.')
    return dict(poly=poly,domains=regions,anchor=anchor,anchors=[anchor],coordinates=coords,domain_edges=de,domain_inner=[[] for _ in regions],steps=steps,cut_meta=[],estimated=est,min_convex_sector_deg=angle,expected_shared=shared)

def mesh_regions(ops,regions,h,*,E_MPa,nu,height,max_nodes=60000,feature_factor=.25):
    plan=prepare_regions(regions,h,max_nodes=max_nodes);plan=grade_by_features(plan,h,max_nodes,factor=feature_factor)
    p=SimpleNamespace(name='Monolithic regions',Ecm_MPa=E_MPa,nu=nu,h=height)
    try:pts,faces,weights,_,_,audit=native_conforming_plate(ops,p,plan,h,max_nodes)
    finally:ops.wipe()
    xy=np.asarray(pts);owners=[];per_area=np.zeros(len(regions));first=np.zeros((len(regions),2));edge_owners=defaultdict(list)
    for f in faces:
        c=Polygon(xy[list(f)]);j=[i for i,g in enumerate(regions) if g.buffer(1e-9).covers(c)]
        if len(j)!=1:raise NetworkError('Monolithic: element material/contact region ambiguous.')
        k=j[0];owners.append(k);per_area[k]+=c.area;first[k]+=c.area*np.asarray(c.centroid.coords[0])
        for a,b in zip(f,f[1:]+f[:1]):edge_owners[tuple(sorted((a,b)))].append(k)
    shared=unary_union([LineString(xy[list(e)]) for e,ks in edge_owners.items() if len(set(ks))==2]);expected=plan['expected_shared']
    if abs(shared.length-expected.length)>1e-7 or shared.difference(expected.buffer(1e-8)).length>1e-7 or expected.difference(shared.buffer(1e-8)).length>1e-7:raise NetworkError('Monolithic: missing native shared material/contact edge.')
    for i,g in enumerate(regions):
        if abs(per_area[i]-g.area)>1e-7 or np.max(abs(first[i]-g.area*np.asarray(g.centroid.coords[0])))>1e-7:raise NetworkError('Monolithic: area/first moment of region not conserved.')
    audit.update(policy=POLICY,union_holes=len(plan['poly'].interiors),region_areas_m2=per_area.tolist(),region_first_moments_m3=first.tolist(),shared_region_length_m=float(shared.length),expected_shared_length_m=float(expected.length),design_eligible=False)
    return xy,faces,owners,audit
