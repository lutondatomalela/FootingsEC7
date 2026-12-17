"""Geometry-only partition of perforated domains for native TriMesh.
No structural nodes/cells generated here. Artificial interfaces carry no
physical section meaning; no input boundary moves or property priority.
"""
import numpy as np
from shapely.geometry import Polygon,LineString,Point
from shapely.ops import split,unary_union
from .foundation_network import NetworkError
from .network_native_conforming import minimum_convex_angle


def _shortest(poly):
    return min(float(np.linalg.norm(np.diff(np.asarray(r.coords),axis=0),axis=1).min()) for r in [poly.exterior,*poly.interiors])


def partition_perforated(poly, *, strategy="hole_first"):
    if strategy not in ("hole_first","angle_first"):raise NetworkError("Perforated: unknown geometric partition strategy.")
    if not isinstance(poly,Polygon) or not poly.is_valid or poly.area<=0:
        raise NetworkError('Perforated: invalid domain.')
    pending=[poly];done=[];history=[]
    while pending:
        g=pending.pop(0)
        if not g.interiors:
            done.append(g);continue
        hole=max((Polygon(r) for r in g.interiors),key=lambda p:p.area)
        center=np.asarray(hole.representative_point().coords[0]);bounds=g.bounds
        span=2*np.hypot(bounds[2]-bounds[0],bounds[3]-bounds[1]);best=None
        for theta in (0,90,45,135,30,60,120,150,15,75,105,165):
            v=np.array([np.cos(np.deg2rad(theta)),np.sin(np.deg2rad(theta))]);normal=np.array([-v[1],v[0]])
            for frac in (0.,.05,-.05,.12,-.12,.22,-.22):
                c=center+frac*np.sqrt(hole.area)*normal
                if not hole.contains(Point(c)):continue
                line=LineString([c-span*v,c+span*v]);parts=[p for p in split(g,line).geoms if p.geom_type=='Polygon']
                holes=sum(len(p.interiors) for p in parts)
                if len(parts)<2 or holes>=len(g.interiors) or any(not p.is_valid or p.area<1e-8 for p in parts):continue
                try:angle=minimum_convex_angle(parts)[0];short=min(_shortest(p) for p in parts)
                except NetworkError:continue
                if angle<10-1e-8 or short<1e-7:continue
                score=(len(g.interiors)-holes,min(angle,45.),min(short,.05),-len(parts)) if strategy=="hole_first" else (min(angle,60.),len(g.interiors)-holes,short,-len(parts))
                if best is None or score>best[0]:best=(score,parts,theta,c.tolist(),angle,short)
        if best is None:raise NetworkError('Perforated: no admissible straight subdivision; geometry preserved.')
        _,parts,theta,c,angle,short=best
        history.append(dict(holes_before=len(g.interiors),holes_after=sum(len(p.interiors) for p in parts),parts=len(parts),angle_deg=theta,point=c,min_sector_deg=angle,min_edge_m=short))
        pending.extend(parts)
    merged=unary_union(done);tol=max(1e-8,poly.area*1e-8)
    if merged.symmetric_difference(poly).area>tol or abs(sum(p.area for p in done)-poly.area)>tol:raise NetworkError('Perforated: area/overlap audit failed.')
    return done,history


def canonical_shared_regions(regions, reference):
    """Materialize common geometric vertices before overlay. Independently
    split polygons can otherwise exhibit zero-width cracks in GEOS. Reuse
    existing 1e-10 m coordinate identity policy, not engineering snapping.
    Validate each region and the original physical boundary/topology.
    """
    from math import dist
    from shapely.geometry.polygon import orient
    from .network_native_conforming import _key
    coords={}
    def add(q):
        q=tuple(map(float,q));k=_key(q)
        if k in coords and dist(q,coords[k])>2e-10:raise NetworkError('Canonical region: coordinate collision.')
        coords.setdefault(k,q);return k
    src=[orient(p,1.) for p in regions]
    if any(p.interiors or not p.is_valid for p in src):raise NetworkError('Canonical region: simple valid polygons required.')
    allv={add(q) for p in src for q in list(p.exterior.coords)[:-1]};out=[];max_error=0.
    for p in src:
        raw=list(p.exterior.coords)[:-1];ring=[]
        for a,b in zip(raw,raw[1:]+raw[:1]):
            seg=LineString([a,b]);ring.append(add(a))
            ring.extend(k for _,k in sorted((seg.project(Point(coords[k])),k) for k in allv if seg.distance(Point(coords[k]))<=1e-10 and dist(coords[k],a)>1e-9 and dist(coords[k],b)>1e-9))
        q=Polygon([coords[k] for k in ring]);error=q.boundary.hausdorff_distance(p.boundary);max_error=max(max_error,error)
        if len(set(ring))!=len(ring) or not q.is_valid or error>2e-10 or abs(q.area-p.area)>1e-8:raise NetworkError('Canonical region: geometry changed beyond floating-point identity.')
        out.append(q)
    merged=unary_union(out)
    if merged.geom_type!='Polygon' or len(merged.interiors)!=len(reference.interiors) or merged.boundary.hausdorff_distance(reference.boundary)>2e-10 or abs(merged.area-reference.area)>1e-8 or abs(sum(p.area for p in out)-reference.area)>1e-8:raise NetworkError('Canonical region: original physical topology not conserved.')
    return out,dict(max_region_boundary_displacement_m=max_error,union_boundary_displacement_m=merged.boundary.hausdorff_distance(reference.boundary),area_error_m2=abs(merged.area-reference.area),holes=len(merged.interiors))
