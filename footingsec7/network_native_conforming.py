"""Experimental conforming physical partitions using shared native line mesh IDs.

Python partitions geometry only. All FE nodes along lines and cells are generated
by OpenSeesPy mesh('line') / mesh('tri'). A shared line mesh is reused verbatim
in both adjacent native subdomains; no custom triangulation or fallback.
"""
from collections import Counter,defaultdict
from math import ceil,dist,degrees,acos
import numpy as np
import shapely
from shapely.geometry import Polygon,Point,LineString
from shapely.geometry.polygon import orient
from shapely.ops import unary_union,split
from .foundation_network import NetworkError
from .network_footprint import footprint_vertices
from .network_native_mesh import _recover_native_tri_domain

ENGINE='OPENSEES_SHARED_LINE_CONFORMING_T3_2D_DEV37_1'
EPS=1e-9

def _key(v):return tuple(round(float(x),10) for x in v)
def _edge(a,b):return tuple(sorted((_key(a),_key(b))))

def minimum_convex_angle(domains):
    """Necessary geometry condition: incident triangle angles sum to the
    convex sector. A sector <10 degrees cannot meet the unchanged T3 gate.
    No coordinate snapping or geometric relaxation is performed.
    """
    smallest=(180.,None,None)
    for i,polygon in enumerate(domains):
        pts=np.asarray(orient(polygon,1.).exterior.coords[:-1],float)
        for j,q in enumerate(pts):
            a=pts[j-1]-q;b=pts[(j+1)%len(pts)]-q
            la,lb=np.linalg.norm(a),np.linalg.norm(b)
            if min(la,lb)<=EPS:raise NetworkError('Native conforming: degenerate geometric sector.')
            # a points backward; a cross b < 0 is convex for CCW ring.
            if a[0]*b[1]-a[1]*b[0]>=0:continue
            theta=degrees(acos(float(np.clip((a@b)/(la*lb),-1.,1.))))
            if theta<smallest[0]:smallest=(theta,i,tuple(map(float,q)))
    return smallest

def require_quality_sectors(domains):
    theta,i,q=minimum_convex_angle(domains)
    if theta<10.-1e-8:
        raise NetworkError(f'Native conforming: exact convex sector {theta:.9f}° < 10° at subdomain {i}, {q}; unchanged mesh quality gate is geometrically impossible.')
    return theta

def prepare_conforming(p,positions,h,planes,*,check_sectors=True):
    if not np.isfinite(h) or h<=0:raise NetworkError('Native conforming: invalid step.')
    raw=footprint_vertices(p.footprint_local,p.B,p.L) or ((-p.B/2,-p.L/2),(p.B/2,-p.L/2),(p.B/2,p.L/2),(-p.B/2,p.L/2));poly=orient(Polygon(raw),1.)
    if not poly.is_valid or poly.interiors or poly.area<=EPS:raise NetworkError('Native conforming: invalid domain.')
    anchor=(0.,0.) if poly.covers(Point(0,0)) else tuple(poly.representative_point().coords[0]);anchors=[]
    for q in [anchor,*[v[2:] for v in positions]]:
        q=tuple(map(float,q))
        if not poly.buffer(EPS).covers(Point(q)):raise NetworkError('Native conforming: anchor outside.')
        if not any(dist(a,q)<EPS for a in anchors):anchors.append(q)
    if any(EPS<dist(a,b)<.01 for i,a in enumerate(anchors) for b in anchors[i+1:]):raise NetworkError('Native conforming: distinct anchors <10 mm.')
    cuts=[];cut_meta=[];verts=np.asarray(poly.exterior.coords)
    for i,plane in enumerate(planes):
        o=np.asarray(plane['origin'],float);n=np.asarray(plane['normal'],float)
        if o.shape!=(2,) or n.shape!=(2,) or not np.isfinite(np.r_[o,n]).all() or abs(np.linalg.norm(n)-1)>1e-8:raise NetworkError('Native conforming: invalid plane.')
        t=np.array([-n[1],n[0]]);span=float(np.max(np.linalg.norm(verts-o,axis=1))+1);line=LineString([o-span*t,o+span*t]);inter=line.intersection(poly).difference(poly.boundary)
        if inter.length<=1e-8:raise NetworkError('Native conforming: requested plane has no interior.')
        # Split with the complete line, avoiding roundoff at clipped endpoints.
        # No geometric offset of the physical cut.
        cuts.append(line);cut_meta.append((plane.get('id',str(i)),inter,o,n))
    domains=[poly]
    for line in cuts:
        domains=[orient(q,1.) for g in domains for q in split(g,line).geoms if q.geom_type=='Polygon']
    if not domains or any(g.interiors or not g.is_valid or g.area<=1e-10 for g in domains):raise NetworkError('Native conforming: unsupported partition.')
    min_sector=require_quality_sectors(domains) if check_sectors else minimum_convex_angle(domains)[0]
    merged=unary_union(domains);tol=max(1e-8,poly.area*1e-8)
    if merged.symmetric_difference(poly).area>tol or sum(g.area for g in domains)-merged.area>tol:raise NetworkError('Native conforming: partition not conservative.')
    # Insert exact physical anchors that are genuinely on a ring edge. Keep
    # separate nearby anchors in the interior; never snap a physical station.
    coordinates={};rings=[];domain_inner=[]
    def register(v):
        k=_key(v);v=tuple(map(float,v))
        if k in coordinates and dist(coordinates[k],v)>2e-10:raise NetworkError('Native conforming: coordinate key collision.')
        coordinates.setdefault(k,v);return k
    for g in domains:
        raw=list(g.exterior.coords)[:-1];ring=[]
        for a,b in zip(raw,raw[1:]+raw[:1]):
            seg=LineString([a,b]);inter=sorted((seg.project(Point(q)),q) for q in anchors if seg.distance(Point(q))<1e-10 and dist(q,a)>EPS and dist(q,b)>EPS)
            ring.append(register(a));ring.extend(register(q) for _,q in inter)
        if len(set(ring))!=len(ring):raise NetworkError('Native conforming: repeated ring vertex.')
        rings.append(ring);domain_inner.append([register(q) for q in anchors if g.contains(Point(q)) and g.boundary.distance(Point(q))>1e-10])
    edges=Counter(_edge(a,b) for ring in rings for a,b in zip(ring,ring[1:]+ring[:1]));neighbors=defaultdict(list)
    for a,b in edges:
        L=dist(coordinates[a],coordinates[b]);neighbors[a].append(L);neighbors[b].append(L)
        if L<=EPS:raise NetworkError('Native conforming: degenerate edge.')
    if any(v not in (1,2) for v in edges.values()):raise NetworkError('Native conforming: non-manifold partition.')
    # A single common grading of each physical line, reused by both domains.
    graded={};steps={}
    for a,b in edges:
        va=np.array(coordinates[a]);vb=np.array(coordinates[b]);L=dist(va,vb);ts={0.,1.}
        for sign,key in ((1,a),(-1,b)):
            d=min(h,min(neighbors[key]))
            while d<min(h,L/2):ts.add(d/L if sign==1 else 1-d/L);d*=2
        pp=[register((1-t)*va+t*vb) for t in sorted(ts)];es=[]
        for u,v in zip(pp,pp[1:]):
            e=_edge(u,v);L0=dist(coordinates[u],coordinates[v]);steps[e]=min(h,L0/2);es.append(e)
        graded[(a,b)]=es
    d_edges=[[e for a,b in zip(ring,ring[1:]+ring[:1]) for e in graded[_edge(a,b)]] for ring in rings]
    if any(len(set(es))!=len(es) for es in d_edges):raise NetworkError('Native conforming: repeated boundary line.')
    # Detect a cut not actually represented in the geometry arrangement.
    shared=unary_union([LineString([coordinates[a],coordinates[b]]) for (a,b),c in edges.items() if c==2])
    for label,geom,_,_ in cut_meta:
        if geom.difference(shared.buffer(1e-8)).length>1e-7:raise NetworkError(f'Native conforming: physical cut not covered ({label}).')
    estimated=int(ceil(3*poly.area/h**2+sum(ceil(dist(coordinates[a],coordinates[b])/step)+1 for (a,b),step in steps.items())+len(anchors)+100*len(domains)))
    return dict(poly=poly,anchor=anchor,anchors=anchors,coordinates=coordinates,domains=domains,domain_edges=d_edges,domain_inner=domain_inner,steps=steps,cut_meta=cut_meta,estimated=estimated,min_convex_sector_deg=min_sector)

def audit_physical_interfaces(points,faces,cut_meta):
    """Independent coverage by shared element edges for Q4 and T3."""
    edges=Counter(tuple(sorted((a,b))) for ids in faces for a,b in zip(ids,ids[1:]+ids[:1]));cut_results=[]
    for label,g,o,n in cut_meta:
        chosen=[]
        for (a,b),count in edges.items():
            q=np.asarray([points[a],points[b]]);
            if count==2 and np.max(np.abs((q-o)@n))<=1e-8:chosen.append(LineString(q))
        actual=unary_union(chosen);missing=g.difference(actual.buffer(1e-8)).length;extra=actual.difference(g.buffer(1e-8)).length
        if max(missing,extra)>1e-7 or abs(actual.length-g.length)>1e-7:raise NetworkError(f'Native conforming: internal interface not conforming ({label}).')
        cut_results.append(dict(id=label,length_m=g.length,native_edge_length_m=actual.length,edge_count=len(chosen),missing_m=missing,extra_m=extra))
    return cut_results

def native_conforming_plate(ops,p,plan,h,max_nodes):
    poly=plan['poly'];estimated=plan['estimated']
    require_quality_sectors(plan['domains'])
    if estimated>max_nodes:raise NetworkError(f'Native conforming: budget exceeded ({estimated}>{max_nodes}).')
    # Generate geometry in its physical XY plane, avoiding the native 3D
    # TriMesh plane reconstruction from potentially collinear corner tags.
    # tri31 is TEMPORARY connectivity only; analysis remains ASDShellT3.
    ops.wipe();ops.model('basic','-ndm',2,'-ndf',2);ops.nDMaterial('ElasticIsotropic',1,p.Ecm_MPa*1000,p.nu)
    xy=plan['coordinates'];tags={v:i for i,v in enumerate(sorted(xy),1)}
    for v,i in tags.items():ops.node(i,*xy[v])
    mt=100;line_tags={}
    for (a,b),step in sorted(plan['steps'].items()):
        mt+=1;line_tags[(a,b)]=mt;ops.mesh('line',mt,2,tags[a],tags[b],0,2,step)
    domain_counts=[]
    for g,edges,inner in zip(plan['domains'],plan['domain_edges'],plan['domain_inner']):
        line=[line_tags[e] for e in edges]
        for q in inner:
            mt+=1;ops.mesh('line',mt,1,tags[q],0,2,h);line.append(mt)
        mt+=1;before=set(ops.getEleTags());ops.mesh('tri',mt,len(line),*line,0,2,h,'tri31',p.h,'PlaneStress',1);new=set(ops.getEleTags())-before
        if not new:raise NetworkError('Native conforming: native subdomain produced zero elements.')
        cells=[Polygon([ops.nodeCoord(t)[:2] for t in ops.eleNodes(e)]) for e in new];u=unary_union(cells);tol=max(1e-8,g.area*1e-8)
        if u.symmetric_difference(g).area>tol or sum(c.area for c in cells)-u.area>tol:raise NetworkError('Native conforming: native subdomain coverage/overlap failed.')
        domain_counts.append(len(new))
        if len(ops.getNodeTags())>max_nodes:raise NetworkError('Native conforming: generated node budget exceeded.')
    points,faces,areas,center,lookup,audit=_recover_native_tri_domain(ops,p,poly,plan['anchor'],list(xy.values()),h,max_nodes,estimated)
    cut_results=audit_physical_interfaces(points,faces,plan['cut_meta'])
    audit.update(generator=ENGINE,subdomains=len(domain_counts),subdomain_elements=domain_counts,shared_native_lines=sum(v==2 for v in Counter(e for es in plan['domain_edges'] for e in es).values()),conforming_cuts=cut_results,min_convex_sector_deg=plan['min_convex_sector_deg'],scratch_ndm=2,scratch_element='tri31',design_eligible=False)
    if 'feature_grading' in plan:audit['feature_grading']=dict(plan['feature_grading'])
    return points,faces,areas,center,lookup,audit
