"""Experimental conforming QUAD mesh of a simple oblique polygon.
No approximation of the physical perimeter: Delaunay candidates are accepted
only with complete non-overlapping coverage and positive quality Jacobians.
Requires Shapely; no fallback to bounding rectangle. Not EC2 section recovery.
"""
from math import hypot, ceil
import numpy as np
from .foundation_network import NetworkError
from .network_adaptive_mesh import tributaries


class PolygonMeshQualityError(NetworkError):
    """No admissible subdivision for this nominal grid (not invalid input)."""

def geometry_library():
    try:
        from shapely.geometry import Polygon, Point, LineString
        from shapely.ops import unary_union
    except ImportError as exc:
        raise NetworkError('Malha poligonal: instale shapely>=2.0,<3 no ambiente do programa.') from exc
    return Polygon,Point,LineString,unary_union


def is_oblique(vertices):
    return bool(vertices) and any(abs(a[0]-b[0])>1e-8 and abs(a[1]-b[1])>1e-8
        for a,b in zip(vertices,vertices[1:]+vertices[:1]))


class PolygonMeshResourceError(NetworkError):
    """Explicit resource bound, not a geometric quality failure."""


def validate_polygon_floor_divisions(value):
    if type(value) is not int or not 32 <= value <= 64:
        raise NetworkError('Refinamento poligonal: número de divisões do limite entre 32 e 64 (inteiro).')
    return value


def polygon_seed_spacing(B,L,nx,ny,*,floor_divisions=32):
    """Nominal seed spacing; later quality recovery may vary actual cells.

    The default preserves the legacy mesh. Explicit larger divisors reduce
    the floor, subject to independent geometry and resource checks.
    """
    nominal=min(B/nx,L/ny)/2.
    floor=max(B,L)/float(validate_polygon_floor_divisions(floor_divisions))
    return dict(nominal_m=nominal,floor_m=floor,seed_m=max(nominal,floor),floor_active=nominal<=floor,floor_divisions=floor_divisions)


def polygon_quads(vertices,B,L,nx,ny,positions,*,floor_divisions=32,audit=None):
    from scipy.spatial import Delaunay, QhullError
    Polygon,Point,_,unary_union=geometry_library()
    poly=Polygon(vertices)
    if not poly.is_valid or poly.interiors or poly.area<=.01:
        raise NetworkError('Malha poligonal: perímetro inválido ou com furos.')
    v=list(poly.exterior.coords)[:-1]
    # Smaller nominal spacing in the narrow leg; avoid excessive node count.
    spacing=polygon_seed_spacing(B,L,nx,ny,floor_divisions=floor_divisions)
    step=spacing['seed_m']
    if audit is not None:
        audit.clear();audit.update(spacing)
    # Opt-in research path: bound allocation before Delaunay. The unchanged
    # default retains its historical behavior. Overall network cap is separate.
    seed_budget=2200 if floor_divisions>32 else None
    # The reference point is inside the real slab, not in an empty bounding box.
    ref=Point(0,0) if poly.covers(Point(0,0)) else poly.representative_point()
    for scale in (1.,.8,1.2):
        h=step*scale; points=[];index={};building_quads=False
        def add(x,y):
            key=(round(float(x),9),round(float(y),9))
            if key not in index:
                if seed_budget is not None and not building_quads and len(points)>=seed_budget:
                    raise PolygonMeshResourceError('Refinamento poligonal: excedido limite de 2200 sementes antes da triangulação.')
                index[key]=len(points);points.append((float(x),float(y)))
            return index[key]
        for a in v:add(*a)
        center=add(ref.x,ref.y);joins={}
        for i,side,x,y in positions:
            if i<0:continue
            if not poly.buffer(1e-8).covers(Point(x,y)):
                raise NetworkError('Malha poligonal: extremo físico fora da área real.')
            joins[i,side]=add(x,y)
        anchors=points[:]
        lengths=[hypot(b[0]-a[0],b[1]-a[1]) for a,b in zip(v,v[1:]+v[:1])]
        for i,(a,b) in enumerate(zip(v,v[1:]+v[:1])):
            length=lengths[i];n=max(1,ceil(length/h));ts={j/n for j in range(1,n)}
            # Grade mesh near short edges without modifying their geometry.
            for side,near in ((0,lengths[i-1]),(1,lengths[(i+1)%len(v)])):
                d=min(h,near)
                while d<min(h,length/2):
                    ts.add(d/length if not side else 1-d/length);d*=2
            for t in sorted(ts):
                x=a[0]+t*(b[0]-a[0]);y=a[1]+t*(b[1]-a[1]);
                if all(hypot(x-c,y-d)>1e-7 for c,d in anchors):add(x,y)
        xmin,ymin,xmax,ymax=poly.bounds
        for x in np.arange(xmin+h/2,xmax,h):
            for y in np.arange(ymin+h/2,ymax,h):
                p=Point(x,y)
                if poly.contains(p) and poly.boundary.distance(p)>.25*h and all(hypot(x-a,y-b)>.25*h for a,b in anchors):add(x,y)
        try:tri=Delaunay(np.asarray(points))
        except QhullError:continue
        seed_count=len(points);faces=[];weights={};triangles=[];building_quads=True
        try:
            for inds in tri.simplices:
                ids=list(map(int,inds));a,b,c=[np.array(points[i]) for i in ids]
                signed=np.linalg.det(np.column_stack((b-a,c-a)))
                if abs(signed)<1e-12:continue
                if signed<0:ids[1],ids[2]=ids[2],ids[1]
                tr=Polygon([points[i] for i in ids])
                if tr.difference(poly).area>1e-9:continue
                triangles.append(tr)
                mids=[add(*((np.array(points[ids[i]])+np.array(points[ids[(i+1)%3]]))/2)) for i in range(3)]
                g=add(*np.mean([points[i] for i in ids],axis=0))
                for i in range(3):
                    q=(ids[i],mids[i],g,mids[(i-1)%3]);wa=tributaries([points[t] for t in q]);faces.append(q)
                    for k,w in zip(q,wa):weights[k]=weights.get(k,0.)+float(w)
            if not triangles or poly.symmetric_difference(unary_union(triangles)).area>max(1e-8,poly.area*1e-8):continue
            if abs(sum(weights.values())-poly.area)>max(1e-8,poly.area*1e-8):continue
            if any(k not in weights for k in (center,*joins.values())):continue
            if any(abs(sum(points[k][i]*w for k,w in weights.items())-poly.area*coord)>max(1e-7,poly.area*1e-8) for i,coord in enumerate((poly.centroid.x,poly.centroid.y))):continue
            # Delaunay triangulation is non-overlapping. Subdivision uses shared
            # edge midpoints; check that each mesh boundary edge lies on polygon.
            from collections import Counter
            edges=Counter(tuple(sorted((a,b))) for q in faces for a,b in zip(q,q[1:]+q[:1]))
            if any(n>2 for n in edges.values()):continue
            if any(poly.boundary.distance(Point(*((np.array(points[a])+np.array(points[b]))/2)))>1e-7 for (a,b),n in edges.items() if n==1):continue
            if audit is not None:audit.update(generator='Delaunay — subdivisão QUAD',accepted_seed_m=h,seed_scale=scale,triangulation_seeds=seed_count,elements=len(faces))
            return points,faces,weights,center,joins
        except PolygonMeshResourceError:raise
        except NetworkError:continue
    # The unconstrained regular seeds may leave sliver triangles next to short
    # re-entrant edges. Refine the original exact boundary, not the footprint.
    return _refined_polygon_quads(poly,step,positions,seed_budget=seed_budget,audit=audit)


def _refined_polygon_quads(poly,h,positions,*,seed_budget=None,audit=None):
    """Bounded Delaunay refinement with explicit edge recovery and audit.

    All boundary vertices and beam endpoints are retained. The same QUAD
    quality/area/first-moment tests apply; no relaxed acceptance tolerance.
    """
    from scipy.spatial import Delaunay, QhullError
    from shapely.geometry import Point, Polygon
    from shapely.ops import unary_union
    from shapely import contains_xy
    from collections import Counter
    v=np.asarray(poly.exterior.coords[:-1],dtype=float)
    points=[];index={};boundary=[];building_quads=False
    def add(a):
        a=np.asarray(a,dtype=float);key=tuple(np.round(a,10))
        if key not in index:
            if seed_budget is not None and not building_quads and len(points)>=seed_budget:
                raise PolygonMeshResourceError('Refinamento poligonal: excedido limite de 2200 sementes no refinamento local.')
            index[key]=len(points);points.append(a)
        return index[key]
    ref=Point(0,0) if poly.covers(Point(0,0)) else poly.representative_point()
    center=add((ref.x,ref.y));joins={}
    for i,side,x,y in positions:
        if i<0:continue
        if not poly.buffer(1e-8).covers(Point(x,y)):
            raise NetworkError('Malha poligonal: extremo físico fora da área real.')
        joins[i,side]=add((x,y))
    anchors=points[:]
    for i,a in enumerate(v):
        b=v[(i+1)%len(v)];length=np.linalg.norm(b-a)
        n=max(1,ceil(length/h));ts={j/n for j in range(n)}
        for side,near in ((0,np.linalg.norm(a-v[i-1])),(1,np.linalg.norm(v[(i+2)%len(v)]-b))):
            d=min(h,near)
            while 1e-9<d<min(h,length/2):
                ts.add(d/length if not side else 1-d/length);d*=2
        # Preserve a true anchor lying on the boundary as a boundary vertex.
        on=[]
        for j,c in enumerate(anchors):
            t=float((c-a)@(b-a)/length**2)
            if 0<t<1 and np.linalg.norm(c-(a+t*(b-a)))<1e-9:on.append((t,j))
        items=[(t,add(a+t*(b-a))) for t in sorted(ts) if t==0 or all(abs(t-u)*length>1e-7 for u,_ in on)] + on
        boundary.extend(j for t,j in sorted(items))
    boundary=list(dict.fromkeys(boundary))
    xmin,ymin,xmax,ymax=poly.bounds
    for x in np.arange(xmin+h/2,xmax,h):
        for y in np.arange(ymin+h/2,ymax,h):
            p=Point(x,y)
            if poly.contains(p) and poly.boundary.distance(p)>.25*h and all(hypot(x-a,y-b)>.25*h for a,b in anchors):add((x,y))
    for iteration in range(80):
        if len(points)>2200:break
        pts=np.asarray(points)
        try:simp=Delaunay(pts).simplices
        except QhullError:break
        edges={tuple(sorted(e)) for face in simp for e in zip(face,np.roll(face,-1))}
        segs=np.asarray(list(zip(boundary,boundary[1:]+boundary[:1])))
        A=pts[segs[:,0]];B=pts[segs[:,1]];mid=(A+B)/2;rad=np.linalg.norm(A-B,axis=1)/2
        split={i for i,(a,b) in enumerate(segs) if tuple(sorted((a,b))) not in edges}
        tr=pts[simp];cent=tr.mean(axis=1);inside=contains_xy(poly,cent[:,0],cent[:,1]);inter=simp[inside];tr=tr[inside]
        if not len(tr):break
        u=np.roll(tr,-1,axis=1)-tr;lens=np.linalg.norm(u,axis=2)
        double_area=np.abs(u[:,0,0]*u[:,1,1]-u[:,0,1]*u[:,1,0])
        sinmin=double_area/np.maximum(np.max(lens*np.roll(lens,-1,axis=1),axis=1),1e-30)
        bad=np.flatnonzero((sinmin<.30)&(double_area>1e-11));added=[]
        for k in sorted(bad,key=lambda j:sinmin[j]):
            a,b,c=tr[k];ab=b-a;ac=c-a
            try:cc=a+np.linalg.solve(2*np.array([ab,ac]),np.array([ab@ab,ac@ac]))
            except np.linalg.LinAlgError:continue
            ds=np.linalg.norm(mid-cc,axis=1);enc=np.flatnonzero(ds<rad*(1-1e-10))
            if len(enc):split.update(int(t) for t in enc);continue
            if not poly.contains(Point(cc)):
                split.add(int(np.argmin(ds/np.maximum(rad,1e-30))));continue
            if np.min(np.linalg.norm(pts-cc,axis=1))<1e-7:continue
            if any(np.linalg.norm(t-cc)<.3*np.min(lens[k]) for t in added):continue
            added.append(cc)
        if not split and not len(bad):
            # Exact coverage, topological closure, positive Jacobians and first
            # moments. Keep only the interior triangles, not the convex hull.
            seed_count=len(points);triangles=[];faces=[];weights={};building_quads=True
            try:
                for ids in inter:
                    ids=list(map(int,ids));a,b,c=[points[i] for i in ids]
                    signed=np.linalg.det(np.column_stack((b-a,c-a)))
                    if abs(signed)<1e-12:continue
                    if signed<0:ids[1],ids[2]=ids[2],ids[1]
                    triangle=Polygon([points[i] for i in ids])
                    if triangle.difference(poly).area>1e-9:continue
                    triangles.append(triangle)
                    mids=[add((points[ids[j]]+points[ids[(j+1)%3]])/2) for j in range(3)]
                    g=add(np.mean([points[i] for i in ids],axis=0))
                    for j in range(3):
                        q=(ids[j],mids[j],g,mids[(j-1)%3]);wa=tributaries([points[t] for t in q]);faces.append(q)
                        for k,w in zip(q,wa):weights[k]=weights.get(k,0.)+float(w)
                tol=max(1e-8,poly.area*1e-8)
                if not triangles or poly.symmetric_difference(unary_union(triangles)).area>tol:break
                if abs(sum(weights.values())-poly.area)>tol:break
                if any(k not in weights for k in (center,*joins.values())):break
                if any(abs(sum(points[k][i]*w for k,w in weights.items())-poly.area*c)>max(1e-7,poly.area*1e-8) for i,c in enumerate((poly.centroid.x,poly.centroid.y))):break
                edges=Counter(tuple(sorted((a,b))) for q in faces for a,b in zip(q,q[1:]+q[:1]))
                if any(n>2 for n in edges.values()):break
                if any(poly.boundary.distance(Point(*((points[a]+points[b])/2)))>1e-7 for (a,b),n in edges.items() if n==1):break
                if audit is not None:audit.update(generator='Delaunay — refinamento local',accepted_seed_m=h,seed_scale=1.,triangulation_seeds=seed_count,elements=len(faces))
                return [tuple(map(float,p)) for p in points],faces,weights,center,joins
            except NetworkError:break
        before=len(points)
        if split:
            boundary=[i for k,a in enumerate(boundary) for i in ([a,add(mid[k])] if k in split and rad[k]>1e-6 else [a])]
        else:
            for cc in added:add(cc)
        if len(points)==before:break
    raise PolygonMeshQualityError('Malha poligonal: refinamento local não conseguiu conservar o perímetro, área e qualidade dos elementos. Nenhuma aproximação foi aceite.')
