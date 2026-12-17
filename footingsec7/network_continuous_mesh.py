"""Experimental conforming concrete union with separate soil domains."""
from collections import Counter, defaultdict
import hashlib
from math import ceil, isfinite
import numpy as np
from .foundation_network import NetworkError, _validate
from .network_adaptive_mesh import tributaries
from .network_interfaces import boundary
from .network_concrete_weight import plan_weight


def physical_domains(pads, beams):
    from shapely.geometry import Polygon, box
    from shapely.affinity import affine_transform
    from shapely.ops import unary_union
    _validate(pads,beams,[],grid=8)
    rows, audit = plan_weight(pads, beams)
    props={(p.h,p.Ecm_MPa,p.nu,p.gamma_kN_m3) for p in (*pads,*beams)}
    if len(props)!=1 or not all(isfinite(x) for x in next(iter(props))) or pads[0].Ecm_MPa<=0 or not 0<=pads[0].nu<.5:
        raise NetworkError('Rede contínua: propriedades homogéneas, espessura e cota comuns necessárias.')
    plates=[Polygon(boundary(p)) for p in pads]
    strips=[]
    lookup={p.name:i for i,p in enumerate(pads)}
    from shapely.geometry import Point
    for i,b in enumerate(beams):
        r=rows[i];dx,dy=r['direction'];L=r['length'];a=np.asarray(r['origin']);z=a+np.array([dx,dy])*L
        if not plates[lookup[b.start]].buffer(1e-8).covers(Point(a)) or not plates[lookup[b.end]].buffer(1e-8).covers(Point(z)):raise NetworkError('Rede contínua: extremo da viga fora da sapata associada.')
        strips.append(affine_transform(box(0,-b.b/2,L,b.b/2),[dx,-dy,dy,dx,*r['origin']]))
    concrete=unary_union([*plates,*strips]);soil=unary_union(plates)
    if concrete.geom_type!='Polygon' or not concrete.is_valid:raise NetworkError('Rede contínua: domínio desconexo ou inválido.')
    if abs(concrete.area*pads[0].h-audit['union_volume_m3'])>1e-7:raise NetworkError('Rede contínua: volume de referência incompatível.')
    return concrete,plates,soil,audit


def continuous_mesh(pads,beams,step,*,max_nodes=8000,embedded_contact=False,section_lines=()):
    """Delaunay with explicit segment recovery, including holes and interior
    soil boundaries; reject incomplete coverage and low quality."""
    from scipy.spatial import Delaunay, QhullError
    from shapely.geometry import Point, Polygon, LineString
    from shapely.ops import unary_union
    from shapely import contains_xy
    from shapely.strtree import STRtree
    if isinstance(step,bool) or not isinstance(step,(int,float)) or not isfinite(step) or step<=0 or type(max_nodes) is not int or not 100<=max_nodes<=24000:raise NetworkError('Rede contínua: passo/limite de nós inválidos.')
    concrete,plates,soil,volume=physical_domains(pads,beams)
    xmin,ymin,xmax,ymax=concrete.bounds
    if ((xmax-xmin)/step+1)*((ymax-ymin)/step+1)>100000:raise NetworkError('Rede contínua: geração de sementes excede limite.')
    linework=concrete.boundary if embedded_contact else unary_union([concrete.boundary,*[p.boundary for p in plates]])
    if section_lines:
        if not embedded_contact or any(g.geom_type!='LineString' or g.is_empty or not g.is_valid or g.difference(concrete.buffer(1e-8)).length>1e-7 for g in section_lines):raise NetworkError('Rede T3: secções de malha inválidas.')
        # Insert terminal vertices into boundary before noding: avoid
        # zero-length slivers when a computed endpoint is 1e-15 m off it.
        from shapely.ops import snap
        from shapely.geometry import MultiPoint
        terminal_points=MultiPoint([q for line in section_lines for q in (line.coords[0],line.coords[-1])])
        linework=unary_union([snap(linework,terminal_points,1e-8),*section_lines])
    lines=list(linework.geoms) if hasattr(linework,'geoms') else [linework]
    points=[];index={};segments=set()
    def add(a):
        a=np.asarray(a,float);key=tuple(np.round(a,10))
        if key not in index:index[key]=len(points);points.append(a)
        return index[key]
    raw=[];near={}
    for line in lines:
        for a,b in zip(line.coords,list(line.coords)[1:]):
            i,j=add(a),add(b)
            if i==j:continue
            L=np.linalg.norm(points[j]-points[i]);raw.append((i,j,L))
            for k in (i,j):near[k]=min(near.get(k,L),L)
    for i,j,L in raw:
        a,b=points[i],points[j];n=max(1,ceil(L/step));ts={k/n for k in range(n+1)}
        for side,k in enumerate((i,j)):
            d=min(step,near[k])
            while 1e-9<d<min(step,L/2):
                ts.add(d/L if side==0 else 1-d/L);d*=2
        ids=[add(a+t*(b-a)) for t in sorted(ts)]
        segments.update(tuple(sorted((u,v))) for u,v in zip(ids,ids[1:]) if u!=v)
    for x in np.arange(xmin+step/2,xmax,step):
        for y in np.arange(ymin+step/2,ymax,step):
            p=Point(x,y)
            if concrete.contains(p) and linework.distance(p)>.25*step:add((x,y))
    tree=STRtree(plates)
    for iteration in range(100):
        if len(points)>max_nodes:raise NetworkError(f'Rede contínua: limite de sementes ({len(points)}>{max_nodes}).')
        pts=np.asarray(points)
        try:simp=Delaunay(pts).simplices
        except QhullError as exc:raise NetworkError('Rede contínua: triangulação impossível.') from exc
        edges={tuple(sorted(e)) for q in simp for e in zip(q,np.roll(q,-1))}
        segs=np.asarray(sorted(segments));A=pts[segs[:,0]];B=pts[segs[:,1]];mid=(A+B)/2;rad=np.linalg.norm(B-A,axis=1)/2
        split={i for i,e in enumerate(map(tuple,segs)) if e not in edges}
        tr=pts[simp];cent=tr.mean(axis=1);inside=contains_xy(concrete,cent[:,0],cent[:,1]);inter=simp[inside];tr=tr[inside]
        if not len(tr):raise NetworkError('Rede contínua: malha vazia.')
        u=np.roll(tr,-1,axis=1)-tr;lens=np.linalg.norm(u,axis=2);double_area=np.abs(u[:,0,0]*u[:,1,1]-u[:,0,1]*u[:,1,0]);sinmin=double_area/np.maximum(np.max(lens*np.roll(lens,-1,axis=1),axis=1),1e-30)
        bad=np.flatnonzero((sinmin<.30)&(double_area>1e-11));added=[]
        if not split and not len(bad):break
        for k in sorted(bad,key=lambda j:sinmin[j]):
            a,b,c=tr[k];ab=b-a;ac=c-a
            try:cc=a+np.linalg.solve(2*np.array([ab,ac]),np.array([ab@ab,ac@ac]))
            except np.linalg.LinAlgError:continue
            ds=np.linalg.norm(mid-cc,axis=1);enc=np.flatnonzero(ds<rad*(1-1e-10))
            if len(enc):split.update(int(t) for t in enc);continue
            if not concrete.contains(Point(cc)):
                split.add(int(np.argmin(ds/np.maximum(rad,1e-30))));continue
            if np.min(np.linalg.norm(pts-cc,axis=1))<1e-7:continue
            if any(np.linalg.norm(t-cc)<.3*np.min(lens[k]) for t in added):continue
            added.append(cc)
        old=len(points)
        for k in split:
            i,j=map(int,segs[k]);m=add(mid[k])
            if m in (i,j):raise NetworkError('Rede contínua: fronteiras demasiado próximas para recuperação.')
            segments.remove((i,j));segments.update((tuple(sorted((i,m))),tuple(sorted((m,j)))))
        for cc in added:add(cc)
        if len(points)==old:raise NetworkError('Rede contínua: refinamento sem progresso; geometria/qualidade não demonstrada.')
    else:raise NetworkError('Rede contínua: limite de iterações de refinamento.')
    if embedded_contact:
        result=_triangle_contact_mesh(points,inter,concrete,plates,soil,volume,pads,max_nodes)
        if section_lines:
            xy=result['xy'];edges={tuple(sorted((a,b))) for q in result['faces'] for a,b in zip(q,q[1:]+q[:1])}
            edge_lines=[LineString(xy[list(e)]) for e in sorted(edges)];edge_tree=STRtree(edge_lines)
            for line in section_lines:
                hit=[edge_lines[i] for i in edge_tree.query(line.buffer(1e-8),predicate='intersects') if edge_lines[i].difference(line.buffer(1e-8)).length<=1e-8]
                if not hit or line.difference(unary_union(hit).buffer(1e-8)).length>1e-7:raise NetworkError('Rede T3: secção conforme não recuperada.')
            result['audit']['conforming_sections']=len(section_lines)
        return result
    quads=[];owners=[];weights=defaultdict(float);by_pad=[defaultdict(float) for p in pads];free=defaultdict(float);triangles=[]
    for ids0 in inter:
        ids=list(map(int,ids0));a,b,c=[points[i] for i in ids];signed=np.linalg.det(np.column_stack((b-a,c-a)))
        if abs(signed)<1e-11:raise NetworkError('Rede contínua: triângulo degenerado.')
        if signed<0:ids[1],ids[2]=ids[2],ids[1]
        t=Polygon([points[i] for i in ids]);matches=tree.query(t.representative_point(),predicate='within');owner=int(matches[0]) if len(matches)==1 else -1
        if len(matches)>1:raise NetworkError('Rede contínua: sobreposição de áreas de solo.')
        if (owner>=0 and t.difference(plates[owner]).area>1e-9) or (owner<0 and t.intersection(soil).area>1e-9):raise NetworkError('Rede contínua: elemento atravessa fronteira de apoio.')
        triangles.append(t)
        mids=[add((points[ids[i]]+points[ids[(i+1)%3]])/2) for i in range(3)];g=add(np.mean([points[i] for i in ids],axis=0))
        for i in range(3):
            q=(ids[i],mids[i],g,mids[(i-1)%3]);w=tributaries([points[k] for k in q]);quads.append(q);owners.append(owner)
            target=by_pad[owner] if owner>=0 else free
            for k,v in zip(q,w):weights[k]+=float(v);target[k]+=float(v)
        if len(weights)>max_nodes:raise NetworkError(f'Rede contínua: limite de {max_nodes} nós excedido.')
    merged=unary_union(triangles);tol=max(1e-7,1e-8*concrete.area)
    if merged.symmetric_difference(concrete).area>tol or abs(sum(t.area for t in triangles)-merged.area)>tol:raise NetworkError('Rede contínua: cobertura/sobreposição inválida.')
    used=sorted(weights);remap={k:i for i,k in enumerate(used)};xy=np.asarray([points[k] for k in used]);faces=[tuple(remap[k] for k in q) for q in quads]
    def dense(w):return {remap[k]:v for k,v in w.items()}
    by_pad=[dense(w) for w in by_pad];free=dense(free);weights=dense(weights)
    def check(w,poly):
        area=sum(w.values());fm=sum((xy[k]*v for k,v in w.items()),np.zeros(2))
        if abs(area-poly.area)>tol or np.max(abs(fm-poly.area*np.asarray(poly.centroid.coords[0])))>max(1e-6,tol):raise NetworkError('Rede contínua: área/primeiros momentos incompatíveis.')
    check(weights,concrete)
    for w,p in zip(by_pad,plates):check(w,p)
    if free:check(free,concrete.difference(soil))
    edges=Counter(tuple(sorted((a,b))) for q in faces for a,b in zip(q,q[1:]+q[:1]));bd=[e for e,n in edges.items() if n==1]
    bd_buffer=concrete.boundary.buffer(1e-8)
    if any(n not in (1,2) for n in edges.values()) or any(LineString(xy[list(e)]).difference(bd_buffer).length>1e-7 for e in bd):raise NetworkError('Rede contínua: malha não conforme.')
    lengths=np.array([np.linalg.norm(xy[a]-xy[b]) for a,b in edges]);audit=dict(nodes=len(xy),elements=len(faces),holes=len(concrete.interiors),area_m2=concrete.area,soil_area_m2=soil.area,unsupported_area_m2=concrete.area-soil.area,min_edge_m=float(lengths.min()),max_edge_m=float(lengths.max()),coverage_error_m2=merged.symmetric_difference(concrete).area,mesh_sha256=hashlib.sha256(xy.tobytes()+np.asarray(faces,np.int64).tobytes()).hexdigest(),geometry_sha256=hashlib.sha256(concrete.wkb+soil.wkb).hexdigest(),per_pad={p.name:dict(area_m2=sum(w.values()),elements=owners.count(i)) for i,(p,w) in enumerate(zip(pads,by_pad))},volume=volume,design_eligible=False)
    return dict(xy=xy,faces=faces,owners=owners,weights=weights,pad_weights=by_pad,free_weights=free,audit=audit)


def _triangle_contact_mesh(points,inter,concrete,plates,soil,volume,pads,max_nodes):
    """Independent physical quadrature over clipped triangles; no spring
    outside the soil polygon. T3 translational interpolation, exact degree 2
    quadrature on each clipped polygon via triangulation."""
    from shapely.geometry import Polygon, Point, LineString
    from shapely.ops import unary_union
    from shapely.strtree import STRtree
    try:
        from shapely import constrained_delaunay_triangles
    except ImportError as exc:
        raise NetworkError("Rede T3 experimental: requer Shapely >= 2.1 e GEOS >= 3.10.") from exc
    used=sorted(set(map(int,inter.ravel())));remap={k:i for i,k in enumerate(used)};xy=np.asarray([points[k] for k in used]);faces=[];cells=[];weights=np.zeros(len(xy));by_pad=np.zeros((len(pads),len(xy)));contact=[];tree=STRtree(plates)
    if len(xy)>max_nodes:raise NetworkError('Rede T3: limite de nós estruturais.')
    for i,ids0 in enumerate(inter):
        ids=[remap[int(v)] for v in ids0];a,b,c=xy[ids];det=np.linalg.det(np.column_stack((b-a,c-a)))
        if abs(det)<1e-10:raise NetworkError('Rede T3: triângulo degenerado.')
        if det<0:ids[1],ids[2]=ids[2],ids[1];det=-det
        a,b,c=xy[ids];cell=Polygon([a,b,c]);cells.append(cell);faces.append(tuple(ids));weights[ids]+=cell.area/3
        inv=np.linalg.inv(np.column_stack((b-a,c-a)))
        for k in tree.query(cell,predicate='intersects'):
            clip=cell.intersection(plates[k]);area=clip.area
            if area<=1e-12:continue
            # Triangulate only actual positive-area intersection. 3-point rule
            # is exact for affine and quadratic shape functions on each piece.
            ts=[clip] if clip.geom_type=='Polygon' and len(clip.exterior.coords)==4 and not clip.interiors else list(constrained_delaunay_triangles(clip).geoms)
            if abs(sum(t.area for t in ts)-area)>1e-9:raise NetworkError('Rede T3: área de quadratura perdida.')
            for t in ts:
                if t.area<=1e-12:continue
                v=np.asarray(t.exterior.coords[:-1]);
                if len(v)!=3:raise NetworkError('Rede T3: quadratura não triangular.')
                for j in range(3):
                    q=(v.sum(axis=0)+3*v[j])/6;w=t.area/3;uv=inv@(q-a);N=np.r_[1-uv.sum(),uv]
                    if min(N)<-1e-8 or not plates[k].buffer(1e-9).covers(Point(q)):raise NetworkError('Rede T3: ponto de contacto fora do domínio.')
                    by_pad[k,ids]+=w*N;contact.append((int(k),i,q.tolist(),float(w),N.tolist()))
    merged=unary_union(cells);tol=max(1e-7,1e-8*concrete.area)
    if merged.symmetric_difference(concrete).area>tol or abs(sum(c.area for c in cells)-merged.area)>tol:raise NetworkError('Rede T3: cobertura/sobreposição inválida.')
    def check(w,poly):
        if abs(w.sum()-poly.area)>tol or np.max(abs(w@xy-poly.area*np.asarray(poly.centroid.coords[0])))>max(1e-6,tol):raise NetworkError('Rede T3: área/primeiros momentos incompatíveis.')
    check(weights,concrete)
    for w,p in zip(by_pad,plates):check(w,p)
    free=weights-by_pad.sum(axis=0)
    if free.min()<-1e-9:raise NetworkError('Rede T3: peso livre negativo.')
    if concrete.area-soil.area>tol:check(free,concrete.difference(soil))
    edges=Counter(tuple(sorted((a,b))) for q in faces for a,b in zip(q,q[1:]+q[:1]));bd=[e for e,n in edges.items() if n==1];buffer=concrete.boundary.buffer(1e-8)
    if any(n not in (1,2) for n in edges.values()) or any(LineString(xy[list(e)]).difference(buffer).length>1e-7 for e in bd):raise NetworkError('Rede T3: malha não conforme.')
    lengths=np.array([np.linalg.norm(xy[a]-xy[b]) for a,b in edges]);audit=dict(nodes=len(xy),elements=len(faces),contact_points=len(contact),holes=len(concrete.interiors),area_m2=concrete.area,soil_area_m2=soil.area,unsupported_area_m2=concrete.area-soil.area,min_edge_m=float(lengths.min()),max_edge_m=float(lengths.max()),coverage_error_m2=merged.symmetric_difference(concrete).area,mesh_sha256=hashlib.sha256(xy.tobytes()+np.asarray(faces,np.int64).tobytes()+np.asarray(by_pad).tobytes()).hexdigest(),geometry_sha256=hashlib.sha256(concrete.wkb+soil.wkb).hexdigest(),per_pad={p.name:dict(area_m2=float(w.sum()),contact_triangles=len({c[1] for c in contact if c[0]==i})) for i,(p,w) in enumerate(zip(pads,by_pad))},volume=volume,design_eligible=False)
    if len(contact)>40000:raise NetworkError('Rede T3: limite experimental de pontos de contacto.')
    return dict(xy=xy,faces=faces,weights=weights,pad_weights=by_pad,free_weights=free,contact=contact,cells=cells,plates=plates,audit=audit)
