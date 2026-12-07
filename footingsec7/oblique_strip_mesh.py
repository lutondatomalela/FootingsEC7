"""Bounded experimental PSLG recovery for oblique physical strip boundaries.

No coordinate snapping or weakening of existing Q4 Jacobian checks. Missing
segments are bisected; acceptance requires exact coverage, edge recovery,
positive tributaries and preserved physical anchors. Failed plans remain visible.
"""
from collections import Counter
from math import ceil, isfinite, asin, degrees
import numpy as np
from scipy.spatial import Delaunay, QhullError
from shapely.geometry import Polygon, Point, LineString, MultiPoint, box
from shapely.ops import unary_union, snap
from shapely.errors import GEOSException
from .network_adaptive_mesh import tributaries
from .foundation_network import NetworkError
from .network_footprint import footprint_vertices

EPS=1e-8
MIN_TRIANGLE_SIN=.29
MIN_TRIANGLE_ANGLE_DEG=degrees(asin(MIN_TRIANGLE_SIN))

def crossing_conflict(a, b):
    """Detect acute interior intersections of straight constraints.

    Collinear overlaps and T junctions are not rejected solely by this
    test. An acute crossing cannot meet the existing triangle-angle
    requirement at the fixed intersection; subdivision does not remove it.
    Return exact segment angle and location for the audit.
    """
    for la in _lines(a):
        for lb in _lines(b):
            if not la.intersects(lb):continue
            for x,y in zip(la.coords,list(la.coords)[1:]):
                va=np.asarray(y)-x;na=np.linalg.norm(va)
                if na<=EPS:continue
                sa=LineString([x,y])
                for z,w in zip(lb.coords,list(lb.coords)[1:]):
                    vb=np.asarray(w)-z;nb=np.linalg.norm(vb)
                    if nb<=EPS:continue
                    sb=LineString([z,w]);inter=sa.intersection(sb)
                    if inter.geom_type!='Point' or inter.is_empty:continue
                    sin_angle=abs(float(va[0]*vb[1]-va[1]*vb[0]))/(na*nb)
                    # No claim for collinear contacts, nor a numerical
                    # endpoint touching an unrelated segment.
                    if not EPS<sin_angle<MIN_TRIANGLE_SIN-EPS:continue
                    if min(inter.distance(Point(v)) for v in (x,y,z,w))<=EPS:continue
                    return dict(angle_deg=degrees(asin(min(1.,sin_angle))),
                        intersection_local_m=[float(inter.x),float(inter.y)],
                        min_triangle_angle_deg=MIN_TRIANGLE_ANGLE_DEG)
    return None

def _lines(g):
    if g.geom_type=='LineString':yield g
    elif hasattr(g,'geoms'):
        for p in g.geoms:yield from _lines(p)


def constrained_quads(base, boundaries, anchors, h, *, max_points=1200, trace_points=(), refinement_zones=()):
    if not base.is_valid or base.geom_type!='Polygon' or base.interiors or base.area<=EPS or not isfinite(h) or h<=0:raise NetworkError('PSLG: base ou passo inválido.')
    points=[];index={}
    def add(a):
        a=np.asarray(a,dtype=float);k=tuple(np.round(a,10))
        if k not in index:index[k]=len(points);points.append(a)
        elif np.linalg.norm(points[index[k]]-a)>EPS:raise NetworkError('PSLG: colisão de pontos.')
        return index[k]
    anchor_ids=[add(a) for a in anchors]
    trace_ids=[add(a) for a in trace_points]
    if any(not base.buffer(EPS).covers(Point(a)) for a in anchors):raise NetworkError('PSLG: âncora fora da base.')
    # Node all intersections, then insert physical anchors lying on segments.
    # GEOS clipped endpoints can be a few ulps from a parent edge.
    # Insert vertices at numerical tolerance only, then node all intersections.
    # Final coverage, first moments and edge recovery are checked against the
    # original geometry; this is not physical coordinate simplification.
    original=[base.boundary,*boundaries]
    vertices=MultiPoint([v for g in original for line in _lines(g) for v in line.coords])
    noded=unary_union([snap(g,vertices,1e-10) for g in original])
    edges=set()
    for line in _lines(noded):
        for a,b in zip(line.coords,list(line.coords)[1:]):
            a,b=np.asarray(a),np.asarray(b);v=b-a;L=np.linalg.norm(v)
            if L<EPS:continue
            cuts=[(0.,add(a)),(1.,add(b))]
            for i in (*anchor_ids,*trace_ids):
                t=float((points[i]-a)@v/L**2)
                if EPS<t<1-EPS and np.linalg.norm(points[i]-a-t*v)<EPS:cuts.append((t,i))
            cuts=sorted(set(cuts));
            for (ta,ia),(tb,ib) in zip(cuts,cuts[1:]):
                n=max(1,ceil((tb-ta)*L/h));ids=[ia]+[add(a+(ta+(tb-ta)*j/n)*v) for j in range(1,n)]+[ib]
                edges.update(tuple(sorted(e)) for e in zip(ids,ids[1:]) if e[0]!=e[1])
    linework=noded
    # Refine the two-dimensional stress-transfer neighbourhood, not just
    # the trace. All coordinates remain in the physical local plate frame.
    # Use a fixed, declared physical patch, independent of global h.
    zones=[]
    for zone in refinement_zones:
        o,n,width,depth,divisions=zone
        o=np.asarray(o,float);n=np.asarray(n,float)
        if (o.shape!=(2,) or n.shape!=(2,) or not np.isfinite(np.r_[o,n,width,depth]).all()
            or abs(np.linalg.norm(n)-1)>1e-8 or min(width,depth)<=EPS
            or type(divisions) is not int or not 2<=divisions<=16):
            raise NetworkError('PSLG: zona de refinamento inválida.')
        t=np.array([-n[1],n[0]]);step=width/divisions
        # Keep a finite transition zone and avoid crowding exact constraints.
        for k in range(1,ceil(depth/step)+1):
            dist=(k-.5)*step
            if dist>depth:break
            for sign in (-1,1):
                for j in range(divisions+1):
                    q=o+(-width/2+j*step)*t+sign*dist*n
                    pt=Point(q)
                    if (base.contains(pt) and linework.distance(pt)>.30*step
                        and min(np.linalg.norm(np.asarray(x)-q) for x in points)>.30*step):
                        add(q)
                        if len(points)>max_points:raise NetworkError('PSLG: zona local excede orçamento de pontos.')
        zones.append((o,n,t,width,depth,step))
    fixed=np.asarray(points)
    xmin,ymin,xmax,ymax=base.bounds
    for x in np.arange(xmin+h/2,xmax,h):
        for y in np.arange(ymin+h/2,ymax,h):
            p=Point(x,y)
            if base.contains(p) and linework.distance(p)>.35*h and np.min(np.linalg.norm(fixed-[x,y],axis=1))>.35*h:add((x,y))
    # Recover missing edges and refine poor triangles; encroached constraints
    # are bisected before accepting any new interior circumcentre. Bounded work.
    from shapely import contains_xy
    for iteration in range(40):
        if len(points)>max_points:raise NetworkError('PSLG: orçamento de pontos excedido.')
        pts=np.asarray(points)
        try:simp=Delaunay(pts).simplices
        except QhullError as exc:raise NetworkError('PSLG: triangulação degenerada.') from exc
        actual={tuple(sorted((int(a),int(b)))) for f in simp for a,b in zip(f,np.roll(f,-1))}
        missing=edges-actual
        tr=pts[simp];cent=tr.mean(axis=1);tr=tr[contains_xy(base,cent[:,0],cent[:,1])]
        v=np.roll(tr,-1,axis=1)-tr;lens=np.linalg.norm(v,axis=2)
        area2=np.abs(v[:,0,0]*v[:,1,1]-v[:,0,1]*v[:,1,0])
        sinmin=area2/np.maximum(np.max(lens*np.roll(lens,-1,axis=1),axis=1),1e-30)
        bad=np.flatnonzero((sinmin<MIN_TRIANGLE_SIN)&(area2>1e-14))
        if not missing and not len(bad):break
        segs=sorted(edges);end=np.array(segs,dtype=int);A=pts[end[:,0]];B=pts[end[:,1]];mid=(A+B)/2;rad=np.linalg.norm(A-B,axis=1)/2
        additions=[]
        insertion_radii=[]
        split=set(missing)
        if not missing:
            for k in sorted(bad,key=lambda j:sinmin[j]):
                a,b,c=tr[k];ab=b-a;ac=c-a
                try:cc=a+np.linalg.solve(2*np.array([ab,ac]),np.array([ab@ab,ac@ac]))
                except np.linalg.LinAlgError:continue
                ds=np.linalg.norm(mid-cc,axis=1);enc=np.flatnonzero(ds<rad*(1-1e-10))
                if len(enc):split.update(segs[i] for i in enc);continue
                if not base.contains(Point(cc)):split.add(segs[int(np.argmin(ds/np.maximum(rad,1e-30)))]);continue
                if np.min(np.linalg.norm(pts-cc,axis=1))<EPS:continue
                radius=float(np.linalg.norm(cc-a))
                # Insert only mutually separated circumcentres in this batch.
                # A neighbouring centre can become obsolete after retriangulation.
                if any(np.linalg.norm(previous-cc) < max(radius, previous_radius)
                       for previous, previous_radius in zip(additions, insertion_radii)):
                    continue
                insertion_radii.append(radius)
                additions.append(cc)
        if not split and not additions:raise NetworkError('PSLG: refinamento sem progresso.')
        for a,b in sorted(split):
            if np.linalg.norm(pts[a]-pts[b])<.002:raise NetworkError('PSLG: restrições demasiado próximas para refinar com qualidade.')
            k=add((pts[a]+pts[b])/2)
            if k in (a,b):raise NetworkError('PSLG: segmento não recuperável.')
            edges.remove((a,b));edges.update([tuple(sorted((a,k))),tuple(sorted((k,b)))])
        # Splitting a constraint invalidates circumcircles from this triangulation.
        if not split:
            for cc in additions:add(cc)
    else:raise NetworkError('PSLG: recuperação de segmentos não convergiu.')
    faces=[];weights={};triangles=[]
    for ids in simp:
        ids=list(map(int,ids));a,b,c=[pts[i] for i in ids]
        if np.linalg.det(np.column_stack((b-a,c-a)))<0:ids[1],ids[2]=ids[2],ids[1]
        tr=Polygon([pts[i] for i in ids])
        if tr.area<EPS**2 or not base.covers(tr.representative_point()):continue
        if tr.difference(base).area>1e-9:raise NetworkError('PSLG: triângulo cruza contorno físico.')
        triangles.append(tr);mids=[add((pts[ids[i]]+pts[ids[(i+1)%3]])/2) for i in range(3)];g=add(np.mean(pts[ids],axis=0))
        for i in range(3):
            q=(ids[i],mids[i],g,mids[(i-1)%3]);wa=tributaries([points[t] for t in q]);faces.append(q)
            for k,w in zip(q,wa):weights[k]=weights.get(k,0.)+float(w)
    tol=max(1e-8,base.area*1e-8)
    if not triangles or base.symmetric_difference(unary_union(triangles)).area>tol or abs(sum(weights.values())-base.area)>tol:raise NetworkError('PSLG: área não conservada.')
    for i,c in enumerate((base.centroid.x,base.centroid.y)):
        if abs(sum(points[k][i]*w for k,w in weights.items())-base.area*c)>max(1e-7,tol):raise NetworkError('PSLG: primeiro momento não conservado.')
    if any(k not in weights for k in (*anchor_ids,*trace_ids)):raise NetworkError('PSLG: âncora ou ponto de traço sem elemento.')
    counts=Counter(tuple(sorted((a,b))) for q in faces for a,b in zip(q,q[1:]+q[:1]))
    if any(n>2 for n in counts.values()) or any(base.boundary.distance(Point((points[a]+points[b])/2))>EPS for (a,b),n in counts.items() if n==1):raise NetworkError('PSLG: topologia de fronteira inválida.')
    # Every constrained triangle edge must survive as two Q4 edges.
    for a,b in edges:
        k=index[tuple(np.round((points[a]+points[b])/2,10))]
        if any(tuple(sorted(e)) not in counts for e in [(a,k),(k,b)]):raise NetworkError('PSLG: restrição perdida na conversão Q4.')
    return points,faces,weights,anchor_ids


def plan_oblique(p,nx,ny,positions,specs):
    """Try a bounded, deterministic subset. Never label untested strips conformed."""
    poly=footprint_vertices(p.footprint_local,p.B,p.L);base=Polygon(poly) if poly else box(-p.B/2,-p.L/2,p.B/2,p.L/2)
    ref=Point(0,0) if base.covers(Point(0,0)) else base.representative_point()
    anchors=[(ref.x,ref.y)]+[(x,y) for i,side,x,y in positions if i>=0]
    joins=[(i,side) for i,side,x,y in positions if i>=0]
    a=np.deg2rad(p.angle_deg);rot=np.array([[np.cos(a),np.sin(a)],[-np.sin(a),np.cos(a)]]);center=np.array([p.x,p.y])
    overrides={tuple(s['trace_base_mesh']) for s in specs if s.get('full_partition') and 'trace_base_mesh' in s}
    if len(overrides)>1:raise NetworkError('Malhas base locais incompatíveis na mesma placa.')
    if overrides:
        nx,ny=next(iter(overrides))
        if any(type(v) is not int or v<4 or v>24 or v%2 for v in (nx,ny)):raise NetworkError('Malha base local inválida.')
    h=max(min(p.B/nx,p.L/ny),max(p.B,p.L)/32)
    integral=[];local=[];rows=[];trace_by_row={};zones_by_row={}
    for s in sorted(specs,key=lambda s:(s.get('location')!='face',s['member'],s['id'])):
        row=dict(member=s['member'],id=s['id'],physical_element=p.name,status='NÃO CONFORMADA',reason='Orçamento experimental de segmentos internos; não avaliada.')
        if overrides:row['trace_base_mesh']=[nx,ny]
        rows.append(row)
        try:
            o=rot@(np.asarray(s['origin_global'])-center);n=rot@np.asarray(s['normal_global'])*float(s['side']);mag=np.linalg.norm(n);w,l=float(s['strip_width_m']),float(s['strip_length_m'])
            if not np.isfinite(np.r_[o,n,w,l]).all() or min(mag,w,l)<=EPS or abs(abs(float(s['side']))-1)>EPS:raise ValueError('Faixa inválida.')
            n/=mag;t=np.array([-n[1],n[0]])
            target=Polygon([o-w/2*t,o+w/2*t,o+l*n+w/2*t,o+l*n-w/2*t]).intersection(base)
            if target.area<=EPS:raise ValueError('Faixa sem área física.')
            if s.get('full_partition'):
                extent=4*(np.linalg.norm(o)+p.B+p.L+1.)
                half=Polygon([o-extent*t,o+extent*t,o+extent*t+extent*n,o-extent*t+extent*n]).intersection(base)
                if target.symmetric_difference(half).area>EPS or base.area-half.area<=EPS:raise ValueError('Corte integral sem duas partições completas.')
                line=LineString([o-extent*t,o+extent*t]).intersection(base)
                constraint=unary_union([v for v in _lines(line) if v.length>EPS])
                if constraint.difference(base.boundary.buffer(EPS)).length<=EPS:raise ValueError('Corte integral sem aresta interior.')
                pool=integral
                divisions=s.get('trace_refinement_divisions',0)
                if type(divisions) is not int or not 0<=divisions<=16:raise ValueError('Refinamento dirigido: divisões inteiras entre 0 e 16.')
                if divisions:
                    width=float(s['original_strip_width_m'])
                    if not isfinite(width) or width<=0:raise ValueError('Largura física inválida.')
                    # Physical sampling stations on the existing integral cut,
                    # not a new intersecting constraint. Include both ends.
                    trace_by_row[id(row)]=[tuple(o+u*t) for u in np.linspace(-width/2,width/2,divisions+1) if constraint.distance(Point(o+u*t))<=1e-9]
                    row['trace_refinement_divisions']=divisions
                    depth=s.get('trace_refinement_depth_m',0.)
                    if not isfinite(float(depth)) or float(depth)<0:raise ValueError('Profundidade de refinamento inválida.')
                    if depth:
                        if divisions<2:raise ValueError('Zona local exige pelo menos duas divisões.')
                        # Canonical unoriented normal prevents duplicate patches.
                        nn=n if (n[0]>EPS or abs(n[0])<=EPS and n[1]>0) else -n
                        zones_by_row[id(row)]=(tuple(o),tuple(nn),width,float(depth),divisions)
                        row['trace_refinement_depth_m']=float(depth)
            else:
                if target.geom_type!='Polygon' or target.interiors:raise ValueError('Faixa sem área física conexa.')
                constraint=target.boundary;pool=local
            row.update(target_area_m2=target.area,constraint_kind='corte integral' if s.get('full_partition') else 'faixa local')
            # Both complementary sides and repeated wall stations share one
            # geometric constraint, without changing their physical coordinates.
            match=next((v for v in pool if abs(v[0].length-constraint.length)<=EPS and v[0].hausdorff_distance(constraint)<=EPS),None)
            if match is None:pool.append((constraint,[row]))
            else:match[1].append(row)
        except (ValueError,TypeError,KeyError,ArithmeticError,GEOSException) as exc:row['reason']=str(exc)
    accepted=[];accepted_groups=[];best=None;accepted_trace=[];accepted_zones=[]
    # Limited sequential additions to avoid unbounded work on hundreds of cuts.
    for constraint,group in sorted(integral,key=lambda v:v[0].length)[:12]+sorted(local,key=lambda v:-v[0].length)[:(6 if integral else 12)]:
        conflict=None
        for previous,previous_group in zip(accepted,accepted_groups):
            detail=crossing_conflict(previous,constraint)
            if detail is not None:
                conflict={**detail,'other_stations':[dict(member=r['member'],id=r['id']) for r in previous_group]}
                break
        if conflict is not None:
            for row in group:
                row.update(reason=f"PSLG: interseção aguda {conflict['angle_deg']:.4f}°; incompatível com o critério triangular de {MIN_TRIANGLE_ANGLE_DEG:.4f}°. Usar modelos dirigidos separados.",constraint_conflict=conflict)
            continue
        try:
            points=[pt for r in group for pt in trace_by_row.get(id(r),[])]
            trace=list(dict.fromkeys([*accepted_trace,*points]))
            zones=list(dict.fromkeys([*accepted_zones,*[zones_by_row[id(r)] for r in group if id(r) in zones_by_row]]))
            # Keep the historical call unchanged for default settings.
            options={}
            if trace:options['trace_points']=trace
            if zones:options['refinement_zones']=zones
            mesh=constrained_quads(base,[*accepted,constraint],anchors,h,**options)
        except (NetworkError,ValueError,KeyError,ArithmeticError,GEOSException) as exc:
            for row in group:row['reason']=str(exc)
            continue
        accepted.append(constraint);accepted_groups.append(group);best=mesh;accepted_trace=trace;accepted_zones=zones
    if best is None:return None,rows
    points,faces,weights,ids=best
    edges=unary_union([LineString([points[i],points[j]]) for q in faces for i,j in zip(q,q[1:]+q[:1])])
    edge_band=edges.buffer(EPS)
    accepted_rows={id(row) for group in accepted_groups for row in group}
    for constraint,group in integral+local:
        missing=constraint.difference(edge_band).length
        for row in group:
            row['unrecovered_length_m']=float(missing)
            trace_recovered=id(row) not in trace_by_row or id(row) in accepted_rows
            if missing<=EPS and trace_recovered:
                row.update(status='SEGMENTOS RECUPERADOS',reason='')
    return (points,faces,weights,ids[0],dict(zip(joins,ids[1:]))),rows
