"""Geometric audit of physical foundation footprints and optional shared slab seams.

Pure Python implementation: no Shapely/GEOS dependency for the Windows build.
Intersection is computed by subdividing local ORTHOGONAL footprints into
non-overlapping rectangles and clipping their (possibly rotated) quadrilaterals.

A positive-area overlap is NEVER silently merged; one physical slab is required.
A declared continuous interface is admitted only along a positive-length common
boundary with a node-to-node CONFORMING mesh. No artificial rigid links or
pressure overlap are created; these are elastic perfectly bonded shell seams,
not a validated RC joint or an EC2 connection calculation.
"""
from __future__ import annotations
from math import cos, sin, radians, hypot
from .foundation_network import NetworkError
from .network_footprint import footprint_vertices, in_footprint

_TOL = 1.e-8


def _global(p, xy):
    a=radians(p.angle_deg);c,s=cos(a),sin(a)
    x,y=xy
    return (p.x+c*x-s*y, p.y+s*x+c*y)


def boundary(p):
    v=footprint_vertices(p.footprint_local,p.B,p.L)
    if v is None:
        v=((-p.B/2,-p.L/2),(p.B/2,-p.L/2),
           (p.B/2,p.L/2),(-p.B/2,p.L/2))
    return [_global(p,xy) for xy in v]


def _cell_polygons(p):
    polygon=footprint_vertices(p.footprint_local,p.B,p.L)
    if polygon is None:return [boundary(p)]
    xs=sorted(set(x for x,_ in polygon));ys=sorted(set(y for _,y in polygon))
    result=[]
    for x0,x1 in zip(xs,xs[1:]):
        for y0,y1 in zip(ys,ys[1:]):
            if in_footprint(polygon,(x0+x1)/2,(y0+y1)/2,include_edge=False):
                result.append([_global(p,pt) for pt in ((x0,y0),(x1,y0),(x1,y1),(x0,y1))])
    return result


def _signed(poly):
    return sum(x*y1-x1*y for (x,y),(x1,y1) in zip(poly,poly[1:]+poly[:1]))/2


def _clip(subject, clipper):
    """Convex Sutherland-Hodgman clipping, stable under pad rotations."""
    sense=1 if _signed(clipper)>0 else -1
    poly=list(subject)
    for c,d in zip(clipper,clipper[1:]+clipper[:1]):
        if not poly:break
        def cross(a):return sense*((d[0]-c[0])*(a[1]-c[1])-(d[1]-c[1])*(a[0]-c[0]))
        def intersection(a,b,va,vb):
            den=va-vb
            if abs(den)<1e-20:return a
            t=max(0.,min(1.,va/den))
            return (a[0]+t*(b[0]-a[0]),a[1]+t*(b[1]-a[1]))
        output=[]
        for a,b in zip(poly[-1:]+poly[:-1],poly):
            va,vb=cross(a),cross(b)
            inside_a=va>=-_TOL;inside_b=vb>=-_TOL
            if inside_a != inside_b:output.append(intersection(a,b,va,vb))
            if inside_b:output.append(b)
        poly=output
    return poly


def actual_overlap_area(a,b):
    """Exact polygon intersection for valid orthogonal local footprints."""
    from .network_polygon_mesh import is_oblique,geometry_library
    if is_oblique(a.footprint_local) or is_oblique(b.footprint_local):
        Polygon,_,_,_=geometry_library()
        return Polygon(boundary(a)).intersection(Polygon(boundary(b))).area
    total=0.
    polys_a=_cell_polygons(a);polys_b=_cell_polygons(b)
    for pa in polys_a:
        ax0=min(x for x,y in pa);ax1=max(x for x,y in pa)
        ay0=min(y for x,y in pa);ay1=max(y for x,y in pa)
        for pb in polys_b:
            if max(x for x,y in pb)<=ax0+_TOL:continue
            if min(x for x,y in pb)>=ax1+_TOL:continue
            if max(y for x,y in pb)<=ay0-_TOL or min(y for x,y in pb)>=ay1+_TOL:continue
            cp=_clip(pa,pb)
            if len(cp)>=3:total+=abs(_signed(cp))
    return total


def common_edge_segments(a,b):
    """Return shared boundary segments of nonzero length, not corner contacts."""
    pa=boundary(a);pb=boundary(b);out=[]
    for p,q in zip(pa,pa[1:]+pa[:1]):
        vx=q[0]-p[0];vy=q[1]-p[1];L=hypot(vx,vy)
        if L<1e-8:continue
        ux,uy=vx/L,vy/L
        for r,s in zip(pb,pb[1:]+pb[:1]):
            # Entire second segment lies on the same infinite line.
            d0=(r[0]-p[0])*(-uy)+(r[1]-p[1])*ux
            d1=(s[0]-p[0])*(-uy)+(s[1]-p[1])*ux
            if max(abs(d0),abs(d1))>_TOL:continue
            t0=(r[0]-p[0])*ux+(r[1]-p[1])*uy
            t1=(s[0]-p[0])*ux+(s[1]-p[1])*uy
            lo=max(0.,min(t0,t1));hi=min(L,max(t0,t1))
            if hi-lo>_TOL:
                out.append(((p[0]+ux*lo,p[1]+uy*lo),
                            (p[0]+ux*hi,p[1]+uy*hi)))
    return out


def audit_physical_footprints(pads):
    """Fail closed if ANY physical concrete/contact areas overlap."""
    for i,a in enumerate(pads):
        for b in pads[i+1:]:
            area=actual_overlap_area(a,b)
            if area>1e-8:
                raise NetworkError(f'{a.name} e {b.name}: sobreposição física real '
                    f'de {area:.6f} m². Não duplicar ShellMITC4/molas/peso. '
                    'Definir uma única placa física ou rever as dimensões; '
                    'a junção automática de áreas sobrepostas NÃO está validada.')


def validated_continuity_pairs(pads, nodes, pairs):
    """Map coincident *independent* nodes on declared shared boundary.

    Requires matching nodes at each interface. No mortars/MPC projection,
    no rigid offsets, no assumption of RC monolithic behaviour from mere touch.
    """
    if not pairs:return []
    names={p.name:i for i,p in enumerate(pads)}
    if not isinstance(pairs,(tuple,list)):raise NetworkError('Continuidade: lista de pares inválida.')
    seen=set();ties=[];linked=set()
    for pair in pairs:
        if not isinstance(pair,(tuple,list)) or len(pair)!=2:
            raise NetworkError('Continuidade: indicar pares [fundação A, fundação B].')
        a,b=(str(x).strip() for x in pair)
        if a not in names or b not in names or a==b:
            raise NetworkError(f'Continuidade: fundações inválidas {a}, {b}.')
        key=frozenset((a,b))
        if key in seen:raise NetworkError(f'Continuidade duplicada entre {a} e {b}.')
        seen.add(key);pa=pads[names[a]];pb=pads[names[b]]
        if any(abs(getattr(pa,x)-getattr(pb,x))>1e-7 for x in ('h','Ecm_MPa','nu')):
            raise NetworkError(f'{a}/{b}: continuidade de placa não validada com '
                'espessura ou propriedades do betão diferentes; requer modelo da transição.')
        segments=common_edge_segments(pa,pb)
        if not segments:raise NetworkError(f'{a}/{b}: não têm um bordo físico comum de comprimento positivo.')
        def at_segment(n):
            for p,q in segments:
                L=hypot(q[0]-p[0],q[1]-p[1]);ux=(q[0]-p[0])/L;uy=(q[1]-p[1])/L
                v=(n.x-p[0])*ux+(n.y-p[1])*uy
                d=abs((n.x-p[0])*(-uy)+(n.y-p[1])*ux)
                if d<1e-7 and -1e-7<=v<=L+1e-7:return True
            return False
        na=[n for n in nodes if n.pad==names[a] and at_segment(n)]
        nb=[n for n in nodes if n.pad==names[b] and at_segment(n)]
        if len(na)<2 or len(nb)<2:
            raise NetworkError(f'{a}/{b}: malha sem nós suficientes na interface comum.')
        if len(na)!=len(nb):
            raise NetworkError(f'{a}/{b}: malhas NÃO conformes na interface '
                               f'({len(na)} vs {len(nb)} nós). Não interpolar rigidez artificialmente; '
                               'ajustar a malha/contorno e repetir.')
        for n in na:
            matches=[m for m in nb if hypot(n.x-m.x,n.y-m.y)<1e-7]
            if len(matches)!=1:
                raise NetworkError(f'{a}/{b}: nó da interface sem correspondente; '
                                   'malha não conforme — análise bloqueada.')
            m=matches[0]
            if n.tag in linked or m.tag in linked:
                raise NetworkError('Continuidade: nó pertence a várias interfaces; '
                                   'junção em T/canto requer malha topológica unificada.')
            linked.update((n.tag,m.tag))
            ties.append((n.tag,m.tag,a,b))
    return ties
