"""Geometrias de base, sem extrapolação da área Winkler.
Contornos ortogonais e polígonos simples oblíquos experimentais no referencial
local B/L. Sem aberturas interiores ou contornos curvos. O motor valida a malha.
"""
from __future__ import annotations
from math import isfinite
from .foundation_network import NetworkError


def footprint_vertices(vertices, B, L):
    if vertices is None: return None
    try: pts=[(float(p[0]),float(p[1])) for p in vertices]
    except (ValueError,TypeError,IndexError) as exc:
        raise NetworkError('Contorno: utilizar pares de coordenadas locais X,Y.') from exc
    if len(pts)>1 and abs(pts[0][0]-pts[-1][0])<1e-9 and abs(pts[0][1]-pts[-1][1])<1e-9:
        pts.pop()
    if not (4<=len(pts)<=32) or any(not all(isfinite(v) for v in p) for p in pts):
        raise NetworkError('Contorno: 4 a 32 vértices finitos sem furos.')
    eps=1e-8
    if any(abs(x)>B/2+eps or abs(y)>L/2+eps for x,y in pts):
        raise NetworkError('Contorno físico excede B/L ou não usa coordenadas locais.')
    segments=list(zip(pts,pts[1:]+pts[:1]))
    from .network_polygon_mesh import is_oblique, geometry_library
    if is_oblique(pts):
        Polygon,_,_,_=geometry_library()
        g=Polygon(pts)
        if not g.is_valid or g.area<.01 or g.area>B*L+1e-8 or any(__import__('math').hypot(b[0]-a[0],b[1]-a[1])<.01 for a,b in segments):
            raise NetworkError('Contorno oblíquo inválido, autointersectado ou com aresta <10 mm.')
        if any(abs(a-b)>1e-8 for a,b in zip(g.bounds,(-B/2,-L/2,B/2,L/2))):
            raise NetworkError('B/L devem ser a caixa envolvente REAL do polígono local.')
        return tuple(pts)
    for a,b in segments:
        dx=abs(b[0]-a[0]);dy=abs(b[1]-a[1])
        if (dx<eps)==(dy<eps) or max(dx,dy)<.01:
            raise NetworkError('Contorno não ortogonal, aresta nula ou demasiado curta (<10 mm).')
    # Intersecção de arestas não adjacentes; inclui tangências e sobreposições.
    def crossing(edge1, edge2):
        a,b=edge1;c,d=edge2
        x1,x2=sorted((a[0],b[0]));y1,y2=sorted((a[1],b[1]))
        u1,u2=sorted((c[0],d[0]));v1,v2=sorted((c[1],d[1]))
        if abs(x1-x2)<eps and abs(u1-u2)<eps:
            return abs(x1-u1)<eps and min(y2,v2)>=max(y1,v1)-eps
        if abs(y1-y2)<eps and abs(v1-v2)<eps:
            return abs(y1-v1)<eps and min(x2,u2)>=max(x1,u1)-eps
        if abs(x1-x2)<eps:
            return u1-eps<=x1<=u2+eps and y1-eps<=v1<=y2+eps
        return x1-eps<=u1<=x2+eps and v1-eps<=y1<=v2+eps
    n=len(segments)
    for i in range(n):
        for j in range(i+1,n):
            if j==i+1 or (i==0 and j==n-1):continue
            if crossing(segments[i],segments[j]):
                raise NetworkError('Contorno com arestas cruzadas/sobrepostas ou autointersecção.')
    area=abs(sum(x*y2-x2*y for (x,y),(x2,y2) in segments))/2.
    if area<.01 or area>B*L+1e-8:
        raise NetworkError('Contorno com área nula/incompatível com B/L.')
    if min(p[0] for p in pts)>-B/2+1e-8 or max(p[0] for p in pts)<B/2-1e-8 or \
       min(p[1] for p in pts)>-L/2+1e-8 or max(p[1] for p in pts)<L/2-1e-8:
        raise NetworkError('B/L devem ser a caixa envolvente REAL do polígono local.')
    return tuple(pts)


def footprint_area(pad):
    vertices=footprint_vertices(pad.footprint_local,pad.B,pad.L)
    if vertices is None: return pad.B*pad.L
    return abs(sum(a[0]*b[1]-b[0]*a[1] for a,b in zip(vertices,vertices[1:]+vertices[:1])))/2.


def in_footprint(vertices,x,y,*,include_edge=True):
    """Ponto no polígono por ray casting, com bordo incluído por defeito."""
    from .network_polygon_mesh import is_oblique, geometry_library
    if is_oblique(vertices):
        Polygon,Point,_,_=geometry_library();p=Point(x,y);g=Polygon(vertices)
        return g.buffer(1e-9).covers(p) if include_edge else g.contains(p)
    inside=False
    for (ax,ay),(bx,by) in zip(vertices,vertices[1:]+vertices[:1]):
        if min(ax,bx)-1e-9<=x<=max(ax,bx)+1e-9 and \
           min(ay,by)-1e-9<=y<=max(ay,by)+1e-9 and \
           (abs(ax-bx)<1e-9 and abs(x-ax)<1e-9 or
            abs(ay-by)<1e-9 and abs(y-ay)<1e-9):
            return include_edge
        if (ay>y)!=(by>y):
            xx=ax+(bx-ax)*(y-ay)/(by-ay)
            if x<xx:inside=not inside
    return inside


def parse_footprint(text):
    """Sintaxe do editor: x,y|x,y|...; com pelo menos quatro vértices."""
    if not text or not text.strip(): return None
    try:
        return tuple(tuple(float(v.strip().replace(',','.')) for v in p.split(','))
                     for p in text.split('|'))
    except ValueError as exc:
        raise NetworkError('Contorno: usar x,y|x,y|... (ponto decimal).') from exc


def format_footprint(points):
    return '|'.join(f'{x:g},{y:g}' for x,y in points) if points else ''


def footprint_centroid(pad):
    """Centroide global da área real, para peso próprio/pressão uniforme."""
    from math import cos,sin,radians
    vertices=footprint_vertices(pad.footprint_local,pad.B,pad.L)
    if vertices is None:return pad.x,pad.y
    products=[a[0]*b[1]-b[0]*a[1] for a,b in zip(vertices,vertices[1:]+vertices[:1])]
    signed=sum(products)
    if abs(signed)<1e-10:raise NetworkError('Contorno sem área útil.')
    cx=sum((a[0]+b[0])*v for a,b,v in zip(vertices,vertices[1:]+vertices[:1],products))/(3*signed)
    cy=sum((a[1]+b[1])*v for a,b,v in zip(vertices,vertices[1:]+vertices[:1],products))/(3*signed)
    theta=radians(pad.angle_deg);c=cos(theta);s=sin(theta)
    return pad.x+c*cx-s*cy,pad.y+s*cx+c*cy


def segment_in_footprint(vertices, a, b):
    """Exige que TODO o troço esteja no polígono, não só pontos de Gauss.

    Divide o segmento em cada intersecção com as arestas ortogonais; testa
    pontos intermédios para detectar passagens em reentrâncias do polígono.
    """
    from .network_polygon_mesh import is_oblique,geometry_library
    if is_oblique(vertices):
        Polygon,_,LineString,_=geometry_library()
        return Polygon(vertices).buffer(1e-9).covers(LineString([a,b]))
    ax,ay=a;bx,by=b
    t_values=[0.,1.]
    for (x1,y1),(x2,y2) in zip(vertices,vertices[1:]+vertices[:1]):
        if abs(x1-x2)<1e-10 and abs(bx-ax)>1e-10:
            t=(x1-ax)/(bx-ax);y=ay+t*(by-ay)
            if 0<t<1 and min(y1,y2)-1e-9<=y<=max(y1,y2)+1e-9:t_values.append(t)
        elif abs(y1-y2)<1e-10 and abs(by-ay)>1e-10:
            t=(y1-ay)/(by-ay);x=ax+t*(bx-ax)
            if 0<t<1 and min(x1,x2)-1e-9<=x<=max(x1,x2)+1e-9:t_values.append(t)
    return all(in_footprint(vertices,ax+t*(bx-ax),ay+t*(by-ay)) for t in (0.,1.)) and \
        all(in_footprint(vertices,ax+(lo+hi)/2*(bx-ax),ay+(lo+hi)/2*(by-ay))
            for lo,hi in zip(sorted(set(t_values)),sorted(set(t_values))[1:]) if hi-lo>1e-10)
