"""Geometria das fontes de carga face a um contorno de controlo FIXO.

Diagnóstico conservador de concentrações e descontinuidades sobre a
fronteira de recuperação de uma ShellMITC4. Não calcula resistência EC2.
As fontes usam as coordenadas físicas anteriores à interpolação nodal.
"""
from __future__ import annotations
from math import hypot, isfinite
from .foundation_network import NetworkError


def _on_segment(x, y, a, b, eps):
    ax, ay = a; bx, by = b
    vx, vy = bx-ax, by-ay
    length = hypot(vx, vy)
    if length < eps:
        raise NetworkError('Auditoria de fontes: aresta degenerada.')
    s = ((x-ax)*vx + (y-ay)*vy)/(length*length)
    distance = abs((x-ax)*vy-(y-ay)*vx)/length
    return -eps/length <= s <= 1+eps/length and distance <= eps


def _distance_to_segment(p, a, b):
    vx,vy=b[0]-a[0],b[1]-a[1]
    d2=vx*vx+vy*vy
    if d2<=0:raise NetworkError('Auditoria de fontes: aresta degenerada.')
    t=max(0.,min(1.,((p[0]-a[0])*vx+(p[1]-a[1])*vy)/d2))
    return hypot(p[0]-a[0]-t*vx,p[1]-a[1]-t*vy)


def _segment_crosses(p, q, a, b, eps):
    """True if two closed segments intersect, including collinear overlap."""
    vx,vy=q[0]-p[0],q[1]-p[1]
    wx,wy=b[0]-a[0],b[1]-a[1]
    cross=vx*wy-vy*wx
    dx,dy=a[0]-p[0],a[1]-p[1]
    scale=max(1.,hypot(vx,vy)*hypot(wx,wy))
    if abs(cross)<eps*scale:
        return (_on_segment(*p,a,b,eps) or _on_segment(*q,a,b,eps)
                or _on_segment(*a,p,q,eps) or _on_segment(*b,p,q,eps))
    t=(dx*wy-dy*wx)/cross
    u=(dx*vy-dy*vx)/cross
    return -eps<=t<=1+eps and -eps<=u<=1+eps


def audit_boundary_sources(physical_corners, sources, *, tolerance_m=1e-7):
    """Return deterministic source/contour intersection status.

    `sources=None` differs from an explicitly empty collection: geometry not
    available is never described as a clean, independently checked cut.
    Point loads on the contour and line loads running along it are flagged as
    severe. Crossing line loads are also recorded, as a separate condition.
    Area actions are continuous and do not have an isolated edge intersection.
    """
    pts=tuple(tuple(map(float,p)) for p in physical_corners)
    if len(pts)!=4 or any(len(p)!=2 or not all(isfinite(v) for v in p) for p in pts):
        raise NetworkError('Auditoria de fontes: contorno inválido.')
    if not isfinite(tolerance_m) or tolerance_m<=0:
        raise NetworkError('Auditoria de fontes: tolerância inválida.')
    edges=list(zip(pts,pts[1:]+pts[:1]))
    if sources is None:
        return {'status':'GEOMETRIA DAS FONTES NÃO DISPONÍVEL',
                'qualified_boundary':False,'interferences':[],
                'source_count':None,'tolerance_m':tolerance_m}
    found=[];count=0
    for src in sources:
        count+=1
        name=str(src.source)
        shape=str(src.shape)
        if shape=='area':continue
        if shape not in ('point','line'):
            raise NetworkError('Auditoria de fontes: tipo de carga desconhecido.')
        p=(float(src.x1),float(src.y1))
        q=(float(src.x2),float(src.y2))
        if not all(isfinite(v) for v in (*p,*q)):
            raise NetworkError('Auditoria de fontes: coordenadas não finitas.')
        if shape=='point':
            distance=min(_distance_to_segment(p,a,b) for a,b in edges)
            if distance<=tolerance_m:
                found.append(dict(pad=str(src.pad),source=name,shape=shape,
                     classification='PONTO_SOBRE_O_CONTORNO',
                     distance_to_boundary_m=distance))
        else:
            hits=[i for i,(a,b) in enumerate(edges)
                  if _segment_crosses(p,q,a,b,tolerance_m)]
            if not hits:continue
            # Line-collinear with an edge is more severe than a transverse crossing.
            overlap=False
            for i in hits:
                a,b=edges[i]
                vx,vy=b[0]-a[0],b[1]-a[1]
                d=hypot(vx,vy)
                if (abs((p[0]-a[0])*vy-(p[1]-a[1])*vx)/d<=tolerance_m
                    and abs((q[0]-a[0])*vy-(q[1]-a[1])*vx)/d<=tolerance_m):
                    t0=((p[0]-a[0])*vx+(p[1]-a[1])*vy)/(d*d)
                    t1=((q[0]-a[0])*vx+(q[1]-a[1])*vy)/(d*d)
                    if min(1.,max(t0,t1))-max(0.,min(t0,t1))>tolerance_m/d:
                        overlap=True
            found.append(dict(pad=str(src.pad),source=name,shape=shape,
                classification=('LINHA_SOBRE_O_CONTORNO' if overlap
                                else 'LINHA_INTERSETA_O_CONTORNO'),
                edges_intersected=hits))
    severe=any(f['classification'] in ('PONTO_SOBRE_O_CONTORNO','LINHA_SOBRE_O_CONTORNO') for f in found)
    status=('CARGA_CONCENTRADA_NA_FRONTEIRA' if severe else
            'LINHA_CRUZA_FRONTEIRA' if found else 'SEM_INTERFERÊNCIAS_IDENTIFICADAS')
    return {'status':status,'qualified_boundary':not found,
            'interferences':found,'source_count':count,'tolerance_m':tolerance_m,
            'note':'Teste geométrico de cargas físicas; ausência de interferência não prova convergência nem EC2.'}
