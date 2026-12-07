"""Integração geométrica exata do contacto na faixa em planta de uma viga.

Diagnóstico de proximidade de região D — **não** equivale a VEd/MEd EC2.
Polígonos convexos em m, forças em kN e momentos em kNm. Não são usadas
aproximações de localização de nós nem áreas completas por célula.
"""
from __future__ import annotations
from dataclasses import dataclass
from math import hypot, isfinite


@dataclass(frozen=True)
class CorridorContact:
    width_m: float
    area_m2: float
    net_force_kN: float
    first_moment_kNm: float
    outside_area_m2: float
    outside_net_force_kN: float
    # Indica apenas presença de faixa física no corte, não interação estrutural validada.
    crosses_cut: bool


def _clip(poly, signed_distance):
    """Recorte de polígono convexo por semiplano assinado >= 0."""
    if not poly:
        return []
    out=[]
    prev=poly[-1]
    fp=signed_distance(prev)
    for cur in poly:
        fc=signed_distance(cur)
        inp=fp>=-1e-12
        inc=fc>=-1e-12
        if inc != inp:
            den=fp-fc
            if abs(den)>1e-15:
                t=max(0.,min(1.,fp/den))
                out.append((prev[0]+t*(cur[0]-prev[0]),
                            prev[1]+t*(cur[1]-prev[1])))
        if inc:
            out.append(cur)
        prev,fp=cur,fc
    return out


def _clip_polygon(subject, convex):
    """Intersecção com polígono CCW convexo."""
    poly=list(subject)
    for a,b in zip(convex,convex[1:]+convex[:1]):
        poly=_clip(poly,lambda pt,a=a,b=b:(b[0]-a[0])*(pt[1]-a[1])-
                   (b[1]-a[1])*(pt[0]-a[0]))
        if not poly:
            return []
    return poly


def _area_centroid(poly):
    if len(poly)<3:return 0.,(0.,0.)
    s=mx=my=0.
    for (x,y),(u,v) in zip(poly,poly[1:]+poly[:1]):
        cross=x*v-u*y
        s+=cross
        mx+=(x+u)*cross
        my+=(y+v)*cross
    if abs(s)<1e-13:return 0.,(0.,0.)
    return abs(s)/2.,(mx/(3*s),my/(3*s))


def beam_polygon(start, end, width):
    if not all(isfinite(float(v)) for v in (*start,*end,width)) or width<=0:
        raise ValueError('Faixa da viga: coordenadas ou largura inválidas.')
    dx,dy=end[0]-start[0],end[1]-start[1]
    length=hypot(dx,dy)
    if length<1e-8:raise ValueError('Faixa da viga: eixos coincidentes.')
    tx,ty=-dy/length*width/2,dx/length*width/2
    return [(start[0]-tx,start[1]-ty),(end[0]-tx,end[1]-ty),
            (end[0]+tx,end[1]+ty),(start[0]+tx,start[1]+ty)]


def audit_corridor(cells, *, start, end, width, direction, side, cut,
                   dead_kpa, outboard_area_m2, outboard_net_kN):
    """Células (u0,u1,v0,v1,q); recorte exato da faixa e volume exterior.

    `crosses_cut` exige intersecção da faixa COM a linha do corte; não basta
    a presença de faixa na área exterior. Reações subtraídas não são VEd.
    """
    if direction not in ('B','L') or side not in (-1,1):
        raise ValueError('Faixa da viga: direção/lado inválidos.')
    if not isfinite(dead_kpa) or not isfinite(cut):
        raise ValueError('Faixa da viga: valores não finitos.')
    ribbon=beam_polygon(start,end,width)
    # Há atravessamento quando o polígono da faixa corta a reta inteira
    # de secção dentro da largura real da sapata (verificado em cada célula).
    area=net=moment=0.
    umin=min(c[0] for c in cells);umax=max(c[1] for c in cells)
    vmin=min(c[2] for c in cells);vmax=max(c[3] for c in cells)
    pad=[(umin,vmin),(umax,vmin),(umax,vmax),(umin,vmax)]
    beam_inside_pad=_clip_polygon(pad,ribbon)
    coord=[pt[0] if direction=='B' else pt[1] for pt in beam_inside_pad]
    crosses=bool(coord and min(coord)<cut-1e-10 and max(coord)>cut+1e-10)
    for u0,u1,v0,v1,q in cells:
        base=[(u0,v0),(u1,v0),(u1,v1),(u0,v1)]
        clipped=_clip(base, lambda pt,dr=direction,sd=side,c=cut:
                      sd*((pt[0] if dr=='B' else pt[1])-c))
        if not clipped:continue
        inside=_clip_polygon(clipped,ribbon)
        a,centroid=_area_centroid(inside)
        if a:
            lever=(centroid[0] if direction=='B' else centroid[1])-cut
            area+=a
            net+=(q-dead_kpa)*a
            moment+=(q-dead_kpa)*a*lever
    if area>outboard_area_m2+1e-7:
        raise ArithmeticError('Faixa da viga excede a área exterior da sapata.')
    return CorridorContact(float(width),max(0.,float(area)),float(net),
        float(moment),max(0.,float(outboard_area_m2-area)),
        float(outboard_net_kN-net),crosses)
