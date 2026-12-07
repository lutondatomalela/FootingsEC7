"""Physical bearing footprint audit, independent from punching resistance.

The support uses the *declared* local axes. We never rotate it to fit, clip its
loaded area for resistance or move its centre. A partial overlap requires a
separate load-transfer model and cannot be treated as an ordinary edge column.
"""
from math import isfinite
from shapely.geometry import Point,box


def audit_support_footprint(base,support,*,angle_deg=0.):
    """Return contained/outside area, not effective concrete resistance area.

    ``base`` is the physical foundation polygon in the support's local frame.
    ``support`` is (x,y,b,l,shape) in that frame. Rotation is metadata only.
    A tolerance of 1e-8 m is consistent with the reference punching method.
    """
    x,y,b,l,shape=support
    if not all(isfinite(float(v)) for v in (x,y,b,l,angle_deg)) or min(b,l)<=0:
        raise ValueError('Geometria do apoio inválida.')
    if base.is_empty or not base.is_valid or base.area<=0:
        raise ValueError('Contorno físico de fundação inválido.')
    if shape=='circular':
        if abs(b-l)>1e-8:raise ValueError('Apoio circular com dimensões inconsistentes.')
        face=Point(x,y).buffer(b/2,quad_segs=64)
    elif shape=='rectangular':
        face=box(x-b/2,y-l/2,x+b/2,y+l/2)
    else:raise ValueError('Tipo de apoio inválido.')
    center=Point(x,y);inside=face.intersection(base).area;outside=face.difference(base).area
    contained=bool(base.buffer(1e-8).covers(face));center_inside=bool(base.buffer(1e-8).covers(center))
    if contained:status='FACE INTEGRALMENTE CONTIDA'
    elif inside<=1e-12:status='BLOQUEADO — FACE SEM ÁREA DE CONTACTO'
    elif not center_inside:status='BLOQUEADO — CENTRO DO APOIO FORA DA PLACA'
    else:status='BLOQUEADO — FACE PARCIALMENTE FORA DA PLACA'
    clearance=float(center.distance(base.boundary))*(1 if base.covers(center) else -1)
    return dict(status=status,contained=contained,center_inside=center_inside,
                support_shape=shape,support_angle_deg=float(angle_deg),support_area_m2=float(face.area),
                overlap_area_m2=float(inside),outside_area_m2=float(outside),
                outside_fraction=float(outside/face.area),center_signed_clearance_m=clearance,
                scope='Geometria no referencial declarado; sobreposição não é área resistente de biela. Sem alteração de orientação ou posição.')
