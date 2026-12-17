"""Straight bar path screen at an actual beam-end node in the reference plane.

The bar is continued away from the beam span into the physical receiving
plate. Only the connected covered-concrete interval containing the end node
may be used; disconnected parts of a monolithic polygon are never added.
A known, wholly contained support face gives a conservative start plane at
its far projected edge. Unknown wall-node geometry is not replaced by a
column. Full-yield straight bond length is a sufficient geometric screen
for that detail, NOT a proof of anchorage or an adverse design conclusion.
"""
from math import hypot,isfinite
import numpy as np
from shapely.geometry import Point,LineString
from .section_biaxial import candidate_bars
from .joint_d_regions import straight_bond_screen


def _lines(g):
    if g.geom_type in ('LineString','LinearRing'):return [g]
    return [r for q in getattr(g,'geoms',[]) for r in _lines(q)]


def connected_ray_length(poly,point,direction,*,tol=1e-8):
    """Length from point to first free boundary, never bridge a void."""
    p=np.asarray(point,float);u=np.asarray(direction,float)
    if p.shape!=(2,) or u.shape!=(2,) or not np.isfinite(np.r_[p,u]).all() or abs(np.linalg.norm(u)-1)>1e-8:
        raise ValueError('Raio de amarração inválido.')
    if poly.is_empty or not poly.is_valid:return 0.
    if not poly.buffer(tol).covers(Point(p)):return 0.
    x0,y0,x1,y1=poly.bounds;L=max(hypot(x-p[0],y-p[1]) for x in (x0,x1) for y in (y0,y1))+1.
    line=LineString([p,p+L*u]);pieces=_lines(poly.intersection(line));intervals=[]
    for seg in pieces:
        proj=[float((np.asarray(v)-p)@u) for v in seg.coords];intervals.append((max(0.,min(proj)),max(proj)))
    # Adjacent pieces may share a boundary point. A genuine gap, however
    # small, is not counted as usable concrete beyond the tolerance.
    end=0.
    for a,b in sorted(intervals):
        if a>end+tol:break
        end=max(end,b)
    return float(end)


def screen_end(base,endpoint,axis,side,beam,candidate,mat,*,beam_cover_m,pad_cover_m,pad_h_m,support_face=None,support_radius_m=None):
    point=np.asarray(endpoint,float);u=np.asarray(axis,float)
    if point.shape!=(2,) or u.shape!=(2,) or not np.isfinite(np.r_[point,u]).all() or np.linalg.norm(u)<1e-10 or side not in ('A','B'):
        raise ValueError('Ligação de viga inválida.')
    if base.is_empty or not base.is_valid or base.area<=0 or not all(isfinite(x) and x>0 for x in (pad_cover_m,pad_h_m,beam_cover_m)):
        raise ValueError('Betão/recobrimento da ligação inválido.')
    u=u/np.linalg.norm(u);v=np.array([-u[1],u[0]]);out=-u if side=='A' else u
    phi=float(candidate['beam_bar_diameter_mm']);bars=candidate_bars(beam,candidate,beam_cover_m,mat);r=phi/2000.;margin=pad_cover_m+r
    fbd,_,lb=straight_bond_screen(phi,mat)
    safe=base.buffer(-margin,quad_segs=64)
    face_ok=support_face is not None and not support_face.is_empty and support_face.is_valid and base.buffer(1e-8).covers(support_face) and support_face.buffer(1e-8).covers(Point(point))
    # The conservative far-face plane is common to all parallel bars.
    # No projection of a partly unsupported or unknown support is credited.
    plane=None
    if face_ok:
        if support_radius_m is not None:
            if not isfinite(support_radius_m) or support_radius_m<=0 or np.linalg.norm(np.asarray([support_face.centroid.x,support_face.centroid.y])-point)>1e-7:
                raise ValueError('Raio/centro do pilar circular inválido.')
            if not base.buffer(1e-8).covers(Point(point).buffer(support_radius_m,quad_segs=64)):
                raise ValueError('Pilar circular fora da sapata.')
            plane=float(support_radius_m)
        else:plane=max(0.,max(float((np.asarray(x)-point)@out) for x in support_face.exterior.coords))
    details=[]
    for i,(y,z,A) in enumerate(bars,1):
        p=point+v*y/1000.;z_ok=abs(z)/1000.+margin<=pad_h_m/2+1e-8
        length=connected_ray_length(safe,p,out) if z_ok else 0.
        avail=max(0.,length-plane)*1000. if plane is not None else None
        details.append(dict(bar=i,centroid_y_mm=y,centroid_z_mm=z,area_mm2=A,bar_start_global_m=p.tolist(),vertical_cover_ok=bool(z_ok),node_to_limit_mm=length*1000.,length_beyond_face_mm=avail,required_mm=lb,full_yield_geometry_satisfied=None if avail is None else bool(z_ok and avail+1e-6>=lb)))
    passed=plane is not None and all(x['full_yield_geometry_satisfied'] for x in details)
    status=('COMPARAÇÃO GEOMÉTRICA SATISFEITA — POR VERIFICAR' if passed else 'SEM FACE DE REFERÊNCIA VALIDADA' if plane is None else 'COMPRIMENTO RETO INSUFICIENTE — PORMENOR POR VERIFICAR')
    return dict(status=status,passed=bool(passed),side=side,face_validated=bool(face_ok),face_projection_mm=None if plane is None else 1000*plane,bar_diameter_mm=phi,fbd_MPa=fbd,required_full_yield_mm=lb,minimum_from_node_mm=min(x['node_to_limit_mm'] for x in details),minimum_beyond_face_mm=None if plane is None else min(x['length_beyond_face_mm'] for x in details),bars=details,scope='EC2 8.4: comprimento reto a fyd, aderência desfavorável, alfa=1; geometria nominal no plano médio MEF, sem ganchos, acopladores, cintagem, interferências ou verificação de força efetivamente transferida.')
