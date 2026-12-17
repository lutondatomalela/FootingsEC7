"""Physical plan geometry of beam ends at independent rectangular foundations.

Necessary geometric screens only: no FE extrapolation, no adopted reinforcement,
no assertion of anchorage resistance. Coordinates in m, bar diameters in mm.
"""
from math import isfinite
import numpy as np
from shapely.geometry import Point, Polygon
from shapely.affinity import rotate, translate
from shapely.geometry import box
from .network_beam_anchorage import connected_ray_length


def _xy(value):
    p = np.asarray(value, dtype=float)
    if p.shape != (2,) or not np.isfinite(p).all():
        raise ValueError('Coordenadas 2D inválidas.')
    return p


def _unit(value):
    p = _xy(value)
    norm = np.linalg.norm(p)
    if norm <= 1e-10:
        raise ValueError('Direção de viga nula.')
    return p / norm


def _positive(*values):
    if not all(isfinite(float(v)) and float(v) > 0 for v in values):
        raise ValueError('Dimensões/recobrimento inválidos.')


def rectangular_joint(member, geometry, node_xy):
    """Reject incompatible registry/config geometry rather than silently align."""
    B, L, h = (float(member[k]) for k in ('B', 'L', 'h'))
    bx, ly, cover = (float(geometry[k]) for k in ('bx', 'ly', 'c_nom'))
    _positive(B,L,h,bx,ly,cover)
    if geometry.get('column_shape') != 'rectangular':
        raise ValueError('Apenas apoio retangular independente neste ensaio.')
    if any(abs(float(geometry[k])-v)>1e-8 for k,v in zip(('B','L','h'),(B,L,h))):
        raise ValueError('Geometria da rede difere do cadastro; confirmar implantação.')
    angle=float(member.get('angle_deg',0.))
    if not isfinite(angle): raise ValueError('Rotação inválida.')
    center=_xy((member['x'],member['y'])); off=_xy((geometry['column_offset_x'],geometry['column_offset_y']))
    def world(poly):
        return translate(rotate(poly,angle,origin=(0,0)),*center)
    base=world(box(-B/2,-L/2,B/2,L/2))
    face=world(box(off[0]-bx/2,off[1]-ly/2,off[0]+bx/2,off[1]+ly/2))
    p=_xy(node_xy)
    if np.linalg.norm(p-np.array([face.centroid.x,face.centroid.y]))>1e-7 or not base.buffer(1e-8).covers(face):
        raise ValueError('Face do pilar não validada na implantação física.')
    return base,face


def isolated_joint(member,geometry,node_xy,*,allow_circular=False):
    """Explicit circular support, exact radius and rectangular pad containment.

    The display polygon is inscribed and is NOT used to determine the far
    projection or prove a hook path. bx is the documented diameter.
    """
    if geometry.get('column_shape')!='circular' or not allow_circular:
        base,face=rectangular_joint(member,geometry,node_xy);return base,face,None
    B,L,h=(float(member[k]) for k in ('B','L','h'));D=float(geometry['bx']);cover=float(geometry['c_nom'])
    _positive(B,L,h,D,cover)
    if any(abs(float(geometry[k])-v)>1e-8 for k,v in zip(('B','L','h'),(B,L,h))):raise ValueError('Geometria da rede difere do cadastro; confirmar implantação.')
    angle=float(member.get('angle_deg',0.));center=_xy((member['x'],member['y']));off=_xy((geometry['column_offset_x'],geometry['column_offset_y']));p=_xy(node_xy)
    if not isfinite(angle):raise ValueError('Rotação inválida.')
    a=np.deg2rad(angle);R=np.array([[np.cos(a),-np.sin(a)],[np.sin(a),np.cos(a)]])
    c=center+R@off;r=D/2
    if np.linalg.norm(p-c)>1e-7 or abs(off[0])+r>B/2+1e-8 or abs(off[1])+r>L/2+1e-8:raise ValueError('Face circular do pilar não validada na implantação física.')
    base=translate(rotate(box(-B/2,-L/2,B/2,L/2),angle,origin=(0,0)),*center)
    return base,Point(c).buffer(r,quad_segs=64),r


def screen_port(base, face, node_xy, span_direction, width_m, height_m,
                pad_h_m, pad_cover_m, beam_cover_m, diameters_mm, *, face_radius_m=None):
    """Bound the straight continuation beyond the far projected support plane.

    Upper bound over all parallel bar axes in the covered beam strip (no
    stirrup inset credited), intersected with the covered pad. Negative signed
    margin means not even a single eligible bar centre reaches that plane.
    No hook/side-face/node compression or other topology is evaluated.
    The beam entry points describe plan geometry only, not section actions.
    """
    p=_xy(node_xy); d=_unit(span_direction); u=-d; v=np.array([-u[1],u[0]])
    _positive(width_m,height_m,pad_h_m,pad_cover_m,beam_cover_m)
    if (base.is_empty or face.is_empty or not base.is_valid or not face.is_valid
        or base.geom_type!='Polygon' or face.geom_type!='Polygon'
        or not base.equals(base.convex_hull) or not face.equals(face.convex_hull)
        or not base.buffer(1e-8).covers(face) or not face.buffer(1e-8).covers(Point(p))):
        raise ValueError('Prisma/face convexos e contidos necessários.')
    if abs(height_m-pad_h_m)>1e-8:
        raise ValueError('Alturas diferentes: é necessário definir as cotas 3D reais.')
    if face_radius_m is None:
        far=max(float((_xy(q)-p)@u) for q in face.exterior.coords)
    else:
        _positive(face_radius_m)
        if (np.linalg.norm(_xy((face.centroid.x,face.centroid.y))-p)>1e-7
                or np.max(abs(np.linalg.norm(np.asarray(face.exterior.coords)-p,axis=1)-face_radius_m))>1e-8
                or base.boundary.distance(Point(p))<face_radius_m-1e-8):
            raise ValueError('Raio/centro do pilar circular incompatível.')
        far=float(face_radius_m)
    length=max(float(np.linalg.norm(_xy(q)-p)) for q in base.exterior.coords)+width_m+1.
    # Distances measured in the direction into the span; full section corners
    # can meet the plate boundary at different stations in an oblique beam.
    entry=[]
    for t in (-width_m/2,0.,width_m/2):
        q=p+t*v
        if not base.buffer(1e-8).covers(Point(q)):
            entry.append(dict(transverse_m=t,covered_at_node=False,station_m=None,xy_m=None));continue
        s=connected_ray_length(base,q,d)
        entry.append(dict(transverse_m=t,covered_at_node=True,station_m=s,xy_m=(q+s*d).tolist()))
    rows=[]
    for phi in diameters_mm:
        phi=float(phi)
        if not isfinite(phi) or not 0<phi<=40: raise ValueError('Diâmetro inválido.')
        if any(r['phi_mm']==phi for r in rows): raise ValueError('Diâmetro repetido.')
        r=phi/2000.; w=width_m/2-beam_cover_m-r; margin=pad_cover_m+r
        safe=base.buffer(-margin,join_style=2)
        if w<=0 or safe.is_empty or min(height_m/2-beam_cover_m-r,pad_h_m/2-margin)<=0:
            rows.append(dict(phi_mm=phi,status='SEM DOMÍNIO COBERTO',signed_margin_mm=None,max_straight_mm=0.,min_basic_mm=max(10*phi,100.),meets_basic_minimum=False));continue
        strip=Polygon([p-length*u-w*v,p+length*u-w*v,p+length*u+w*v,p-length*u+w*v])
        allowed=safe.intersection(strip)
        if allowed.is_empty or allowed.geom_type!='Polygon' or allowed.area<=0:
            rows.append(dict(phi_mm=phi,status='SEM DOMÍNIO COBERTO',signed_margin_mm=None,max_straight_mm=0.,min_basic_mm=max(10*phi,100.),meets_basic_minimum=False));continue
        signed=(max(float((_xy(q)-p)@u) for q in allowed.exterior.coords)-far)*1000
        available=max(0.,signed); minimum=max(10*phi,100.)
        rows.append(dict(phi_mm=phi,signed_margin_mm=signed,max_straight_mm=available,min_basic_mm=minimum,
            meets_basic_minimum=bool(available>=minimum-1e-7),
            status='LIMITE GEOMÉTRICO COMPATÍVEL — POR VERIFICAR' if available>=minimum-1e-7 else 'LIMITE GEOMÉTRICO INSUFICIENTE'))
    if not rows: raise ValueError('Catálogo de diâmetros vazio.')
    return dict(span_direction_xy=d.tolist(),continuation_direction_xy=u.tolist(),far_projected_face_mm=far*1000,
                entry_plan=entry,diameters=rows,all_below_basic_minimum=all(not r['meets_basic_minimum'] for r in rows),
                ec2_design_eligibility='NÃO',scope='Limite superior da amarração reta além do plano exterior projetado. Mínimo necessário max(10φ,100 mm), não lbd completo. Sem estribos, dobras, forças na face física ou resistência STM.')
