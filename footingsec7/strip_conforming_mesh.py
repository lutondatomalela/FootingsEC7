"""Opt-in structured mesh fitted to physical strip boundaries in local axes.

Does not move physical points or claim oblique constraint recovery. A rejected
strip remains in the audit; it is never credited as conforming by selection.
"""
from math import ceil, isfinite
import numpy as np
from shapely.geometry import Polygon, box
from .network_footprint import footprint_vertices
from .network_polygon_mesh import is_oblique

EPS=1e-7
MIN_GAP=.01
MAX_ASPECT=20.
MAX_CELLS=3000


def _unique(values):
    out=[]
    for v in sorted(values):
        if not out or v-out[-1]>EPS:out.append(float(v))
    return out


def _grid(anchors_x,anchors_y,hx,hy):
    x,y=_unique(anchors_x),_unique(anchors_y)
    dx=np.diff(x);dy=np.diff(y)
    if min(dx.min(),dy.min())<MIN_GAP-EPS:
        raise ValueError('Estações distintas a menos de 10 mm; sem deslocar a geometria.')
    # Subdivide long intervals, including a perpendicular limit on aspect ratio.
    hx=min(hx,MAX_ASPECT*dy.min());hy=min(hy,MAX_ASPECT*dx.min())
    def refine(a,h):
        counts=[max(1,ceil((b-v)/h-1e-10)) for v,b in zip(a,a[1:])]
        if sum(counts)>MAX_CELLS:raise ValueError('Limite de discretização local excedido.')
        return [v+(b-v)*i/n for v,b,n in zip(a,a[1:],counts) for i in range(n)]+[a[-1]]
    gx,gy=refine(x,hx),refine(y,hy)
    cells=(len(gx)-1)*(len(gy)-1)
    if cells>MAX_CELLS:raise ValueError('Limite de 3000 células por grelha local excedido.')
    dx=np.diff(gx);dy=np.diff(gy)
    if min(dx.min(),dy.min())<MIN_GAP-EPS or max(dx.max()/dy.min(),dy.max()/dx.min())>MAX_ASPECT+EPS:
        raise ValueError('Qualidade geométrica da grelha local insuficiente.')
    return gx,gy


def plan_grid(p, nx, ny, positions, specs, *, other_x=(), other_y=()):
    """Return local grid and per-strip dispositions. Atomic insertion, no snapping.

    Physical centres/boundaries/beam anchors outrank optional strip boundaries.
    When a candidate is incompatible, it is retained as a rejected request.
    """
    poly=footprint_vertices(p.footprint_local,p.B,p.L)
    def row(s,status,reason=''):
        return dict(member=s['member'],id=s['id'],physical_element=p.name,status=status,reason=reason)
    if not specs:return None,[]
    if is_oblique(poly):return None,[row(s,'NÃO CONFORMADA','Contorno oblíquo: exige malha com segmentos internos arbitrários.') for s in specs]
    base=Polygon(poly) if poly else box(-p.B/2,-p.L/2,p.B/2,p.L/2)
    ax=_unique([-p.B/2,0.,p.B/2,*other_x,*[v[2] for v in positions],*[v[0] for v in (poly or [])]])
    ay=_unique([-p.L/2,0.,p.L/2,*other_y,*[v[3] for v in positions],*[v[1] for v in (poly or [])]])
    a=np.deg2rad(p.angle_deg);rot=np.array([[np.cos(a),np.sin(a)],[-np.sin(a),np.cos(a)]])
    center=np.array([p.x,p.y])
    overrides={tuple(s['trace_base_mesh']) for s in specs if s.get('full_partition') and 'trace_base_mesh' in s}
    if len(overrides)>1:raise ValueError('Malhas base locais incompatíveis na mesma placa.')
    if overrides:
        nx,ny=next(iter(overrides))
        if any(type(v) is not int or v<4 or v>24 or v%2 for v in (nx,ny)):raise ValueError('Malha base local inválida.')
    hx=p.B/nx;hy=p.L/ny
    try:grid=_grid(ax,ay,hx,hy)
    except ValueError as exc:return None,[row(s,'NÃO CONFORMADA',str(exc)) for s in specs]
    audit=[];accepted=0
    for s in sorted(specs,key=lambda s:(s.get('location')!='face',s['member'],s['id'])):
        try:
            o=rot@(np.asarray(s['origin_global'],dtype=float)-center)
            n=rot@np.asarray(s['normal_global'],dtype=float)*float(s['side']);mag=np.linalg.norm(n)
            w,l=float(s['strip_width_m']),float(s['strip_length_m'])
            if not np.isfinite(np.r_[o,n,w,l]).all() or min(w,l,mag)<=EPS or abs(abs(float(s['side']))-1)>EPS:raise ValueError('Geometria da faixa inválida.')
            n/=mag
            if min(abs(n))>EPS:raise ValueError('Faixa oblíqua nos eixos locais: não conformada.')
            t=np.array([-n[1],n[0]])
            target=Polygon([o-w/2*t,o+w/2*t,o+l*n+w/2*t,o+l*n-w/2*t]).intersection(base)
            if target.area<=EPS:raise ValueError('Faixa sem área física interior.')
            if target.geom_type!='Polygon' or target.interiors:raise ValueError('Faixa física desconexa ou com abertura.')
            vx,vy=zip(*target.exterior.coords)
            bx=_unique(ax+list(vx));by=_unique(ay+list(vy));extra={}
            if s.get('full_partition'):
                divisions=s.get('trace_refinement_divisions',0)
                depth=float(s.get('trace_refinement_depth_m',0.))
                if type(divisions) is not int or not 0<=divisions<=16 or not isfinite(depth) or depth<0 or (depth and divisions<2):
                    raise ValueError('Refinamento dirigido: divisões/ profundidade inválidas.')
                if divisions:
                    from shapely.geometry import Point
                    width=float(s['original_strip_width_m'])
                    if not isfinite(width) or width<=0:raise ValueError('Largura física inválida.')
                    # Structured meshes propagate the inserted grid lines to
                    # the complete plate. No movement of existing anchors.
                    # Trace samples must be on the physical cut; a shortened
                    # trace remains incomplete in section recovery.
                    samples=[o+u*t for u in np.linspace(-width/2,width/2,divisions+1)]
                    trace=[q for q in samples if base.buffer(EPS).covers(Point(q))]
                    if not trace:raise ValueError('Traço dirigido sem pontos no betão.')
                    if abs(n[0])>1-EPS:by=_unique(by+[float(q[1]) for q in trace])
                    else:bx=_unique(bx+[float(q[0]) for q in trace])
                    if depth:
                        # At most 2*divisions normal intervals; restrict to the
                        # physical bounding box. Additional cells stay bounded.
                        normal_stations=[o+u*n for u in np.linspace(-depth,depth,2*divisions+1)]
                        bounds=base.bounds
                        if abs(n[0])>1-EPS:bx=_unique(bx+[float(q[0]) for q in normal_stations if bounds[0]-EPS<=q[0]<=bounds[2]+EPS])
                        else:by=_unique(by+[float(q[1]) for q in normal_stations if bounds[1]-EPS<=q[1]<=bounds[3]+EPS])
                    extra=dict(trace_refinement_divisions=divisions,trace_refinement_depth_m=depth,trace_points_inserted=len(trace),refinement_scope='Linhas de grelha estruturada propagadas na placa física.')
            if overrides:extra['trace_base_mesh']=[nx,ny]
            candidate=_grid(bx,by,hx,hy)
            ax,ay,grid=bx,by,candidate;accepted+=1
            audit.append({**row(s,'ESTAÇÕES INSERIDAS'), 'target_area_m2':float(target.area),**extra})
        except (ValueError,TypeError,KeyError,ArithmeticError) as exc:audit.append(row(s,'NÃO CONFORMADA',str(exc)))
    return (grid if accepted else None),audit
