"""Referencial gráfico auditável das fundações (v1.87.2).

Não modifica as reacções, as coordenadas importadas, os dados do cadastro,
nem a geometria utilizada pelo motor estrutural. Evita que a planta utilize
uma origem distinta da empregue na criação das polilinhas reais.
"""
from __future__ import annotations
from math import isfinite, hypot
from typing import Mapping


def mapped_path_nodes(entry: Mapping) -> tuple[str, ...]:
    seen = dict.fromkeys(str(n) for path in entry.get('linear_paths', ())
                         for n in path.get('nodes', ()))
    return tuple(seen)


def _xy(coords: Mapping, node: str):
    row = coords.get(str(node))
    if row is None:
        return None
    try:
        x, y = float(row['x']), float(row['y'])
    except (TypeError, ValueError, KeyError):
        return None
    return (x, y) if isfinite(x) and isfinite(y) else None


def plan_origin(entry: Mapping, coords: Mapping) -> tuple[float, float]:
    """Origem local do cadastro, com prioridade à importação física.

    Os troços de parede importados são guardados relativos ao centro da caixa
    dos IDs da polilinha (linear_actions_workflow.make_tributary_walls), que
    pode diferir da média dos IDs ou da implantação opcional de uma corrida.
    """
    frame=entry.get("extended",{}).get("frame",{})
    if frame:return float(frame["origin_x"]),float(frame["origin_y"])
    paths = mapped_path_nodes(entry)
    if paths and entry.get('extended', {}).get('walls'):
        points = [_xy(coords, n) for n in paths]
        if points and all(p is not None for p in points):
            return ((min(p[0] for p in points)+max(p[0] for p in points))/2.,
                    (min(p[1] for p in points)+max(p[1] for p in points))/2.)
    supports = entry.get('extended', {}).get('supports', ())
    anchors = []
    for s in supports:
        p = _xy(coords, str(s.get('node','')))
        if p is not None:
            anchors.append((p[0]-float(s.get('x',0.)),p[1]-float(s.get('y',0.))))
    if anchors and max(hypot(x-anchors[0][0],y-anchors[0][1]) for x,y in anchors) <= .02:
        return (sum(x for x,y in anchors)/len(anchors),
                sum(y for x,y in anchors)/len(anchors))
    points = [_xy(coords,n) for n in entry.get('nodes', ())]
    points = [p for p in points if p is not None]
    if points:
        return (sum(p[0] for p in points)/len(points),
                sum(p[1] for p in points)/len(points))
    return (0., 0.)


def plan_point(entry: Mapping, coords: Mapping, x: float, y: float) -> tuple[float,float]:
    """Converte XY local ao global sem rodar troços importados no sistema global.

    Uma implantação de corrida foi gerada por PCA antes de importar paredes;
    se depois forem importadas polilinhas, estas definem o referencial global
    de XY local e têm precedência sobre a implantação anterior só na vista.
    """
    frame=entry.get('extended',{}).get('frame',{})
    if frame:
        from math import radians,cos,sin
        t=radians(float(frame['angle_deg']));c,s=cos(t),sin(t)
        return (float(frame['origin_x'])+c*x-s*y,float(frame['origin_y'])+s*x+c*y)
    placement = entry.get('placement')
    mapped = bool(mapped_path_nodes(entry) and entry.get('extended',{}).get('walls'))
    if entry.get('kind') == 'strip' and placement and not mapped:
        from .geometry import strip_to_global
        return strip_to_global(placement,float(x),float(y))
    ox,oy = plan_origin(entry,coords)
    return (ox+float(x),oy+float(y))


def preview_source_points(entry: Mapping, coords: Mapping) -> tuple[tuple[str,float,float],...]:
    """Nós importados no referencial local do editor de geometria."""
    paths = mapped_path_nodes(entry)
    ids = paths or tuple(str(n) for n in entry.get('nodes', ()))
    origin = plan_origin(entry,coords)
    placement = entry.get('placement') if entry.get('kind') == 'strip' and not paths else None
    rows=[]
    for n in ids:
        xy = _xy(coords,n)
        if xy is None:continue
        frame=entry.get('extended',{}).get('frame',{})
        if frame:
            from math import radians,cos,sin
            t=radians(float(frame['angle_deg']));c,s=cos(t),sin(t)
            dx,dy=xy[0]-origin[0],xy[1]-origin[1]
            x,y=c*dx+s*dy,-s*dx+c*dy
        elif placement:
            dx,dy=xy[0]-placement['origin_x'],xy[1]-placement['origin_y']
            x=dx*placement['axis_x_x']+dy*placement['axis_x_y']
            y=dx*placement['axis_y_x']+dy*placement['axis_y_y']
        else:
            x,y=xy[0]-origin[0],xy[1]-origin[1]
        rows.append((n,x,y))
    return tuple(rows)


def distance_to_wall_axis(x: float,y: float,walls) -> float:
    """Distância ao troço físico mais próximo (inclui extremidades)."""
    best = float('inf')
    for wall in walls:
        ax,ay,bx,by=(float(getattr(wall,k)) for k in ('x1','y1','x2','y2'))
        vx,vy=bx-ax,by-ay
        norm=vx*vx+vy*vy
        if norm<1e-12:continue
        t=max(0.,min(1.,((x-ax)*vx+(y-ay)*vy)/norm))
        best=min(best,hypot(x-ax-t*vx,y-ay-t*vy))
    return best


def _nearest_on_wall(x: float,y: float,wall):
    ax,ay,bx,by=(float(getattr(wall,k)) for k in ('x1','y1','x2','y2'))
    vx,vy=bx-ax,by-ay
    denom=vx*vx+vy*vy
    if denom<=1e-12:return None
    t=max(0.,min(1.,((x-ax)*vx+(y-ay)*vy)/denom))
    return (ax+t*vx,ay+t*vy)


def uniform_wall_axis_shift(entry: Mapping, coords: Mapping, walls, *, tolerance_m=.02):
    """Detecta deslocação global CONSTANTE entre traçados guardados e nós fonte.

    Retorna o vector da PAREDE para os NÓS (nó - parede), apenas para
    AUDITORIA. Nunca pode ser usado para recentrar a parede no desenho:
    as excentricidades físicas são conservadas. Não infere deslocamentos
    locais não uniformes nem casos com menos de dois IDs.
    """
    sources={n:(x,y) for n,x,y in preview_source_points(entry,coords)}
    shifts=[]
    for node,xy in sources.items():
        candidates=[]
        for wall in walls:
            if str(getattr(wall,'source_id',''))!=node:continue
            p=_nearest_on_wall(xy[0],xy[1],wall)
            if p is not None:
                candidates.append((hypot(xy[0]-p[0],xy[1]-p[1]),
                                   xy[0]-p[0],xy[1]-p[1]))
        if candidates:
            _,dx,dy=min(candidates)
            shifts.append((dx,dy))
    if len(shifts)<2:return None
    dx=sum(x for x,y in shifts)/len(shifts)
    dy=sum(y for x,y in shifts)/len(shifts)
    if hypot(dx,dy)<=.025 or hypot(dx,dy)>1. or any(
            hypot(x-dx,y-dy)>tolerance_m for x,y in shifts):
        return None
    return (dx,dy)


def physical_wall_eccentricity(entry: Mapping, coords: Mapping, walls, *, tolerance_m: float = .02):
    """Audita deslocação física do eixo da parede em relação aos nós fonte.

    A linha guardada é sempre a geometria física. Um ``source_id`` identifica
    a reacção importada, mas NÃO prova que os momentos estejam referidos ao
    nó, à parede ou a outro eixo. Esse referencial requer confirmação separada.

    ``dx_m`` e ``dy_m`` seguem o sentido nó -> parede, em eixos locais.
    A confirmação é persistida no cadastro e tem de coincidir com a geometria.
    """
    delta = uniform_wall_axis_shift(entry, coords, walls, tolerance_m=tolerance_m)
    meta = entry.get('wall_axis_eccentricity') or {}
    if not isinstance(meta, Mapping):
        meta = {}
    reported = bool(meta.get('confirmed'))
    if delta is None:
        if reported:
            return {'status':'stale','confirmed':False,'dx_m':None,'dy_m':None,
                    'message':'Confirmação anterior não corresponde a uma excentricidade uniforme verificável.'}
        return None
    dx,dy=-delta[0],-delta[1]
    same = False
    if reported:
        try:
            ex,ey=float(meta['dx_m']),float(meta['dy_m'])
            same=(isfinite(ex) and isfinite(ey) and hypot(dx-ex,dy-ey)<=tolerance_m)
        except (KeyError,ValueError,TypeError):
            same=False
    sources={n:(x,y) for n,x,y in preview_source_points(entry,coords)}
    connector=None
    for node,xy in sources.items():
        eligible=[w for w in walls if str(getattr(w,'source_id',''))==node]
        options=[_nearest_on_wall(xy[0],xy[1],w) for w in eligible]
        options=[p for p in options if p is not None]
        if options:
            target=min(options,key=lambda p:hypot(xy[0]-p[0],xy[1]-p[1]))
            connector=(xy,target,node)
            break
    return {'status':('confirmed' if same else 'stale' if reported else 'unconfirmed'),
            'confirmed':same,'dx_m':dx,'dy_m':dy,'distance_m':hypot(dx,dy),
            'connector':connector,
            'source_reference':str(meta.get('actions_reference','unverified')),
            'message':('Excentricidade física confirmada' if same else
                       'Confirmação anterior desactualizada' if reported else
                       'Excentricidade física sem confirmação no cadastro')}


def order_plan_layers(canvas):
    """Explicit visual stacking, independent of registry order; no model changes."""
    for tag in ('network-beam-footprint','network-beam-axis','network-beam-anchor',
                'foundation-outline','wall-footprint','wall-joint','wall-axis',
                'column-footprint','column-undefined','physical-wall-eccentricity',
                'support-origin-mismatch','beam-label','foundation-label',
                'column-undefined-label','physical-wall-eccentricity-label',
                'stale-wall-eccentricity-label','wall-origin-mismatch'):
        canvas.tag_raise(tag)
