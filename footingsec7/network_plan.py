"""Visualização auditável (não resistente) das vigas em planta.

Os extremos vêm da mesma resolução geométrica que alimenta a análise 3D.
Não modifica o cadastro nem desloca os nós e as reacções importados.
"""
from __future__ import annotations
from dataclasses import dataclass
from math import hypot, isfinite
from typing import Mapping, Sequence


@dataclass(frozen=True)
class BeamGlyph:
    name: str
    foundation_A: str
    foundation_B: str
    anchor_A: tuple[float, float]
    anchor_B: tuple[float, float]
    width_m: float
    corners: tuple[tuple[float, float], ...]


def footprint_of_beam(a: tuple[float, float], b: tuple[float, float], width_m: float):
    """Exact plan-width footprint, independent of screen resolution/zoom."""
    ax, ay = map(float, a)
    bx, by = map(float, b)
    width = float(width_m)
    distance = hypot(bx - ax, by - ay)
    if not all(isfinite(v) for v in (ax, ay, bx, by, width)) or width <= 0 or distance <= 1.e-8:
        raise ValueError('Viga: extremos coincidentes, largura ou coordenadas inválidas.')
    nx = -(by - ay) * width / (2. * distance)
    ny = (bx - ax) * width / (2. * distance)
    return ((ax + nx, ay + ny), (bx + nx, by + ny),
            (bx - nx, by - ny), (ax - nx, ay - ny))


def resolved_beam_glyphs(config: Mapping, registry: Sequence[Mapping], coords: Mapping):
    """Resolve ID / CENTRO / XY with the *real* catalogue validator.

    An invalid joint does not turn into a fictitious centre-to-centre line.
    Callers must display the error instead of silently drawing a fallback.
    """
    from .network_catalog import resolve_network_joint_beams
    rows = resolve_network_joint_beams(config.get('beams', ()), registry, coords,
                                      members=config.get('members', ()))
    points = {str(m['name']): (float(m['x']), float(m['y']))
              for m in config.get('members', ())}
    result = []
    for idx, beam in enumerate(rows):
        a_name, b_name = str(beam['start']), str(beam['end'])
        a = ((float(beam['start_x']), float(beam['start_y']))
             if beam.get('start_x') is not None else points[a_name])
        b = ((float(beam['end_x']), float(beam['end_y']))
             if beam.get('end_x') is not None else points[b_name])
        width = float(beam['b'])
        result.append(BeamGlyph(str(beam.get('name') or f'V{idx + 1}'), a_name, b_name,
                                a, b, width, footprint_of_beam(a, b, width)))
    return result


def closest_wall_axis(x: float, y: float, segments, *, max_distance=0.60):
    """Graphic-only distance to closest physical wall axis.

    Never assign this projection to a structural source node. Reject ambiguous
    junctions and any source more than `max_distance` away.
    """
    options = []
    for w in segments:
        vx, vy = float(w.x2-w.x1), float(w.y2-w.y1)
        length2 = vx*vx+vy*vy
        if length2 <= 1.e-12:
            continue
        t = max(0., min(1., ((x-w.x1)*vx+(y-w.y1)*vy)/length2))
        tx, ty = float(w.x1)+t*vx, float(w.y1)+t*vy
        d = hypot(tx-x, ty-y)
        options.append((d, tx, ty))
    if not options:
        return None
    options.sort()
    best = options[0]
    if best[0] < 0.025 or best[0] > max_distance:
        return None
    if len(options) > 1 and abs(options[1][0]-best[0]) < 1.e-5 and hypot(options[1][1]-best[1],options[1][2]-best[2]) > 0.02:
        return None
    return best


def draw_column_section(canvas, to_screen, x: float, y: float, bx: float, ly: float, shape: str):
    """Draw scaled, known column cross-section at imported physical coordinates.

    Never infer dimension from reaction nodes or re-centre an eccentric column.
    """
    from math import isfinite
    if not all(isfinite(v) for v in (x,y,bx,ly)) or bx <= 0 or ly <= 0:
        return False
    x0,y0=to_screen(x-bx/2.,y-ly/2.)
    x1,y1=to_screen(x+bx/2.,y+ly/2.)
    if str(shape).casefold() in ('circular','circle','redondo'):
        canvas.create_oval(x0,y0,x1,y1,fill='#efdbb5',outline='#a36720',width=2,
                          tags=('column-footprint',))
    else:
        canvas.create_rectangle(x0,y0,x1,y1,fill='#efdbb5',outline='#a36720',width=2,
                                tags=('column-footprint',))
    return True
