"""Geometria desenhável de paredes ortogonais, oblíquas e poligonais.

As paredes 'curvas' são representadas pelos segmentos retos realmente definidos
pelos seus nós (não por uma corda única nem por uma spline inventada). A
espessura é sempre medida na direção perpendicular ao eixo local de cada
segmento. Este módulo é apenas geométrico/gráfico; não calcula resistência.
"""
from __future__ import annotations
from collections import defaultdict
from math import hypot, isfinite


def wall_rectangle(wall):
    """Quatro vértices XY da faixa física centrada no eixo do segmento.

    Aceita WallSegment ou qualquer objeto com x1,y1,x2,y2,thickness.
    """
    x1, y1, x2, y2, t = (float(getattr(wall, k)) for k in
                          ('x1', 'y1', 'x2', 'y2', 'thickness'))
    if not all(isfinite(v) for v in (x1, y1, x2, y2, t)) or t <= 0:
        raise ValueError('Parede: coordenadas ou espessura inválidas.')
    length = hypot(x2-x1, y2-y1)
    if length <= 1.e-9:
        raise ValueError('Parede: segmento nulo.')
    nx, ny = -(y2-y1)*t/(2*length), (x2-x1)*t/(2*length)
    return ((x1+nx,y1+ny), (x2+nx,y2+ny),
            (x2-nx,y2-ny), (x1-nx,y1-ny))


def wall_network_bounds(walls):
    """Limites físicos das faixas, incluindo a espessura oblíqua."""
    corners = [p for w in walls for p in wall_rectangle(w)]
    if not corners:
        raise ValueError('Nenhuma parede definida.')
    return (min(x for x,y in corners), min(y for x,y in corners),
            max(x for x,y in corners), max(y for x,y in corners))


def wall_network_vertices(walls):
    """Agrupa vértices comuns (mesmo quando uma parede foi dividida por ID)."""
    joints = defaultdict(list)
    for wall in walls:
        for x, y in ((wall.x1, wall.y1), (wall.x2, wall.y2)):
            joints[(round(float(x), 7), round(float(y), 7))].append(float(wall.thickness))
    return [(x, y, max(ts)) for (x, y), ts in joints.items() if len(ts) >= 2]


def draw_wall_network(canvas, walls, point, *, fill='#36718b',
                      outline='#1c455c', show_axes=True, show_joints=True):
    """Representação em planta: polígonos na direção real + juntas contínuas.

    `point` converte coordenadas reais XY em píxeis. A continuidade nas
    mudanças de direção é mostrada pelo encontro das faixas, com união visual
    arredondada nos vértices comuns; não suaviza a geometria resistente.
    """
    for w in walls:
        vertices = wall_rectangle(w)
        coords = [v for xy in vertices for v in point(*xy)]
        canvas.create_polygon(*coords, fill=fill, outline='', tags=('wall-footprint',))
    if show_joints:
        # Uma área circular no vértice tapa eventuais fissuras gráficas entre
        # retângulos inclinados. É APENAS representação, não geometria de cálculo.
        for x, y, t in wall_network_vertices(walls):
            cx, cy = point(x, y)
            ex, _ = point(x+t/2, y)
            radius = abs(ex-cx)
            canvas.create_oval(cx-radius, cy-radius, cx+radius, cy+radius,
                               fill=fill, outline='', tags=('wall-joint',))
    if show_axes:
        for w in walls:
            p1, p2 = point(w.x1, w.y1), point(w.x2, w.y2)
            canvas.create_line(*p1, *p2, fill=outline, width=1,
                               dash=(4, 3), tags=('wall-axis',))
