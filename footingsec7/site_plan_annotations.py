"""Visual-only classification of unknown point supports on foundation plans.

A nodal reaction or a `Pinned` attribute does NOT prove the existence of a
column: the structural model may export one node per portion of a wall.
This module deliberately never changes the FEM, input forces, or registry.
"""
from __future__ import annotations

from math import hypot
from typing import Mapping, Sequence


WALL_KINDS = frozenset({"strip", "core"})


def _node_ids(value):
    if not isinstance(value, (list, tuple)):
        return ()
    return tuple(str(v) for v in value if v is not None)


def declared_support_node_ids(registry: Sequence[Mapping]) -> set[str]:
    """All IDs explicitly attached to a footing, not just its current box.

    It is unsafe to label a node from a different footing as a new column
    merely because both footprints touch or overlap in the plan view.
    """
    result: set[str] = set()
    for entry in registry:
        result.update(_node_ids(entry.get('nodes')))
        for route in entry.get('linear_paths') or ():
            if isinstance(route, Mapping):
                result.update(_node_ids(route.get('nodes')))
        ext = entry.get('extended') or {}
        if isinstance(ext, Mapping):
            for wall in ext.get('walls') or ():
                if isinstance(wall, Mapping) and wall.get('source_id') is not None:
                    result.add(str(wall['source_id']))
            for support in ext.get('supports') or ():
                if isinstance(support, Mapping) and support.get('node') is not None:
                    result.add(str(support['node']))
    return result


def declared_wall_axes(registry: Sequence[Mapping], coords: Mapping):
    """Original wall axis segments in global XY, built from saved polylines.

    Do not use an imaginary line through unordered foundation node lists.
    The original axis is the reference for imported nodes; a subsequently
    applied physical wall offset must not change those source coordinates.
    """
    result = []
    for entry in registry:
        if str(entry.get('kind')) not in WALL_KINDS:
            continue
        for route in entry.get('linear_paths') or ():
            if not isinstance(route, Mapping):
                continue
            keys = _node_ids(route.get('nodes'))
            if len(keys) < 2:
                continue
            pairs = list(zip(keys, keys[1:]))
            if route.get('closed') and len(keys) > 2:
                pairs.append((keys[-1], keys[0]))
            for a,b in pairs:
                aa,bb=coords.get(a),coords.get(b)
                if not isinstance(aa, Mapping) or not isinstance(bb, Mapping):
                    continue
                try:
                    x1,y1,x2,y2=(float(aa['x']),float(aa['y']),
                                  float(bb['x']),float(bb['y']))
                except (KeyError,ValueError,TypeError):
                    continue
                if hypot(x2-x1,y2-y1)>1.e-6:
                    result.append((x1,y1,x2,y2))
    return result


def _on_segment(x: float, y: float, seg, tolerance_m: float) -> bool:
    x1,y1,x2,y2=seg
    dx,dy=x2-x1,y2-y1
    length_sq=dx*dx+dy*dy
    if length_sq<=1.e-12:
        return False
    t=max(0.,min(1.,((x-x1)*dx+(y-y1)*dy)/length_sq))
    return hypot(x-(x1+t*dx), y-(y1+t*dy))<=tolerance_m


def unknown_point_support_nodes(
    entry: Mapping, registry: Sequence[Mapping], coords: Mapping,
    nodal_ids: set[str], *, linear_ids: set[str] | None = None,
    axis_tolerance_m: float = 0.025,
):
    """Unknown *independent* point supports inside a footing rectangle.

    Source wall nodes, nodes on any saved wall axis, and nodes already
    assigned in the project are not columns merely because they are Pinned.
    Geometric tests are for the graphic warning ONLY; analysis must still
    validate the provenance of nodal versus line loads independently.
    """
    if str(entry.get('kind')) not in {'strip','core','combined'}:
        return ()
    ext=entry.get('extended') or {}
    if not isinstance(ext,Mapping) or ext.get('supports'):
        return ()
    try:
        b,l=float(ext.get('B',0.)),float(ext.get('L',0.))
    except (ValueError,TypeError):
        return ()
    if b<=0. or l<=0.:
        return ()
    located=[coords.get(str(n)) for n in entry.get('nodes') or ()]
    if not located or any(not isinstance(p,Mapping) for p in located):
        return ()
    try:
        x0=sum(float(p['x']) for p in located)/len(located)
        y0=sum(float(p['y']) for p in located)/len(located)
    except (KeyError,TypeError,ValueError,ZeroDivisionError):
        return ()
    used=declared_support_node_ids(registry)
    wall_axes=declared_wall_axes(registry,coords)
    linear_ids=linear_ids or set()
    result=[]
    for node in sorted(nodal_ids):
        if node in used or node in linear_ids:
            continue
        p=coords.get(node)
        if not isinstance(p,Mapping) or str(p.get('support','')).casefold()!='pinned':
            continue
        try:
            x,y=float(p['x']),float(p['y'])
        except (KeyError,ValueError,TypeError):
            continue
        if abs(x-x0)>b/2+1.e-6 or abs(y-y0)>l/2+1.e-6:
            continue
        if any(_on_segment(x,y,segment,axis_tolerance_m) for segment in wall_axes):
            continue
        result.append(node)
    return tuple(result)
