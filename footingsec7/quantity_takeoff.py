"""Net quantity takeoff for vertical prisms with a common top datum (SI).

Physical footprints only, not design subdivisions or FE cells. Pads take
precedence over beams at each occupied elevation; earthworks and blinding
are allocated to the deepest base, pads taking precedence in ties.
No structural resistance or excavation stability is assessed here.
"""
from dataclasses import dataclass
from math import isfinite
from shapely.geometry import Polygon, MultiPolygon, GeometryCollection
from shapely import union_all, intersection

# 10 nm: removes floating-point cracks at coincident rotated edges.
GRID_M = 1e-8


@dataclass(frozen=True)
class Prism:
    name: str
    kind: str  # pad or beam
    footprint: Polygon | MultiPolygon
    depth_m: float


def _union(parts):
    return union_all(parts, grid_size=GRID_M) if parts else GeometryCollection()


def _positive(value, label, zero=False):
    if (isinstance(value, bool) or not isinstance(value, (int, float))
            or not isfinite(value) or value < 0 or (not zero and value == 0)):
        raise ValueError(f'{label}: invalid dimension in metres')
    return float(value)


def measure(prisms, *, grade_above_top_m, blinding_m=.05):
    """Return net category totals; zero working space, vertical excavation.

    All tops must coincide by caller contract. Depth is measured downwards
    from the common top. Grade above top is explicit (0 for pre-excavation).
    Formwork counts exposed vertical faces, including steps and hole walls;
    it excludes horizontal faces. Concrete is partitioned at each depth.
    Blinding is measured once under the deepest base at each plan position;
    no horizontal overhang. No side-specific construction method inferred.
    """
    grade = _positive(grade_above_top_m, 'grade', zero=True)
    t = _positive(blinding_m, 'blinding', zero=True)
    items = tuple(prisms)
    if not items or len({p.name for p in items}) != len(items):
        raise ValueError('Empty or duplicate physical prism identifiers')
    for p in items:
        if not isinstance(p.name, str) or not p.name.strip() or p.kind not in ('pad', 'beam'):
            raise ValueError('Invalid prism identifier or category')
        _positive(p.depth_m, p.name)
        g = p.footprint
        if (not isinstance(g, (Polygon, MultiPolygon)) or g.has_z or g.is_empty
                or not g.is_valid or not isfinite(g.area) or g.area <= 0):
            raise ValueError(f'{p.name}: invalid 2D physical footprint')
    keys = ('concrete_m3', 'formwork_m2', 'excavation_m3', 'blinding_m3', 'base_area_m2')
    out = {k: dict.fromkeys(keys, 0.) for k in ('pad', 'beam')}
    depths = sorted({0., *(p.depth_m for p in items)})
    for lo, hi in zip(depths, depths[1:]):
        active = [p for p in items if p.depth_m >= hi]
        pad = _union([p.footprint for p in active if p.kind == 'pad'])
        occupied = _union([p.footprint for p in active])
        dz = hi - lo
        boundary = occupied.boundary
        # Attribute coincident boundary lines to pads once. The intersection
        # may contain points: only its length contributes to vertical faces.
        pad_side = intersection(boundary, pad.boundary, grid_size=GRID_M).length if not pad.is_empty else 0.
        for k, area, side in [('pad', pad.area, pad_side),
                              ('beam', max(0., occupied.area - pad.area), max(0., boundary.length - pad_side))]:
            out[k]['concrete_m3'] += area * dz
            out[k]['formwork_m2'] += side * dz
    covered = GeometryCollection()
    covered_parts = []
    for depth in reversed(depths[1:]):
        for kind in ('pad', 'beam'):
            covered_parts.extend(p.footprint for p in items if p.depth_m == depth and p.kind == kind)
            new = _union(covered_parts)
            area = max(0., new.area - covered.area)
            out[kind]['base_area_m2'] += area
            out[kind]['blinding_m3'] += area * t
            out[kind]['excavation_m3'] += area * (grade + depth + t)
            covered = new
    total = {k: sum(row[k] for row in out.values()) for k in keys}
    # Independent identity for the common-top geometric model.
    expected = total['concrete_m3'] + covered.area * (grade + t)
    volume_tolerance = max(1e-8, 4 * GRID_M * sum(p.footprint.length * (p.depth_m + grade + t) for p in items))
    if abs(total['excavation_m3'] - expected) > volume_tolerance:
        raise ArithmeticError('Volume conservation failed')
    return {**out, 'total': total, 'assumptions': {
        'common_top': True, 'grade_above_top_m': grade, 'blinding_m': t,
        'working_space_m': 0., 'vertical_excavation': True, 'precision_grid_m': GRID_M,
        'structural_design_eligible': False}}
