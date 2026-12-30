"""Flag lateral returns at rectangular beam interfaces without changing stiffness."""
import numpy as np
import shapely as s
from shapely.geometry import LineString, Point


def face_extent(beam, end, *, tol=1e-7):
    """Report the projected coverage of the straight face at the beam axis.

    A corner hit or a split/overlapping line is deliberately left for review.
    Width is a geometric observation only, never a resistance multiplier.
    """
    pts = np.asarray(beam['face_xy'], float)
    width = float(beam['b'])
    if (end not in (0, 1) or pts.shape != (2, 2) or not np.isfinite(pts).all()
            or not np.isfinite(width) or not 0 < tol < width):
        raise ValueError('Invalid face geometry')
    axis = pts[1] - pts[0]
    length = np.linalg.norm(axis)
    if length <= tol:
        raise ValueError('Invalid clear span')
    axis /= length
    transverse = np.array([-axis[1], axis[0]])
    item = beam['interface'][end]
    edge = s.from_wkt(item['geometry_wkt'])
    if (edge is None or edge.is_empty or not edge.is_valid or edge.has_z
            or edge.geom_type not in ('LineString', 'MultiLineString')
            or not np.isfinite(edge.length) or edge.length <= tol
            or not np.isclose(edge.length, item['edge_length_m'], atol=tol, rtol=0)):
        raise ValueError('Inconsistent contact edge')
    point = Point(pts[end])
    segments = [LineString([a, b]) for part in s.get_parts(edge)
                for a, b in zip(part.coords, list(part.coords)[1:])
                if np.linalg.norm(np.subtract(a, b)) > tol]
    hits = [line for line in segments if line.distance(point) <= tol]
    result = dict(edge_m=edge.length, review=True, design_eligible=False)
    if len(hits) != 1 or not edge.is_simple:
        return dict(result, reason='ambiguous_axis')
    face = hits[0]
    limits = (np.asarray(face.coords) - pts[end]) @ transverse
    coverage = max(0., min(width/2, max(limits)) - max(-width/2, min(limits)))
    other = max(0., edge.length - face.length)
    result.update(face_m=face.length, projected_m=coverage, other_m=other,
                  review=bool(other > tol or coverage < width - tol))
    return result
