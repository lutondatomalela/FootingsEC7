"""Simultaneous vertical differences at support axes, SI coordinates."""
import numpy as np
from .r03c_geometry import Transfer


def differentials(result, beams, mesh_label):
    """Report signed settlements, not an angular distortion acceptance check."""
    transfer = Transfer(result['mesh'])
    cases = result['variants']
    u = np.asarray(result['u'], float)
    if u.shape != (len(cases), 6 * transfer.N) or not np.isfinite(u).all():
        raise ValueError('Invalid displacement history')
    ids = [(v['case'], v['tag']) for v in cases if v['kind'] == 'ELS_QP']
    if not ids or len(ids) != len(set(ids)):
        raise ValueError('Missing or ambiguous QP variants')
    z = u[[v['kind'] == 'ELS_QP' for v in cases], 2::6]
    records = {}
    for beam in beams:
        name = beam['name']
        points = np.asarray(beam['axis_xy'], float)
        if name in records or points.shape != (2, 2) or not np.isfinite(points).all():
            raise ValueError('Invalid beam axes')
        length = float(np.linalg.norm(points[1]-points[0]))
        if length <= 1e-8:
            raise ValueError('Coincident support axes')
        def settlement(pt):
            nodes, weights = transfer.weights(pt)
            return -1000*(z[:, nodes] @ weights)
        start, end = map(settlement, points)
        records[name] = [
            dict(mesh=mesh_label, beam=name, case=case, tag=tag, start_mm=float(a),
                 end_mm=float(b), delta_mm=float(b-a), axis_m=length,
                 slope_mm_m=float(abs(b-a)/length))
            for (case, tag), a, b in zip(ids, start, end)
        ]
    return records
