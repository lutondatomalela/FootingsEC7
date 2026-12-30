"""Area above a positive pressure threshold in an unfiltered T3 field."""
import numpy as np


def pressure_extent(xy, tri, signed_kpa, threshold):
    """Use signed -kz*w before contact clipping on a single conforming mesh."""
    xy, tri, q = np.asarray(xy, float), np.asarray(tri), np.asarray(signed_kpa, float)
    if (xy.ndim != 2 or xy.shape[1] != 2 or q.shape != (len(xy),)
            or tri.ndim != 2 or tri.shape[1] != 3 or not len(tri)
            or tri.dtype.kind not in 'iu' or tri.min() < 0 or tri.max() >= len(q)
            or not np.isfinite(xy).all() or not np.isfinite(q).all()
            or not np.isfinite(threshold) or threshold <= 0):
        raise ValueError('Invalid pressure field')
    a, b, c = xy[tri].transpose(1, 0, 2)
    area = abs((b[:,0]-a[:,0])*(c[:,1]-a[:,1])-(c[:,0]-a[:,0])*(b[:,1]-a[:,1]))/2
    if np.any(area <= 0) or not np.isfinite(area.sum()):
        raise ValueError('Degenerate mesh')
    lo, mid, hi = np.sort(q[tri], axis=1).T
    # Similar triangles on either side of the linear contour.
    t = threshold
    fraction = (lo > t).astype(float)
    i = (mid <= t) & (t < hi)
    fraction[i] = (hi[i]-t)**2/((hi[i]-lo[i])*(hi[i]-mid[i]))
    i = (lo <= t) & (t < mid)
    fraction[i] = 1-(t-lo[i])**2/((hi[i]-lo[i])*(mid[i]-lo[i]))
    excess = float(area @ fraction)
    return dict(area_m2=float(area.sum()), above_m2=excess,
                above_pct=100*excess/float(area.sum()), design_eligible=False)
