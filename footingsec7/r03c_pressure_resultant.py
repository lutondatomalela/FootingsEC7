"""Diagnostic contact resultant for one full, rectangular, compressive T3 field."""
import numpy as np
import shapely as s
from .r03c_pressure_extent import pressure_extent


def rectangular_resultant(field, reaction_kN, reference_kPa):
    """B along local x. Eccentricities from normal contact only, not a GEO check."""
    pad = field['pad']
    xy = np.asarray(field['xy'], float)
    tri = np.asarray(field['tri'])
    q = np.asarray(field['q'], float)
    extent = pressure_extent(xy, tri, q, reference_kPa)
    B, L = pad['B'], pad['L']
    if (not np.isfinite([B,L,pad['angle_deg'],reaction_kN]).all()
            or min(B,L,reaction_kN)<=0 or q.min()<0):
        raise ValueError('Expected positive reaction and full compression')
    theta = np.deg2rad(pad['angle_deg'])
    co, si = np.cos(theta), np.sin(theta)
    local = (xy-[pad['x'],pad['y']]) @ [[co,-si],[si,co]]
    if not np.isfinite(local).all():
        raise ValueError('Invalid centre')
    pts = local[tri]
    pieces = s.polygons(pts)
    rect = s.box(-B/2,-L/2,B/2,L/2)
    tol = 1.e-7*B*L
    if (abs(extent['area_m2']-B*L)>tol or
            rect.symmetric_difference(s.union_all(pieces)).area>tol):
        raise ValueError('Mesh does not cover rectangle exactly once')
    # Integral of N_i*N_j over T3 equals A*(1+delta_ij)/12.
    nodal = q[tri]
    weights = s.area(pieces)[:,None]*(nodal+nodal.sum(axis=1,keepdims=True))/12
    V = float(weights.sum())
    if not np.isclose(V,reaction_kN,rtol=1.e-7,atol=1.e-6):
        raise ValueError('Reaction mismatch')
    ex,ey = (weights[:,:,None]*pts).sum(axis=(0,1))/V
    effective = (B-2*abs(ex))*(L-2*abs(ey))
    if effective<=0:
        raise ValueError('No effective area')
    return dict(**extent, V_kN=V, eB_m=float(ex), eL_m=float(ey),
                effective_m2=float(effective),mean_kPa=V/(B*L),
                effective_kPa=float(V/effective),peak_kPa=float(q[tri].max()),
                reference_kPa=reference_kPa, geo_status='not_verified')
