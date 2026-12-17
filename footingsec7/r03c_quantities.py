"""Bridge physical R03C registry to net quantity takeoff (not FE weight).
Beam footprints extend between the declared support axes; intersections and
step surfaces are handled in 3D layers. Design-only subdivisions are excluded.
"""
import numpy as np
from shapely.geometry import box, Polygon
from shapely.affinity import rotate
from .quantity_takeoff import Prism,measure


def pad_shape(p):
    x,y,B,L,a=map(float,(p['x'],p['y'],p['B'],p['L'],p['angle_deg']))
    if not np.isfinite([x,y,B,L,a]).all() or min(B,L)<=0:raise ValueError('Invalid physical plate')
    return rotate(box(x-B/2,y-L/2,x+B/2,y+L/2),a,origin=(x,y))


def beam_shape(b):
    pts=np.asarray(b['axis_xy'],float);w=float(b['b'])
    if pts.shape!=(2,2) or not np.isfinite(np.r_[pts.ravel(),w]).all() or w<=0:raise ValueError('Invalid beam axes/width')
    v=pts[1]-pts[0];L=np.linalg.norm(v)
    if L<=1e-8:raise ValueError('Coincident beam axes')
    t=np.array([-v[1],v[0]])*w/(2*L)
    return Polygon([pts[0]-t,pts[1]-t,pts[1]+t,pts[0]+t])


def measure_plan(plan,*,grade_above_top_m,blinding_m=.05):
    pads={n:pad_shape(p) for n,p in plan.pads.items()};prisms=[Prism(n,'pad',g,float(plan.pads[n]['h'])) for n,g in pads.items()]
    for b in plan.beams:
        if b['start'] not in pads or b['end'] not in pads:raise ValueError('Unknown beam endpoint')
        g=beam_shape(b)
        if not g.intersects(pads[b['start']]) or not g.intersects(pads[b['end']]):raise ValueError('Beam footprint misses support')
        prisms.append(Prism(b['name'],'beam',g,float(b['h'])))
    out=measure(prisms,grade_above_top_m=grade_above_top_m,blinding_m=blinding_m)
    out['assumptions'].update(beam_footprint='axis_to_axis_prism_union',physical_pads=len(pads),physical_beams=len(plan.beams))
    return out
