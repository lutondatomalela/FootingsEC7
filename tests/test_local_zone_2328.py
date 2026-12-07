import numpy as np
import pytest
from shapely.geometry import Polygon, LineString
from footingsec7.oblique_strip_mesh import constrained_quads

def test_refine_2d_neighbourhood_preserves_area_and_cut():
    p=Polygon([(-2,-1),(2,-1),(2,1.1),(-2,.9)])
    c=LineString([(-2,-.4),(2,.4)])
    t=np.array([1.,.2]);t/=np.linalg.norm(t);n=np.array([-t[1],t[0]])
    points=[tuple(u*t) for u in np.linspace(-.2,.2,5)]
    args=(p,[c],[(0.,.6)],.35)
    a=constrained_quads(*args,trace_points=points)
    b=constrained_quads(*args,trace_points=points,refinement_zones=[((0.,0.),tuple(n),.4,.2,4)])
    assert sum(b[2].values())==pytest.approx(p.area)
    assert len(b[1])>len(a[1])
    assert all(any(np.linalg.norm(np.asarray(q)-s)<1e-8 for q in b[0]) for s in points)
    # Interior points on either side of the cut, not only along it.
    dist=np.array(b[0])@n
    assert any((dist>.01)&(dist<.11)) and any((dist<-.01)&(dist>-.11))

@pytest.mark.parametrize('bad',[((0.,0.),(0.,2.),.4,.2,4),((0.,0.),(0.,1.),.4,0.,4),((0.,0.),(0.,1.),.4,.2,1)])
def test_invalid_zone_rejected(bad):
    with pytest.raises(Exception):constrained_quads(Polygon([(-2,-1),(2,-1),(2,1),(-2,1)]),[LineString([(-2,0),(2,0)])],[],.4,refinement_zones=[bad])
