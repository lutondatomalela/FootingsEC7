from math import isclose
import pytest
from shapely.geometry import box, Polygon
from shapely.affinity import rotate
from footingsec7.quantity_takeoff import Prism, measure


def p(name, kind, xy, h):
    return Prism(name, kind, box(*xy), h)


def test_isolated():
    r = measure([p('P','pad',(0,0,2,3),.6)], grade_above_top_m=.4)
    assert r['pad'] == pytest.approx(dict(concrete_m3=3.6, formwork_m2=6,
        excavation_m3=6.3, blinding_m3=.3, base_area_m2=6))
    assert not r['assumptions']['structural_design_eligible']


def test_overlapping_beam():
    r = measure([p('P','pad',(0,0,2,2),.6),p('B','beam',(1,0,4,1),.6)], grade_above_top_m=0)
    assert r['pad']['concrete_m3'] == pytest.approx(2.4)
    assert r['beam']['concrete_m3'] == pytest.approx(1.2)
    assert r['total']['formwork_m2'] == pytest.approx(12*.6)
    assert r['total']['blinding_m3'] == pytest.approx(.3)


def test_step_and_deep_beam():
    r = measure([p('P','pad',(0,0,2,2),.6),p('B','beam',(1,0,4,1),.9)], grade_above_top_m=0)
    assert r['total']['concrete_m3'] == pytest.approx(6*.6+3*.3)
    assert r['total']['formwork_m2'] == pytest.approx(12*.6+8*.3)
    assert r['beam']['base_area_m2'] == pytest.approx(3)
    assert r['total']['excavation_m3'] == pytest.approx(4.8)


def test_monolithic_subdivision_and_rotation():
    a = p('A','pad',(0,0,4,2),.85)
    b = [p('L','pad',(0,0,2,2),.85),p('R','pad',(2,0,4,2),.85)]
    r = measure([a],grade_above_top_m=.2)['total']
    assert measure(b,grade_above_top_m=.2)['total'] == pytest.approx(r)
    rotated = [Prism(i.name,i.kind,rotate(i.footprint,37,origin=(0,0)),i.depth_m) for i in b]
    assert measure(rotated,grade_above_top_m=.2)['total'] == pytest.approx(r)


def test_hole():
    g = Polygon([(0,0),(4,0),(4,4),(0,4)], holes=[[(1,1),(3,1),(3,3),(1,3)]])
    r = measure([Prism('P','pad',g,.5)],grade_above_top_m=0)['total']
    assert r['concrete_m3'] == pytest.approx(6)
    assert r['formwork_m2'] == pytest.approx(12)


@pytest.mark.parametrize('bad', [0,-1,float('nan'),float('inf'),True])
def test_invalid_depth(bad):
    with pytest.raises(ValueError):
        measure([p('P','pad',(0,0,2,2),bad)],grade_above_top_m=0)


def test_duplicate_and_invalid_grade():
    a = p('P','pad',(0,0,2,2),.6)
    with pytest.raises(ValueError): measure([a,a],grade_above_top_m=0)
    with pytest.raises(ValueError): measure([a],grade_above_top_m=-.1)


@pytest.mark.parametrize('angle', [13,37,89,90,17,45,79,123,180,-17,.1,62.12])
def test_rotated_overlap_category_invariance(angle):
    a = [p('P','pad',(0,0,2,2),.6),p('B','beam',(1,0,4,1),.6)]
    b = [Prism(i.name,i.kind,rotate(i.footprint,angle,origin=(0,0)),i.depth_m) for i in a]
    base = measure(a,grade_above_top_m=.2)
    actual = measure(b,grade_above_top_m=.2)
    for kind in ('pad','beam','total'):
        assert actual[kind] == pytest.approx(base[kind],abs=1e-6)
