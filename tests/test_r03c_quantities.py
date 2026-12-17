from types import SimpleNamespace
import pytest
from footingsec7.r03c_quantities import measure_plan


def test_registry_quantity_union():
    p=lambda x:dict(x=x,y=0,B=2,L=2,h=.6,angle_deg=0)
    plan=SimpleNamespace(pads={'A':p(0),'B':p(5)},beams=[dict(name='V',start='A',end='B',axis_xy=[[0,0],[5,0]],b=.4,h=.6)])
    r=measure_plan(plan,grade_above_top_m=.4)
    assert r['pad']['concrete_m3']==pytest.approx(4.8)
    assert r['beam']['concrete_m3']==pytest.approx(.72)
    assert r['total']['excavation_m3']==pytest.approx(9.2*1.05)
    assert r['total']['formwork_m2']==pytest.approx((16-2*.4+6)*.6)
    assert r['total']['blinding_m3']==pytest.approx(.46)
    assert r['assumptions']['physical_pads']==2
    plan.beams[0]['axis_xy']=[[0,3],[5,3]]
    with pytest.raises(ValueError,match='misses'):measure_plan(plan,grade_above_top_m=.4)
