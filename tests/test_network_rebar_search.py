import pytest
from footingsec7.calc import design_flexural_reinforcement, _crack_width
from footingsec7.data import Geometry, Materials
from footingsec7.network_rebar_search import choose_pair


def test_catalogue_search_checks_service_with_actual_layer_depth():
    g=Geometry(h=.5,c_nom=.075);m=Materials(fck=30)
    old=design_flexural_reinforcement(100,g,m,'x')
    assert _crack_width(100,old,g,m,True)['wk_mm']>m.crack_width_limit_mm
    pair=choose_pair([(100,100,100),(80,80,80)],g,m)
    assert pair is not None
    (x,dx),(y,dy)=pair
    assert x.d_mm==pytest.approx(500-75-x.diameter_mm/2)
    assert y.d_mm==pytest.approx(500-75-x.diameter_mm-y.diameter_mm/2)
    for r,d in pair:
        assert d['wk_mm']<=m.crack_width_limit_mm
        assert d['MRd_kNm_m']>=r.MEd_kNm_per_m
        assert d['screen_utilization']<=1
    assert (g.h,g.c_nom,m.fck,m.fyk)==(.5,.075,30,500)


def test_unreachable_service_target_keeps_diagnostic_not_pass():
    g=Geometry(h=.5,c_nom=.075);m=Materials(fck=30,crack_width_limit_mm=.00001)
    pair=choose_pair([(100,100,100),(80,80,80)],g,m)
    assert pair and max(d['screen_utilization'] for _,d in pair)>1


def test_impossible_geometry_does_not_change_dimensions():
    g=Geometry(h=.15,c_nom=.075);m=Materials(fck=30)
    assert choose_pair([(100,100,100),(80,80,80)],g,m) is None
    assert g.h==.15


def test_invalid_moments_rejected():
    with pytest.raises(ValueError):
        choose_pair([(float('nan'),0,0),(0,0,0)],Geometry(),Materials())
