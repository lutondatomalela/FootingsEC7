import pytest
from footingsec7.console_stm import screen_console
from footingsec7.data import Materials


def test_console_wrench_and_node_equilibrium():
    r=screen_console(V_kN=100.,M_kNm=25.,projection_m=.5,d_mm=400.,As_mm2=500.,materials=Materials(),nonnegative_pressure=True)
    assert r['tie_kN']==pytest.approx(25/.36)
    assert r['strut_kN']==pytest.approx((100**2+(25/.36)**2)**.5)
    assert r['max_node_residual_kN']<1e-10
    assert abs(r['moment_residual_kNm'])<1e-10
    assert r['status'].startswith('TIRANTE') and r['pending']


def test_console_refuses_reversal_and_missing_centroid():
    opts=dict(V_kN=100.,M_kNm=25.,projection_m=.5,d_mm=400.,As_mm2=50.,materials=Materials(),nonnegative_pressure=True)
    assert screen_console(**opts)['status']=='CANDIDATO DESFAVORÁVEL'
    assert screen_console(**{**opts,'nonnegative_pressure':False})['status']=='POR VERIFICAR'
    assert screen_console(**{**opts,'V_kN':-1.})['status']=='POR VERIFICAR'
    assert screen_console(**{**opts,'M_kNm':51.})['status']=='POR VERIFICAR'
