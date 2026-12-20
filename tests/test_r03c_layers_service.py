import pytest
from footingsec7.r03c_beam_service import screen_service
from footingsec7.r03c_section_resistance import Material

MAT=Material(20,435,33000,200000,2.9)
L=dict(sigma_c_C=18,sigma_c_QP=13.5,sigma_s_C=400,wk_QP=.4)
OUTER=dict(area_mm2=1000,axis_mm=60,diameter_mm=20,pitch_mm=140)
INNER=dict(OUTER,axis_mm=160)
DOUBLE=dict(OUTER,area_mm2=2000,axis_mm=110,layers=[OUTER,INNER])


def run(n,m,top=DOUBLE,bottom=DOUBLE):
    rows=[dict(mesh='m',kind=k,actions=dict(N=n,My=m)) for k in ('ELS_C','ELS_QP')]
    return screen_service(rows,(4,.4,.6),dict(top=top,bottom=bottom),MAT,L,['m'])['checks']


def test_double_uniform_tension_and_crack_estimate():
    c=run(400,0)
    assert c['top_sigma_s_C']['value']==pytest.approx(100)
    assert c['bottom_wk_QP']['value']==pytest.approx((3.4*50+.8*.425*20*400*200/1000)*100/200000)
    assert c['top_wk_QP']['method']=='two_rows_outer_steel_no_tension_stiffening'


def test_double_tension_gradient_real_axes_and_face_stress():
    # Entire section in tension, exact steel-only equilibrium.
    c=run(400,20)
    inertia=2*1000*(240**2+140**2)
    assert c['top_sigma_s_C']['value']==pytest.approx(100+20e6*240/inertia)
    assert c['bottom_sigma_s_C']['value']==pytest.approx(100-20e6*140/inertia)


def test_one_double_face_mirror_and_invalid_layers():
    a=run(0,90,DOUBLE,OUTER)
    b=run(0,-90,OUTER,DOUBLE)
    for k in L:
        assert a['top_'+k]['value']==pytest.approx(b['bottom_'+k]['value'])
        assert a['bottom_'+k]['value']==pytest.approx(b['top_'+k]['value'])
    assert a['top_wk_QP']['value']>0 and a['bottom_wk_QP']['value']==0
    with pytest.raises(ValueError):
        run(0,10,dict(DOUBLE,layers=[INNER,OUTER]))
