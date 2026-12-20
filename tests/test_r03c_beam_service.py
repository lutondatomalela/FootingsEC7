import pytest
from footingsec7.r03c_beam_service import screen_service
from footingsec7.r03c_section_resistance import Material

MAT=Material(20,435,33000,200000,2.9)
L=dict(sigma_c_C=18,sigma_c_QP=13.5,sigma_s_C=400,wk_QP=.4)
BAR=dict(area_mm2=1000,axis_mm=60,diameter_mm=20,pitch_mm=140)
SECTION=dict(top=BAR,bottom=BAR)


def run(n,m,limits=L,meshes=('m',),width=.4):
    rows=[dict(mesh='m',kind=k,actions=dict(N=n,My=m)) for k in ('ELS_C','ELS_QP')]
    return screen_service(rows,(4,width,.6),SECTION,MAT,limits,meshes)


def test_uniform_tension():
    c=run(200,0)['checks']
    assert c['top_sigma_s_C']['value']==pytest.approx(100)
    assert c['bottom_wk_QP']['value']==pytest.approx(c['top_wk_QP']['value'])
    assert c['bottom_wk_QP']['value']>0
    assert c['bottom_sigma_c_C']['value']==0
    assert run(200,0,dict(L,wk_QP=.001))['status']=='limit_exceeded'


def test_uniform_compression():
    c=run(-600,0)['checks']
    expected=600000*MAT.E/(MAT.E*(400*600-2000)+MAT.Es*2000)
    assert c['top_sigma_c_C']['value']==pytest.approx(expected)
    assert c['bottom_wk_QP']['value']==0
    assert c['top_sigma_s_C']['value']==0


def test_reversal_and_limits():
    a,b=run(0,90)['checks'],run(0,-90)['checks']
    for k in L:
        assert a['top_'+k]['value']==pytest.approx(b['bottom_'+k]['value'])
    assert a['top_wk_QP']['value']>0 and a['bottom_wk_QP']['value']==0
    assert a['bottom_sigma_c_C']['value']>0 and a['top_sigma_c_C']['value']==0
    assert run(0,0,meshes=('m','n'))['status']=='not_assessed'
    with pytest.raises(ValueError):
        run(0,10,dict(L,wk_QP=0))
