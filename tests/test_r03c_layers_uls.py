from math import pi
import numpy as np
import pytest

from footingsec7.r03c_beam_biaxial import bars_at
from footingsec7.r03c_beam_reserve import layer_resistance,reserve
from footingsec7.r03c_section_resistance import Material,resistance


MAT=Material(20,435,33000,200000,2.9)
BAR=100*pi
OUTER=dict(count=3,axis_mm=60,diameter_mm=20,pitch_mm=140,area_mm2=3*BAR)
INNER=dict(OUTER,count=1,axis_mm=160,area_mm2=BAR)
DOUBLE=dict(OUTER,area_mm2=4*BAR,axis_mm=85,layers=[OUTER,INNER])


def test_uls_curve_preserves_layers_and_outer_torsion():
    n,m=layer_resistance(600,.4,OUTER,DOUBLE,MAT,100)
    expected=resistance(600,[60,540,440],[(3*BAR-100)/.4,(3*BAR-100)/.4,BAR/.4],MAT)
    np.testing.assert_array_equal(n,expected[0])
    np.testing.assert_array_equal(m,expected[1])
    row=dict(actions=dict(T=0,N=0,My=60,Vz=10),span_moments=dict(positive=80,negative=0))
    def run(area):
        # t=120 mm and Ak=280 x 480. The inner steel is not on the torsion perimeter.
        row['actions']['T']=area*480*MAT.fyd/1e6
        return reserve([row],(4,.4,.6),DOUBLE,DOUBLE,MAT)
    result=run(100)
    assert result['max_per_horizontal_face_mm2']==pytest.approx(100)
    assert result['largest_shift']['shift_kNm']==pytest.approx(10*.9*.515)
    assert run(3.1*BAR) is None


def test_biaxial_inner_bar_grid_and_side_pitch():
    full=dict(DOUBLE,layers=[OUTER,dict(OUTER,axis_mm=160)],axis_mm=110,area_mm2=6*BAR)
    section=dict(top=DOUBLE,bottom=full)
    cfg=dict(cover_mm=40,stirrup_mm=10)
    side=dict(count=1,diameter_mm=20,area_mm2=BAR,pitch_mm=140,start_axis_mm=160)
    bars=bars_at(400,600,section,side,cfg,120,20)
    assert len(bars)==12
    assert bars[0]==pytest.approx((-140,240,BAR-40))
    assert bars[3]==pytest.approx((0,140,BAR))
    assert bars[7:10]==[(-140,-140,BAR),(0,-140,BAR),(140,-140,BAR)]
    assert bars[-1]==pytest.approx((140,0,BAR-20))
    assert not bars_at(400,600,section,side,cfg,3*BAR,0)
