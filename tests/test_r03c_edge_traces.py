import numpy as np
import pytest
from shapely.geometry import GeometryCollection
from footingsec7.r03c_sections import SectionField,CutOverlapError
from footingsec7.r03c_region_design import check_region,Cut
from test_r03c_region_design import cage,MAT,LIMITS
from test_r03c_study import synthetic_study


def test_two_sided_shared_edge_keeps_both_demands():
    xy=np.array([[-1,0],[0,0],[0,1],[-1,1],[1,0],[1,1]],float)
    fs=[[0,1,2],[0,2,3],[1,4,5],[1,5,2]]
    st=np.zeros((3,4,3,8));st[:,:2,:,3]=-100;st[:,2:,:,3]=-200
    f=SectionField(xy,fs,[.6]*4,st,origin=[0,0],angle_deg=0,nominal_h=.6)
    kw=dict(d_region=GeometryCollection(),elu=[1,0,0],outer_depths_mm=[65,65])
    with pytest.raises(CutOverlapError):f.cut('X',0,.1,.9,**kw)
    a=f.cut_traces('X',0,.1,.9,**kw);assert [v[0] for v in a]==[-1e-6,1e-6]
    assert [v[1]['moment'][0,0] for v in a]==pytest.approx([100,200])
    f.local[:,:,6]=100
    q=check_region(f,[Cut(1,'X',0,.1,.9),Cut(2,'Y',.6,-.9,.9)],cage(),['ELU','ELS_C','ELS_QP'],MAT,load_union=GeometryCollection(),fck=30,asw_by_direction={'X':0,'Y':0},limits=LIMITS)
    assert q['two_sided_cuts']==[1] and q['complete_cut_screening']
    assert q['faces']['X inf']['checks']['NM']['trace_offset_m']==1e-6
    checks=q['faces']['X inf']['checks']
    nm=checks['NM']
    assert (nm['station_m'],nm['lo_m'],nm['hi_m'])==(0,.1,.9)
    assert nm['M_before']==pytest.approx(200)
    assert nm['V_shift']==pytest.approx(100)
    assert nm['B_width_m']==pytest.approx(.8)
    assert nm['M_shift']==pytest.approx(.45*(.6-cage()['X inf'][0].depth_mm/1000)*100)
    assert nm['M']==pytest.approx(nm['M_before']+nm['M_shift'])
    for key in ('sigma_c_C','wk_QP'):
        assert checks[key]['M_shift']==0 and checks[key]['V_shift'] is None


def test_duplicate_cell_remains_rejected():
    xy=[[-1,0],[1,0],[0,2]];fs=[[0,1,2],[0,1,2]]
    f=SectionField(xy,fs,[.6,.6],np.zeros((3,2,3,8)),origin=[0,0],angle_deg=0,nominal_h=.6)
    with pytest.raises(CutOverlapError):f.cut_traces('X',0,.1,1.9,d_region=GeometryCollection(),elu=[1,0,0],outer_depths_mm=[65,65])


@pytest.mark.parametrize('angle',[0,27,90,13.4])
def test_real_engine_rectangular_and_rotated_cuts(angle):
    pytest.importorskip('openseespy.opensees')
    from footingsec7.r03c_study import run_study
    p,s=synthetic_study();p['foundation_registry'][0]['geometry']['angle_deg']=angle
    r=run_study(p,s)['regions']['P'];assert r['selected']=='X16/125_Y16/125'
    assert r['governing_by_mesh']['m']['detail']['complete_cut_screening']
