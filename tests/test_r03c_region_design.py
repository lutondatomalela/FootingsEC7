import numpy as np
import pytest
from shapely.geometry import box, GeometryCollection
from footingsec7.r03c_sections import SectionField,local_stress
from footingsec7.r03c_section_resistance import Material,resistance,interaction,service
from footingsec7.r03c_region_design import Layer,Cut,depth,extend_cuts,check_region

MAT=Material(20,500/1.15,32836.568,200000,2.9)
LIMITS=dict(sigma_c_C=18,sigma_c_QP=13.5,sigma_s_C=400,wk_QP=.4)


def field():
    xy=np.array([[0,0],[2,0],[2,2],[0,2]],float);fs=[[0,1,2],[0,2,3]]
    v=np.array([40,20,5,-100,30,10,20,30],float)
    st=np.broadcast_to(v,(3,2,3,8)).copy();st[1]*=.6;st[2]*=.5
    return SectionField(xy,fs,[.6,.6],st,origin=[0,0],angle_deg=0,nominal_h=.6)


def cage():
    return {f'{j} {side}':(Layer(16,125,65 if j=='X' else 85),) for j in 'XY' for side in ('inf','sup')}


def test_rotation_90_deg():
    assert local_stress(np.array([1.,2.,3.,4.,5.,6.,7.,8.]),90)==pytest.approx([2,1,-3,5,4,-6,8,-7])


def test_cut_uniform_field_concomitance():
    r=field().cut('X',.8,.1,1.9,d_region=GeometryCollection(),elu=[1,0,0],outer_depths_mm=[65,65])
    assert r['moment'][0]==pytest.approx([110,0]);assert r['normal_plus'][0]==45 and r['normal_minus'][0]==35
    assert r['shear'][0]==pytest.approx(20);assert r['shifted_moment'][0]==pytest.approx([114.815,4.815])
    assert r['shifted_moment'][1]==pytest.approx(r['moment'][1]);assert r['b_valid']


def test_outside_cut_rejected():
    with pytest.raises(ValueError,match='coverage'):field().cut('X',.8,-1,1,d_region=GeometryCollection(),elu=[1,0,0],outer_depths_mm=[65,65])


def test_pure_tension_and_compression_analytical():
    y=[540,60];A=[2000,2000];p=np.array([[200,0],[-1000,0]])
    r=service(600,y,A,MAT,p,[1,1],cover=50,spacing=125,phi=20)
    assert r['sigma_s'][0]==pytest.approx(50,abs=1e-8)
    assert r['sigma_c'][1]==pytest.approx(1e6*MAT.E/(MAT.E*(600000-4000)+MAT.Es*4000),rel=1e-9)
    assert r['wk'][1]==0 and max(r['residual'])<1e-4


def test_axial_capacity_endpoints_and_overload():
    y=[540,60];A=[2000,2000];N,M=resistance(600,y,A,MAT)
    assert N[-1]==pytest.approx(MAT.fyd*4);assert N[0]==pytest.approx(-20*596-400*4,rel=1e-8)
    u,m,valid=interaction(600,y,A,MAT,[[N[-1]+1,0],[0,1]])
    assert not valid[0] and u[0]>=2 and valid[1] and u[1]<1


def test_cage_depth_and_restriction():
    c=cage();assert depth(c,600)['X inf']==pytest.approx(535)
    c['X inf']=(Layer(16,90,65),)
    with pytest.raises(ValueError):depth(c,600)
    c['X inf']=(Layer(16,125,65),Layer(16,125,140))
    with pytest.raises(ValueError,match='100 mm'):depth(c,600)


def test_extend_cut_ids_and_bins():
    base=[Cut(5,'X',.5,0,1),Cut(7,'Y',.5,0,1)]
    a=extend_cuts(base,box(0,0,2,2),origin=np.array([0,0]),angle_deg=0,load_geometries=[box(.8,.8,1.2,1.2)],d_m=.5)
    assert a[:2]==base and len(a)==34 and a[2].identifier==8 and a[-1].identifier==39
    assert max(x.hi-x.lo for x in a)<=1


def test_region_all_states_and_missing_b():
    cuts=[Cut(1,'X',.8,.1,1.9),Cut(2,'Y',.9,.1,1.9)]
    args=dict(fck=30,asw_by_direction={'X':0,'Y':1000},limits=LIMITS)
    cls=['ELU','ELS_C','ELS_QP']
    r=check_region(field(),cuts,cage(),cls,MAT,load_union=GeometryCollection(),**args)
    assert sum(v['states'] for v in r['faces'].values())==24
    assert r['faces']['X inf']['checks']['NM']['variant']==0
    assert r['shear']['Y']['reinforced']['value']>0 and not r['design_eligible']
    r=check_region(field(),cuts,cage(),cls,MAT,load_union=box(0,0,2,2),**args)
    assert r['shear']['X']['status']=='no_B_section'
    with pytest.raises(ValueError):check_region(field(),cuts,cage(),['ELU','ELS_C','ELS_C'],MAT,load_union=GeometryCollection(),**args)


def test_rejected_cuts_not_silent():
    cuts=[Cut(1,'X',.8,.1,1.9),Cut(2,'Y',.9,.1,1.9),Cut(3,'X',.8,-1,1)]
    kw=dict(fck=30,asw_by_direction={'X':0,'Y':0},limits=LIMITS,load_union=GeometryCollection())
    with pytest.raises(ValueError):check_region(field(),cuts,cage(),['ELU','ELS_C','ELS_QP'],MAT,**kw)
    r=check_region(field(),cuts,cage(),['ELU','ELS_C','ELS_QP'],MAT,allow_rejected=True,**kw)
    assert not r['complete_cut_screening'] and r['rejected_cuts'][0]['cut']==3 and not r['design_eligible']
