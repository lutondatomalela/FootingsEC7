import numpy as np
import pytest
from shapely.geometry import box,LineString
from footingsec7.r03c_local_checks import full_width_shear,Interface,interface_screen,PunchingField


def test_mean_shear_and_tension_sign():
    p=full_width_shear([[100,0,-200],[-100,0,200]],[[0,0,0],[0,0,0]],[[0,0],[0,0]],[0,0],['-','+'],origin=[0,0],angle_deg=0,direction='X',width=2,d=.5,h=.6,As_per_m=1500,fck=30,fcd=20,fyd=500/1.15,Asw_row=500)
    assert p['N']==pytest.approx([-100,-100]);assert p['sigma_cp']==pytest.approx([1/12,1/12])
    assert p['My']==pytest.approx([-30,-30]);assert p['V']==pytest.approx([200,200]);assert p['VRds']==pytest.approx(500/.2*.45*(500/1.15)/1000)
    assert not p['design_eligible']


def test_invalid_cut_rejected():
    with pytest.raises(ValueError):full_width_shear([[0,0,1]],[[0,0,0]],[[0,0]],[0],['?'],origin=[0,0],angle_deg=0,direction='X',width=2,d=.5,h=.6,As_per_m=1000,fck=30,fcd=20,fyd=435)


def test_interface_axial_tension_and_compression():
    cfg=Interface(.4,.6,500/1.15,20,13.2)
    a=interface_screen(cfg,[100,0,0,0,0,0]);b=interface_screen(cfg,[-100,0,0,0,0,0])
    assert a['CTT']['feasible'] and a['CTT']['As_mm2']==pytest.approx(100000/cfg.fyd)
    assert b['CTT']['feasible'] and b['CTT']['As_mm2']==pytest.approx(0,abs=1e-8)
    assert a['slots']==15 and not a['design_eligible']


def test_interface_high_shear_and_excess_axial():
    c=Interface(.4,.6,500/1.15,20,13.2)
    for w in ([0,0,10000,0,0,0],[10000,0,0,0,0,0]):
        a=interface_screen(c,w);assert not a['CTT']['feasible'] and not a['Fcd']['feasible']
    with pytest.raises(ValueError):Interface(.1,.6,435,20,13.2)


def field():
    xy=np.array([[0,0],[2,0],[2,2],[0,2]],float);fs=[[0,1,2],[0,2,3]]
    st=np.zeros((1,2,3,8));st[...,6]=100
    return PunchingField(xy,fs,[.6,.6],st)


def test_uniform_open_control_cut():
    p=field().evaluate(box(0,0,.8,2),LineString([(.8,0),(.8,2)]),d=.5,nominal_h=.6,Fz=[-200],Mxy=[[0,0]],resistance=.5,a_d=1,fyd=435)
    assert p['geometry_integrated'];assert p['Q']==pytest.approx([200]);assert p['v_corrected']==pytest.approx([.2]);assert p['util']==pytest.approx([.4]);assert p['balanced_screen'][0] and not p['design_eligible']


def test_residual_not_silently_removed():
    p=field().evaluate(box(0,0,.8,2),LineString([(.8,0),(.8,2)]),d=.5,nominal_h=.6,Fz=[-100],Mxy=[[100,0]],resistance=.5,a_d=1,fyd=435)
    assert p['correction_Q']==pytest.approx([-100]);assert p['force_error']==pytest.approx([.5]);assert p['moment_error']==pytest.approx([1]);assert not p['balanced_screen'][0]


def test_double_counted_edge_rejected():
    p=field().evaluate(box(0,0,2,2),LineString([(0,0),(2,0)]),d=.5,nominal_h=.6,Fz=[0],Mxy=[[0,0]],resistance=.5,a_d=1,fyd=435)
    assert p['geometry_integrated']
    with pytest.raises(ValueError):field().evaluate(box(0,0,2,2),LineString([(0,0),(2,2)]),d=.5,nominal_h=.6,Fz=[0],Mxy=[[0,0]],resistance=.5,a_d=1,fyd=435)
