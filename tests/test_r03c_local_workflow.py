from types import SimpleNamespace
import numpy as np
import pytest
from shapely.geometry import box,LineString
from footingsec7.r03c_local_workflow import component_volumes,screen_contours,screen_interfaces,Contour


def synthetic():
    xy=np.array([[0,0],[2,0],[2,2],[0,2]],float);fs=np.array([[0,1,2],[0,2,3]])
    m=SimpleNamespace(xy=xy,origin=np.array([5.,7.]),faces=fs,thickness=np.array([.6,.6]))
    u=np.zeros((1,24));u[:,2::6]=-.01;st=np.zeros((1,2,3,8));st[...,6]=100
    v=dict(case='a',kind='ELU',tag='a',factor=1.,beams={})
    return dict(mesh=m,variants=[v],cases=['a'],source_actions=[],beam_geometry=[],u=u,stress=st,dead_kpa=[15,15],contact_parameters=dict(kz=16000,kt=10000,mu=.5))


def test_component_live_volume_frame_and_contour():
    r=synthetic();cv,ix=component_volumes(r);a=cv.integrate(box(5,7,6,9),[5,7,0]);assert a['F'][0,2]==pytest.approx(290)
    c=Contour('P',box(5,7,5.8,9),LineString([(5.8,7),(5.8,9)]),.5,.6,1,.5)
    s=screen_contours(r,[c],fyd=435);assert s['contours']['P']['geometry_integrated'] and not s['design_eligible']
    assert s['contours']['P']['variant_indices'].tolist()==[0]


def test_live_interface_signed_end_wrench():
    r=synthetic();r['beam_geometry']=[dict(name='V',b=.4,h=.6)];r['variants'][0]['beams']={'V':[-100,0,0,0,0,0,100,0,0,0,0,0]}
    a=screen_interfaces(r,fyd=435,fcd=20,ctt=13.2);assert len(a['interfaces'])==2
    for v in a['interfaces'].values():assert v['CTT_infeasible']==0 and v['rows'][0]['CTT']['As_mm2']==pytest.approx(100000/435)
