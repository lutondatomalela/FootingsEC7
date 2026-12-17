import numpy as np
import pytest
from shapely.geometry import box,Point,LineString
from footingsec7.r03c_control_volume import Applied,ControlVolumes


def model(actions=(),uz=-.01):
    xy=np.array([[0,0],[2,0],[2,2],[0,2]],float);u=np.zeros((1,4,6));u[:,:,2]=uz
    return ControlVolumes(xy,[[0,1,2],[0,2,3]],[.6,.6],u,kz=16000,kt=10000,mu=.5,dead_kpa=[15,15],factors=[1],actions=actions)


def test_uniform_pressure_dead_and_reference_transport():
    r=model().integrate(box(0,0,1,2),[0,0,0])
    assert r['F'][0]==pytest.approx([0,0,290]);assert r['soil'][0]==pytest.approx([0,0,320]);assert r['M'][0]==pytest.approx([290,-145,0]);assert r['area_m2']==pytest.approx(2)
    t=model().integrate(box(0,0,1,2),[1,2,-.3]);assert t['M'][0]==pytest.approx(r['M'][0]-np.cross([1,2,-.3],r['F'][0]))


def test_line_and_beam_port_wrench_fraction():
    w=np.array([[20,0,-100,0,5,0]],float)
    m=model([Applied(LineString([(0,1),(2,1)]),w),Applied(LineString([(0,0),(2,0)]),w,z=-.3,port_reference=(1,0))],uz=0)
    r=m.integrate(box(0,0,1,2),[0,0,0]);assert r['F'][0]==pytest.approx([20,0,-130],abs=1e-6)
    # Line application at x=.5, beam resultant transported from x=1.
    assert r['M'][0]==pytest.approx([-80,92, -10],abs=1e-6)


def test_point_on_cut_not_duplicated_by_default():
    m=model([Applied(Point(1,1),np.array([[0,0,-100,0,0,0]]))])
    with pytest.raises(ValueError,match='internal'):m.integrate(box(0,0,1,2),[0,0,0])
    assert m.integrate(box(0,0,1,2),[0,0,0],point_on_cut='include')['source_count']==1


def test_reject_outside_domain():
    with pytest.raises(ValueError):model().integrate(box(0,0,3,2),[0,0,0])
    with pytest.raises(ValueError):model([Applied(Point(5,5),np.zeros((1,6)))])
