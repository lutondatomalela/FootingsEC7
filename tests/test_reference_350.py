"""Independent closed-form checks. kN, m for ground and mm, MPa for concrete."""
import math
import numpy as np
import pytest
from footingsec7.calc import bearing_resistance_ec7,sliding_resistance_ec7
from footingsec7.data import ActionSet,Geometry,Soil,Materials,CalculationError
from footingsec7.foundation import shear_resistance_vrdc
from footingsec7.r03c_section_resistance import Material,interaction,service

MAT=Material(20.,500/1.15,33000.,200000.,2.9)
G=Geometry(B=2,L=2,h=.5,D=1,action_height_above_base=0)
S=Soil(phi_k_deg=30,c_k=0,cu_k=75,gamma_unsat=18,water_table_depth=10,interface_delta_ratio=1.)


@pytest.mark.parametrize('area',[800.,1600.,2500.])
def test_ec2_pure_bending(area):
    # EC2 3.1.7 and 6.1. Exact integrals of the parabola-rectangle at 3.5 per mille.
    # Area factor 17/21, first moment factor 1/2 - 8/49.
    tension=area*(500/1.15)
    x=tension/(1000*20*17/21)
    assert .0035*(440/x-1)>500/1.15/200000
    expected=tension*(440-x*(.5-8/49)*21/17)/1e6
    ratio,mr,valid=interaction(500,[440.],[area],MAT,[[0.,expected]])
    assert valid[0] and mr[0]==pytest.approx(expected,rel=1e-4)
    assert ratio[0]==pytest.approx(1,rel=1e-4)


@pytest.mark.parametrize('area,d',[(500.,450.),(2000.,450.),(5000.,180.)])
def test_ec2_shear(area,d):
    k=min(2,1+math.sqrt(200/d))
    rho=min(.02,area/(1000*d))
    v=max(.035*math.sqrt(k**3*30),.12*k*math.cbrt(3000*rho))
    assert shear_resistance_vrdc(area,d,Materials(fck=30))==pytest.approx((v*d,v,rho))


@pytest.mark.parametrize('moment',[35.,110.,180.])
def test_ec2_cracked_service(moment):
    # Transformed cracked section under pure bending, no compression steel.
    n=200000/33000
    a=1600*n/1000
    x=math.sqrt(a*a+2*a*440)-a
    inertia=1000*x**3/3+n*1600*(440-x)**2
    steel=n*moment*1e6*(440-x)/inertia
    concrete=moment*1e6*x/inertia
    rho=1600/(1000*min(150,(500-x)/3,250))
    sr=3.4*52+.17*16/rho
    wk=sr*max(.6*steel,steel-.4*2.9*(1/rho+n))/200000
    result=service(500,[440.],[1600.],MAT,[[0.,moment]],[True],cover=52,spacing=125,phi=16)
    for k,target in [('sigma_s',steel),('sigma_c',concrete),('wk',wk)]:
        assert result[k][0]==pytest.approx(target,rel=1e-5)


@pytest.mark.parametrize('comb,gamma',[('C1',1.),('C2',1.25)])
def test_ec7_drained(comb,gamma):
    # Annex D.4, horizontal square, no cohesion. Use sin identity for Nq.
    t=1/(math.sqrt(3)*gamma)
    sine=t/math.hypot(1,t)
    nq=math.exp(math.pi*t)*(1+sine)/(1-sine)
    expected=4*18*(nq*(1+sine)+.7*2*(nq-1)*t)
    result=bearing_resistance_ec7(ActionSet('A',500),G,S,comb,'drained',dead_factor=0)
    assert result['Rd']==pytest.approx(expected)
    assert result['utilization']==pytest.approx(500/expected)
    slide=sliding_resistance_ec7(ActionSet('B',500,Hx=100),G,S,comb,'drained')
    assert slide['Rd']==pytest.approx((500+4*(.5*25+.5*18))*t)


@pytest.mark.parametrize('comb,gamma',[('C1',1.),('C2',1.4)])
def test_ec7_undrained(comb,gamma):
    expected=4*((math.pi+2)*75/gamma*1.2+18)
    r=bearing_resistance_ec7(ActionSet('A',500),G,S,comb,'undrained',dead_factor=0)
    assert r['Rd']==pytest.approx(expected)


def test_ec7_boundary_and_outside_domain():
    r=bearing_resistance_ec7(ActionSet('A',500,Hx=300),G,S,'C1','undrained',dead_factor=0)
    assert r['ic']==pytest.approx(.5)
    with pytest.raises(CalculationError):
        bearing_resistance_ec7(ActionSet('A',500,Hx=300.01),G,S,'C1','undrained',dead_factor=0)


@pytest.mark.parametrize('comb,cond',[('C3','drained'),('C1','invalid')])
def test_sliding_invalid(comb,cond):
    with pytest.raises(CalculationError):
        sliding_resistance_ec7(ActionSet('A',500),G,S,comb,cond)


def test_eccentricity():
    r=bearing_resistance_ec7(ActionSet('A',500,My=100,Mx=50),G,S,'C1','drained',dead_factor=0)
    assert r['Aeff']==pytest.approx(1.6*1.8)


@pytest.mark.parametrize('diameter,stress',[(12.,50.),(16.,300.),(25.,400.),(32.,435.)])
def test_ec2_straight_bar(diameter,stress):
    from footingsec7.calc import _anchorage_lbd_for_stress
    bond=2.25*.7*.3*math.cbrt(30**2)/1.5
    force=stress*math.pi*diameter**2/4
    length=max(100,10*diameter,force/(math.pi*diameter*bond))
    assert _anchorage_lbd_for_stress(diameter,stress,Materials(fck=30))==pytest.approx((length,bond))


@pytest.mark.parametrize('gaps,length',[
    ((1,1,1,1),2.),((0,1,1,1),1.2),((0,1,0,1),.6)])
def test_ec2_punching_loaded_perimeter(gaps,length):
    from footingsec7.foundation import punching_u0
    assert punching_u0(.4,.6,.2,gaps,'rectangular',2.)==pytest.approx(length)
