import numpy as np
import pytest
from shapely.geometry import box, Polygon
from footingsec7.foundation_network import NetworkError
from footingsec7.network_overlap_energy import overlap_energy, _integral
from footingsec7.network_overlap_patch import axial_overlap_patch
from footingsec7.network_concrete_weight import moments, equivalent_load


def run(net, f=(100,0,0,0,0,0), factor=0):
    n,vy,vz,t,my,mz=f;L=2.;b=.4;h=.5
    g=(-n,-vy,-vz,-t,-my-vz*L,-mz+vy*L)
    ea,eb,*_=equivalent_load(dict(integrals=moments(net),density=12.5,length=L,direction=(1.,0.)),factor)
    return overlap_energy(length=L,width=b,height=h,E_MPa=32000,net_polygon=net,end_A=np.asarray(f)-ea,end_B=np.asarray(g)-eb,density=12.5,factor=factor)

@pytest.mark.parametrize('fraction',[0,.2,.5,.9,1])
def test_constant_axial(fraction):
    r=run(Polygon() if fraction==1 else box(2*fraction,-.2,2,.2))
    assert r['nominal_energy_kNm']==pytest.approx(100**2*2/(2*32000e3*.2))
    assert r['overlap_fraction']==pytest.approx(fraction,abs=1e-10)
    assert not r['design_eligible']

@pytest.mark.parametrize('f',[(0,0,10,0,0,0),(0,10,0,0,0,0),(100,12,23,4,50,-60)])
def test_bending_and_weight_restoration(f):
    net=box(0,-.2,2,.2).difference(Polygon([(0,-.2),(1,-.2),(.5,.2),(0,.2)]))
    a=run(net,f,0);b=run(net,f,1.35)
    assert a['overlap_energy_kNm']==pytest.approx(b['overlap_energy_kNm'])
    assert a['nominal_energy_kNm']==pytest.approx(a['overlap_energy_kNm']+a['net_energy_kNm'])
    assert a['reference_error_kNm']<1e-10


def test_asymmetric_lateral_bending_cross_term():
    # +x section tension and Mz same sign as stress is -Mz*y; one side is more stressed.
    a=run(box(0,-.2,2,0),(100,0,0,0,0,20))
    b=run(box(0,0,2,.2),(100,0,0,0,0,20))
    assert a['overlap_energy_kNm'] < b['overlap_energy_kNm']


def test_independent_quadrature():
    x,w=np.polynomial.legendre.leggauss(5)
    a,b,c,d=1,2,-3,4
    ref=sum(wx*wy*(a+b*(xx+1)+c*yy*.2+d*(xx+1)*yy*.2)**2*.2 for xx,wx in zip(x,w) for yy,wy in zip(x,w))
    assert _integral(box(0,-.2,2,.2),a,b,c,d)==pytest.approx(ref)


def test_polygon_with_hole():
    full=box(0,-.2,2,.2);hole=box(.5,-.1,1.5,.1)
    assert run(full.difference(hole))['overlap_fraction']==pytest.approx(.25)


def test_zero_energy():
    assert run(box(0,-.2,2,.2),(0,0,0,0,0,0))['overlap_fraction'] is None


def test_invalid_polygon():
    with pytest.raises(NetworkError):run(box(-1,-.2,2,.2))


def test_nonclosing_force():
    with pytest.raises(NetworkError):overlap_energy(length=2,width=.4,height=.5,E_MPa=32000,net_polygon=box(0,-.2,2,.2),end_A=[1]*6,end_B=[1]*6,density=12.5,factor=0)

@pytest.mark.parametrize('n',[2,4,8])
@pytest.mark.parametrize('mode',['axial','bending'])
def test_real_opensees_patch(n,mode):
    pytest.importorskip('openseespy.opensees')
    r=axial_overlap_patch(divisions=n,mode_load=mode)
    assert r['overlap']['energy_kNm']/r['full_shell']['energy_kNm']==pytest.approx(1.5)
    assert r['partition']['energy_kNm']/r['full_shell']['energy_kNm']==pytest.approx(1.)


def test_invalid_patch():
    with pytest.raises(NetworkError):axial_overlap_patch(divisions=3)

@pytest.mark.parametrize('n',[2,4,8])
@pytest.mark.parametrize('mode',['axial','bending'])
def test_load_controlled_patch(n,mode):
    pytest.importorskip('openseespy.opensees')
    from footingsec7.network_overlap_patch import load_controlled_overlap_patch
    r=load_controlled_overlap_patch(divisions=n,mode_load=mode)
    q=r['full_shell']['displacement_or_rotation']
    assert r['overlap']['displacement_or_rotation']/q==pytest.approx(.75)
    assert r['partition']['displacement_or_rotation']/q==pytest.approx(1.)
    assert all(v['reaction']==pytest.approx(-10.) for v in r.values())
