import math
from dataclasses import replace
import numpy as np
import pytest
from shapely.geometry import box
from shapely.affinity import rotate,translate
from footingsec7.data import Materials
from footingsec7.joint_hook_screen import screen_hooks


def calc(phi=16,**kw):
    args=dict(width_mm=400,height_mm=500,cover_mm=75,beam_cover_mm=75,phi_mm=phi,mat=Materials(fck=30),spacing_mm=100,stirrup_mm=8,other_phi_mm=16)
    args.update(kw)
    return screen_hooks(box(-.65,-.65,.65,.65),box(-.2,-.575,.2,-.325),(0,-.45),(0,1),**args)


@pytest.mark.parametrize('phi',[10,12,16,20,25])
def test_path_and_resistance(phi):
    r=calc(phi,centered_group=True);g=r['group'];assert g['count']==3
    assert r['adopted'] is False and r['status']=='POR VERIFICAR'
    for path in g['paths']:
        d=path['mandrel_mm'];rad=(d+phi)/2;assert d>=(4 if phi<=16 else 7)*phi
        assert path['radius_mm']==pytest.approx(rad)
        assert path['straight_mm']==pytest.approx(250-phi/2-rad)
        assert path['tail_mm']>=5*phi
        assert path['path_mm']==pytest.approx(path['straight_mm']+math.pi*rad/2+path['tail_mm'])
        assert path['path_mm']>=max(10*phi,100)
        f=g['common_sigma_limit_MPa']*math.pi*phi**2/4
        assert f*(1/r['ab_mm']+1/(2*phi))/r['fcd_bend_MPa']<=d+1e-8
        assert phi*g['common_sigma_limit_MPa']/(4*r['fbd_MPa'])<=path['path_mm']+1e-8
        assert g['common_sigma_limit_MPa']<=r['fyd_MPa']
    assert g['equal_stress_force_sum_kN']==pytest.approx(3*g['common_sigma_limit_MPa']*math.pi*phi**2/4000)


def test_phi32_no_fit():
    r=calc(32,centered_group=True);assert r['group'] is None and r['feasible_axes']==0


def test_no_group_from_independent_samples():
    r=calc();assert r['group'] is None and r['sampled_axes']==7


def test_spacing_and_height():
    assert calc(spacing_mm=30,centered_group=True)['group'] is None
    assert calc(height_mm=200,centered_group=True)['group'] is None
    g=calc(spacing_mm=150,centered_group=True)['group'];assert g['count']==2


def test_single_bar_no_group():
    r=calc(width_mm=190,centered_group=True);assert r['sampled_axes']==1 and r['group'] is None


def test_translation_rotation():
    a=.49;c=np.array([32.,-11.]);R=np.array([[np.cos(a),-np.sin(a)],[np.sin(a),np.cos(a)]])
    def xf(p):return translate(rotate(p,a,origin=(0,0),use_radians=True),*c)
    r=screen_hooks(xf(box(-.65,-.65,.65,.65)),xf(box(-.2,-.575,.2,-.325)),R@np.array([0,-.45])+c,R@np.array([0,1]),width_mm=400,height_mm=500,cover_mm=75,beam_cover_mm=75,phi_mm=16,mat=Materials(fck=30),spacing_mm=100,stirrup_mm=8,other_phi_mm=16,centered_group=True)
    assert r['group']['common_sigma_limit_MPa']==pytest.approx(calc(centered_group=True)['group']['common_sigma_limit_MPa'])


def test_partial_column_intersection_not_group():
    r=screen_hooks(box(-.65,-.65,.65,.65),box(-.04,-.575,.04,-.325),(0,-.45),(0,1),width_mm=400,height_mm=500,cover_mm=75,beam_cover_mm=75,phi_mm=16,mat=Materials(fck=30),spacing_mm=100,stirrup_mm=8,other_phi_mm=16,centered_group=True)
    assert r['feasible_axes']==1 and r['group'] is None


@pytest.mark.parametrize('kw',[dict(phi=0),dict(phi=40),dict(cover_mm=-1),dict(height_mm=float('nan')),dict(offsets=0),dict(stirrup_mm=0),dict(mat=Materials(gamma_c=0))])
def test_invalid(kw):
    with pytest.raises(ValueError):calc(**kw)


def test_concrete_caps():
    r=calc(mat=Materials(fck=90));r60=calc(mat=Materials(fck=60));assert r['fbd_MPa']==pytest.approx(r60['fbd_MPa']);assert r['fcd_bend_MPa']==pytest.approx(55/1.5)
