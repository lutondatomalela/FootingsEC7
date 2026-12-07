import math
import numpy as np
import pytest
from footingsec7.joint_nominal_tension import nominal_actions,tension_lower_bound,relaxed_bar_equilibrium

@pytest.mark.parametrize('N,Mt,Mz,expected',[(20,0,0,20),(-20,0,0,0),(0,100,0,200),(0,0,100,250),(-40,100,100,230),(40,-100,-100,270),(-500,100,100,0)])
def test_bound(N,Mt,Mz,expected):
    assert tension_lower_bound(N,Mt,Mz,.4,.5)==pytest.approx(expected)

@pytest.mark.parametrize('sign',[-1,1])
def test_bending_exact(sign):
    bars=[(y,z,100.) for y in (-.1,.1) for z in (-.15,.15)]
    r=relaxed_bar_equilibrium(0.,sign*80.,0.,.4,.5,bars)
    # In the relaxed model all four bars can be in tension; compression
    # at the opposite edge balances them. This is intentionally optimistic.
    assert r['min_peak_ratio']==pytest.approx(.8)
    assert r['analytical_ratio']==pytest.approx(.8)
    assert sum(r['witness_tension_kN'])==pytest.approx(320.)
    assert max(map(abs,r['residual_N_Mt_Mz']))<1e-8
    assert r['relaxed_within_limits'] and r['ec2_design_eligibility']=='NÃO'


def test_overload_not_clipped():
    r=relaxed_bar_equilibrium(0,160,0,.4,.5,[(-.1,.15,100),(.1,.15,100)])
    assert r['min_peak_ratio']==pytest.approx(2.) and not r['relaxed_within_limits']


def test_pure_tension_and_compression():
    bars=[(0,-.15,100),(0,.15,100)]
    assert relaxed_bar_equilibrium(150,0,0,.4,.5,bars)['min_peak_ratio']==pytest.approx(.75)
    assert relaxed_bar_equilibrium(-150,0,0,.4,.5,bars)['min_peak_ratio']==pytest.approx(0.)


def test_biaxial_and_bound():
    bars=[(y,z,100) for y in (-.1,.1) for z in (-.15,.15)]
    r=relaxed_bar_equilibrium(10,45,-30,.4,.5,bars)
    t=np.array(r['witness_tension_kN']);c=np.array(r['witness_compression_kN']);corners=[(y,z) for y in (-.2,.2) for z in (-.25,.25)]
    assert t.sum()-c.sum()==pytest.approx(10)
    assert sum(f*z for f,(_,z,_) in zip(t,bars))-sum(f*z for f,(_,z) in zip(c,corners))==pytest.approx(45)
    assert -sum(f*y for f,(y,_,_) in zip(t,bars))+sum(f*y for f,(y,_) in zip(c,corners))==pytest.approx(-30)
    assert t.sum()>=r['tension_lower_bound_kN']-1e-8


def test_rotation_invariance():
    for angle in [0,.5,1.9,-2.4]:
        c,s=math.cos(angle),math.sin(angle);u=np.array([c,s,0]);v=np.array([-s,c,0]);z=np.array([0,0,1.])
        a=nominal_actions(np.r_[20*u-3*v+4*z,5*u+6*v-7*z],u[:2]);assert a==pytest.approx(dict(N_kN=20,Mt_kNm=6,Mz_kNm=-7,Vt_kN=-3,Vz_kN=4,Torsion_kNm=5))

@pytest.mark.parametrize('bars',[[],[(0,0,0)],[(.2,0,10)],[(0,.25,10)],[(0,0,10),(0,0,20)],[(0,0,float('nan'))]])
def test_invalid_bars(bars):
    with pytest.raises(ValueError):relaxed_bar_equilibrium(0,0,0,.4,.5,bars)

@pytest.mark.parametrize('w,d',[([0]*6,[0,0]),([0]*6,[2,0]),([0]*5,[1,0]),([0]*5+[float('inf')],[1,0])])
def test_invalid_actions(w,d):
    with pytest.raises(ValueError):nominal_actions(w,d)

@pytest.mark.parametrize('b,h',[(0,.5),(.4,-1),(.4,float('nan'))])
def test_invalid_section(b,h):
    with pytest.raises(ValueError):tension_lower_bound(1,2,3,b,h)


def test_single_layer_bending():
    r=relaxed_bar_equilibrium(0,80,0,.4,.5,[(-.1,.15,100),(.1,.15,100)])
    assert r['min_peak_ratio']==pytest.approx(1.)
    assert r['analytical_ratio']==pytest.approx(1.)


def test_random_certificate():
    rng=np.random.default_rng(42)
    for _ in range(40):
        bars=np.column_stack([rng.uniform(-.19,.19,7),rng.uniform(-.24,.24,7),rng.uniform(10,300,7)])
        r=relaxed_bar_equilibrium(*rng.uniform(-100,100,3),.4,.5,bars)
        assert r['min_peak_ratio']==pytest.approx(r['analytical_ratio'],rel=1e-8,abs=1e-8)
