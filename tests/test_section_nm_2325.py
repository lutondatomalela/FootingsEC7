import pytest
from footingsec7.section_nm import nm_capacity
from footingsec7.data import Materials

BASE=dict(b_mm=1000,h_mm=500,As_top_mm2=1000,As_bottom_mm2=1000,a_top_mm=75,a_bottom_mm=75,materials=Materials(fck=30))
def test_symmetry_and_axial_limits():
    r=nm_capacity(**BASE,N_tension_kN=0,M_bottom_kNm=100)
    assert r['status'].startswith('COMPARAÇÃO'),r
    assert r['M_max_kNm']==pytest.approx(-r['M_min_kNm'])
    assert r['N_max_kN']==pytest.approx(2*1000*500/1.15/1000)
    assert r['N_min_kN']==pytest.approx(-(20*(1000*500-2000)+400*2000)/1000)
    assert r['M_max_kNm']>150

def test_axial_tension_capacity_and_moment_reversal():
    a=nm_capacity(**BASE,N_tension_kN=900,M_bottom_kNm=0);assert a['status']=='CANDIDATO DESFAVORÁVEL'
    r=nm_capacity(**BASE,N_tension_kN=200,M_bottom_kNm=400);assert r['status']=='CANDIDATO DESFAVORÁVEL'
    q=nm_capacity(**BASE,N_tension_kN=200,M_bottom_kNm=-400);assert q['status']==r['status']

def test_uniform_tension_and_compression_boundary():
    r=nm_capacity(**BASE,N_tension_kN=2*1000*500/1.15/1000,M_bottom_kNm=0);assert r['M_max_kNm']==pytest.approx(0,abs=1e-8)
    assert r['status'].startswith('COMPARAÇÃO')
    s=nm_capacity(**BASE,N_tension_kN=r['N_min_kN'],M_bottom_kNm=0);assert s['status'].startswith('COMPARAÇÃO')

def test_no_reinforcement_cannot_carry_tension():
    p={**BASE,'As_top_mm2':0,'As_bottom_mm2':0};r=nm_capacity(**p,N_tension_kN=1,M_bottom_kNm=0);assert r['status']=='CANDIDATO DESFAVORÁVEL'

def test_asymmetric_steel_reversal():
    p={**BASE,'As_top_mm2':500,'As_bottom_mm2':2000};r=nm_capacity(**p,N_tension_kN=0,M_bottom_kNm=0)
    assert r['M_max_kNm']>abs(r['M_min_kNm'])
    s=nm_capacity(**{**p,'As_top_mm2':2000,'As_bottom_mm2':500},N_tension_kN=0,M_bottom_kNm=0)
    assert r['M_max_kNm']==pytest.approx(-s['M_min_kNm'])

def test_nonfinite_and_out_of_domain():
    with pytest.raises(ValueError):nm_capacity(**BASE,N_tension_kN=float('nan'),M_bottom_kNm=0)
    with pytest.raises(ValueError):nm_capacity(**{**BASE,'materials':Materials(fck=60)},N_tension_kN=0,M_bottom_kNm=0)
