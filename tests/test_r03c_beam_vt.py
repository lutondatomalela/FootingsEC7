from math import pi
import pytest
from footingsec7.r03c_beam_vt import screen_vt
from footingsec7.r03c_section_resistance import Material


def check(pairs,b=.4):
    rows=[dict(case=i,actions=dict(Vz=v,T=t,Vy=-7)) for i,(v,t) in enumerate(pairs)]
    return screen_vt(rows,(4,b,.6),dict(top=dict(axis_mm=60),bottom=dict(axis_mm=60)),
                     dict(cover_mm=40,stirrup_mm=10,aggregate_mm=20),
                     Material(20,435,33000,200000,2.9),30,500)


def test_combined_flow_and_spacing():
    r=check([(-200,30)])
    a=280*480
    assert r['Ak_mm2']==a
    req=(200e3/(486*435*2)+30e6/(a*435*2))*1000
    assert r['steel']['required_mm2_m']==pytest.approx(req)
    assert r['pitch_mm']==200
    assert r['provided_mm2_m']==pytest.approx(50*pi*5)
    assert r['torsion']['additional_longitudinal_T_mm2']==pytest.approx(30e6*1520/(a*435))
    assert r['max_additional_tension_V_kN']==200
    assert r['max_abs_Vy_unchecked_kN']==7
    assert not r['design_eligible']


def test_concomitant_and_failure():
    r=check([(400,0),(0,60)])
    assert r['strut']['strut_ratio']==pytest.approx(max(400/r['VRd_max_kN'],60/r['TRd_max_kNm']))
    assert r['torsion']['trace']['case']==1
    assert r['steel']['trace']['case']==0
    assert r['pitch_mm']==150
    fail=check([(400,100)])
    assert fail['strut']['strut_ratio']>1
    assert fail['pitch_mm'] is None and fail['issues']


def test_minimum_and_transverse_spacing():
    r=check([(0,0)])
    assert r['steel']['required_mm2_m']==pytest.approx(r['minimum_mm2_m'])
    assert check([(0,0)],.8)['pitch_mm'] is None


def cage(pairs):
    from footingsec7.r03c_beam_cage import screen_cage
    rows=[dict(case=i,actions=dict(Vy=y,Vz=z,T=t)) for i,(y,z,t) in enumerate(pairs)]
    section={k:dict(axis_mm=60,diameter_mm=20,count=3) for k in ('top','bottom')}
    args=(rows,(4,.4,.6),section,dict(cover_mm=40,stirrup_mm=10,aggregate_mm=20),
          Material(20,435,33000,200000,2.9),30,500)
    return screen_cage(*args,screen_vt(*args))


def test_side_and_links():
    c=cage([(50,120,20)])
    assert c['links']['horizontal']==4 and c['links']['vertical']==2
    assert c['side']['area_mm2']>=c['side_state']['side_mm2']
    assert c['side_state']['side_mm2']==pytest.approx(20e6*480/(280*480*435)+50e3/435)
    assert c['links']['pitch_mm']>=100
    assert not c['design_eligible']


def test_shared_struts():
    c=cage([(450,0,0),(0,450,0)])
    assert c['strut']['ratio']<1
    assert c['strut']['trace']['case']==0
    failed=cage([(450,-450,0)])
    assert failed['strut']['ratio']>1 and failed['links'] is None
    assert cage([(0,50,0)])['side'] is None


def test_torsion_side_allocation_matches_perimeter():
    c=cage([(0,0,-20)])
    assert c['side_state']['side_mm2']==pytest.approx(20e6*480/(280*480*435))
    assert c['side']['pitch_mm']<=350
    assert cage([(50,120,20)])['side']['count']==2
