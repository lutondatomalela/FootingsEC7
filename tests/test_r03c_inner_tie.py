from math import pi
import pytest
from footingsec7.r03c_beam_cage import screen_cage
from footingsec7.r03c_beam_vt import screen_vt
from footingsec7.r03c_section_resistance import Material


def cage(enabled=True, n=3, vy=10, vz=12, torsion=1, b=.4, pitch=100):
    cfg=dict(cover_mm=50,stirrup_mm=10,aggregate_mm=20,min_pitch_mm=pitch,inner_tie=enabled)
    def layer(count):
        return dict(axis_mm=70,count=count,diameter_mm=20,pitch_mm=(b*1000-140)/(count-1))
    section=dict(top=layer(3),bottom=layer(n))
    rows=[dict(actions=dict(Vy=vy,Vz=vz,T=torsion))]
    mat=Material(20,435,33000,200000,2.9)
    args=(rows,(4,b,.4),section,cfg,mat,30,500)
    return screen_cage(*args,screen_vt(*args))


def test_third_leg_pitch_and_closed_torsion():
    assert not cage(False)['links']
    c=cage()
    assert not c['design_eligible'] and c['detailing_pending']
    links=c['links']
    assert links['vertical']==links['horizontal']==3
    assert links['vertical_gap_mm']==160
    assert links['horizontal_gap_mm']==145+(10+c['side']['diameter_mm'])/2
    assert links['pitch_mm']>=100
    state=links['vertical_state']
    assert links['vertical_required_per_leg_mm2_m']>=1000*(state['flow']+state['sz']/3)-1e-8
    assert pi*10**2/(4*links['pitch_mm'])>=state['flow']+state['sz']/3


def test_inner_tie_restrictions():
    assert not cage(n=2)['links']
    assert not cage(pitch=135)['links']
    assert not cage(b=.58)['links']  # eccentric branch exceeds the spacing limit
    assert cage(vy=0,torsion=0)['links']['horizontal']==2
    c=cage(vz=2000)
    assert c['strut']['ratio']>1 and not c['links']
