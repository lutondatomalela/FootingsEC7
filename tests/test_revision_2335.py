import numpy as np
import pytest
from math import pi
from shapely.geometry import box
from footingsec7.data import Materials
from footingsec7.beam_continuous_joint import common_joint_paths,face_actions,differential_bond,_fillet,stress_intervals
from footingsec7.beam_span_actions import uniform_span_actions


def inputs(turn=.0):
    m=Materials(fck=30);b=dict(b=.5,h=.5)
    c=dict(beam_bar_diameter_mm=20,beam_stirrup_diameter_mm=10,beam_stirrup_spacing_mm=150,As_provided=2*pi*20**2/4,d_mm=420,Asw_s_provided_mm2_mm=1.57,bars='2Ø20 por face')
    a=dict(global_A=[-2.,0.],global_B=[0.,0.],side='B');v=dict(global_A=[0.,0.],global_B=[2*np.cos(turn),2*np.sin(turn)],side='A')
    return m,b,c,a,v


def sample(turn=0.,face=None,base=None):
    m,b,c,a,v=inputs(turn)
    return common_joint_paths(base if base is not None else box(-1,-1,1,1),face if face is not None else box(-.3,-.25,.3,.25),a,v,b,b,c,c,.05,m,pad_h_m=.5,pad_cover_m=.05)


def test_continuous_collinear_bars_counted_once():
    r=sample();assert len(r['paths'])==4 and r['angle_deg']==0
    assert all(p['bar_A']==p['bar_B'] and p['straight_mm']==pytest.approx(600) and p['arc_mm']==0 for p in r['paths'])
    assert r['min_clear_mm']>=r['clear_required_mm']


def test_reverse_local_frame_matches_bar_identity():
    m,b,c,a,v=inputs();v=dict(global_A=v['global_B'],global_B=v['global_A'],side='B')
    r=common_joint_paths(box(-1,-1,1,1),box(-.3,-.25,.3,.25),a,v,b,b,c,c,.05,m,pad_h_m=.5,pad_cover_m=.05)
    assert [(p['bar_A'],p['bar_B']) for p in r['paths']]==[(1,2),(2,1),(3,4),(4,3)]


def test_tangent_arc_and_containment():
    r=sample(.02);assert r['angle_deg']==pytest.approx(.02*180/pi)
    for p in r['paths']:
        assert p['arc_mm']>0 and p['sag_mm']>0 and p['mandrel_mm']>=140
        assert p['straight_mm']>0
    # Disconnected void inside the physical path must not be bridged.
    base=box(-1,-1,1,1).difference(box(-.05,-.15,.05,.15))
    with pytest.raises(ValueError):sample(.02,base=base)


def test_invalid_support_and_misaligned_bar_sets():
    with pytest.raises(ValueError):sample(face=box(-1.1,-.2,1.1,.2))
    with pytest.raises(ValueError):sample(.7)
    m,b,c,a,v=inputs();d=dict(c,beam_bar_diameter_mm=25,As_provided=2*pi*25**2/4)
    with pytest.raises(ValueError):common_joint_paths(box(-1,-1,1,1),box(-.3,-.25,.3,.25),a,v,b,b,c,d,.05,m,pad_h_m=.5,pad_cover_m=.05)


def test_face_actions_preserve_original_uniform_weight_and_equilibrium():
    a=[-3.,-4.,-5.,-6.,-7.,-8.];L=4.;w=2.
    x=L;n,vy,vz,t,my,mz=a;b=[-n,-vy,-vz+w*x,-t,-my-vz*x+w*x*x/2,-mz+vy*x]
    r=dict(end_A=a,end_B=b,span_m=L,uniform_weight_kN_m=w)
    assert face_actions(r,'A',.25)==pytest.approx([3.,4.,5.5,6.,8.3125,7.])
    assert face_actions(r,'B',3.75)==pytest.approx(face_actions(r,'A',.25))
    r['end_B'][3]+=1
    with pytest.raises(ValueError):face_actions(r,'A',.25)


def test_differential_bond_uses_concomitance_not_independent_maxima():
    p=sample()['paths'];m=Materials(fck=30)
    s=[dict(case='1',lo_A=[100]*4,hi_A=[110]*4,lo_B=[90]*4,hi_B=[100]*4),dict(case='2',lo_A=[-100]*4,hi_A=[-90]*4,lo_B=[-110]*4,hi_B=[-100]*4)]
    q=differential_bond(p,s,['1','2'],m)
    assert q['passed'] and q['variant_count']==2
    assert all(x['force_change_kN']==pytest.approx(20*pi*20**2/4/1000) for x in q['bars'])
    s[1]['lo_B']=[-400]*4
    assert not differential_bond(p,s,['1','2'],m)['passed']
    with pytest.raises(ValueError):differential_bond(p,s,['1','2','3'],m)
    with pytest.raises(ValueError):differential_bond(p,s+[s[0]],['1','2'],m)


def test_curved_length_not_credited_to_differential_bond():
    m=Materials(fck=30);p=sample(.02)['paths'];s=[dict(case='a',lo_A=[5]*4,hi_A=[10]*4,lo_B=[-5]*4,hi_B=[0]*4)]
    q=differential_bond(p,s,['a'],m);p[0]['arc_mm']+=1000
    assert differential_bond(p,s,['a'],m)['bars'][0]['bond_screen_kN']==pytest.approx(q['bars'][0]['bond_screen_kN'])


def test_signed_steel_intervals_respect_tension_and_compression():
    m,b,c,*_=inputs();lo,hi=stress_intervals(b,c,.05,m,[30,0,0,0,0,0]);assert np.min(lo)>0 and np.allclose(lo,hi)
    lo,hi=stress_intervals(b,c,.05,m,[-30,0,0,0,0,0]);assert np.max(hi)<0


def test_receiving_prism_never_bridges_gap_or_credits_outside_geometry():
    m,b,c,a,v=inputs(.01)
    q=common_joint_paths(box(-1,-1,1,1),box(-.3,-.25,.3,.25),a,v,b,b,c,c,.05,m,pad_h_m=.5,pad_cover_m=.05,domain='receiving_prism')
    assert q['distance_A_m']>q['support_distance_A_m'] and q['distance_B_m']>q['support_distance_B_m']
    assert all(p['straight_mm']>1500 for p in q['paths'])
    with pytest.raises(ValueError):common_joint_paths(box(-1,-1,1,1).difference(box(-.1,-.3,.1,.3)),box(-.3,-.25,.3,.25),a,v,b,b,c,c,.05,m,pad_h_m=.5,pad_cover_m=.05,domain='receiving_prism')


def test_bond_rejects_duplicate_bar_or_missing_stress():
    from copy import deepcopy
    p=sample()['paths'];m=Materials(fck=30);s=[dict(case='1',lo_A=[0]*4,hi_A=[1]*4,lo_B=[0]*4,hi_B=[1]*4)]
    q=deepcopy(p);q[0]['bar_B']=q[1]['bar_B']
    with pytest.raises(ValueError):differential_bond(q,s,['1'],m)
    s[0]['hi_B']=[1]*3
    with pytest.raises(ValueError):differential_bond(p,s,['1'],m)


def test_whole_pad_balance_includes_contact_and_third_beam():
    from footingsec7.joint_pad_wrench import whole_pad_balance
    from copy import deepcopy
    r=dict(case='101',kind='ELU',status='VERIFICAR',nodal_equilibrium={'status':'EQUILIBRIO_NODAL_LIVRE_CONFORME'},horizontal_audit={'punching_mesh':{'P':[[1,2,3,4]]}},
        pads=[dict(name='P',N_applied_kN=10,R_soil_kN=16)],applied_loads=[dict(node=1,pad='P',x_m=0.,y_m=0.,source='PILAR',Hx_kN=1.,Hy_kN=0.,N_kN=10.,Mx_kNm=2.,My_kNm=0.,Mz_kNm=0.)],
        contact_points=[dict(node=i+1,pad='P',x_m=x,y_m=y,soil_Rx_kN=-.25,soil_Ry_kN=0.,soil_R_kN=4.) for i,(x,y) in enumerate([(0.,0.),(1.,0.),(1.,1.),(0.,1.)])],beam_actions=[])
    for i in range(3):r['beam_actions'].append(dict(name=f'B{i}',start='P',end='Q',internal_rib=False,global_A=[0.,0.],global_force_A=[0.,0.,2.,2.,-8/3,1/6]))
    # Sum: Fz=16-10-6=0; Mx=8-2-6=0; My=-8+8=0;
    # Mz=0.5-0.5=0. Every incident beam is mandatory.
    a=whole_pad_balance(r,'P',(0.,0.),['B0/A','B1/A','B2/A']);assert a['passed'] and len(a['incident_beams'])==3
    r2=deepcopy(r);r2['beam_actions'].pop()
    with pytest.raises(ValueError):whole_pad_balance(r2,'P',(0.,0.),['B0/A','B1/A','B2/A'])
    r['beam_actions'][0]['global_force_A'][2]+=1
    assert not whole_pad_balance(r,'P',(0.,0.),['B0/A','B1/A','B2/A'])['passed']
