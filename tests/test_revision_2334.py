from copy import deepcopy
from math import pi
import numpy as np
import pytest
from shapely.geometry import box
from footingsec7.data import Materials
from footingsec7.foundation import concrete_properties
from footingsec7.beam_anchorage_detail import end_demands, detail_end, audit_candidate_assembly, _required
from footingsec7.network_beam_anchorage import screen_end


def inputs():
    m=Materials(fck=30);b=dict(b=.5,h=.5)
    c=dict(beam_bar_diameter_mm=20,beam_stirrup_diameter_mm=10,beam_stirrup_spacing_mm=150,As_provided=2*pi*20**2/4,d_mm=420,Asw_s_provided_mm2_mm=1.57,bars='2Ø20 por face')
    return m,b,c


def sample(tension=100.,compression=10.,length=1.,face=True):
    m,b,c=inputs();g=screen_end(box(-length,-1,length,1),(0.,0.),(1.,0.),'B',b,c,m,beam_cover_m=.05,pad_cover_m=.05,pad_h_m=.5,support_face=box(-.2,-.2,.2,.2) if face else None)
    d=dict(complete=True,bars=[dict(v,tension_MPa=tension,compression_MPa=compression,tension_case={'case':'101'},compression_case={'case':'102'}) for v in g['bars']]);return m,g,d


def test_anchorage_stress_envelope_preserves_states():
    m,b,c=inputs();states=[('101',[30,0,0,0,0,0]),('102',[-30,0,0,0,0,0])];v=end_demands(b,c,.05,m,states)
    assert v['complete'] and v['variant_count']==2
    for r in v['bars']:
        assert r['tension_MPa']>0 and r['compression_MPa']>0
        assert r['tension_case']['case']=='101' and r['compression_case']['case']=='102'
    with pytest.raises(ValueError):end_demands(b,c,.05,m,[states[0],states[0]])


def test_torsion_shear_demand_not_omitted_at_endpoint():
    m,b,c=inputs();b=dict(b=.48,h=.48);c['d_mm']=400;z=end_demands(b,c,.05,m,[('101',[0,0,0,0,0,0])]);v=end_demands(b,c,.05,m,[('101',[0,1,1,1,0,0])])
    assert z['complete'] and v['complete']
    assert all(r['tension_MPa']>a['tension_MPa'] for r,a in zip(v['bars'],z['bars']))


def test_unqualified_action_blocks_entire_end():
    m,b,c=inputs();d=end_demands(b,c,.05,m,[('101',[30,0,0,0,0,0]),('102',[1e8,0,0,0,0,0])]);assert not d['complete'] and d['invalid'][0]['case']=='102'
    _,g,_=sample();assert not detail_end(g,d,m,pad_h_m=.5,pad_cover_m=.05)['arrangement_found']


def test_force_based_straight_length_uses_minimum_and_governing_stress():
    m,g,d=sample();r=detail_end(g,d,m,pad_h_m=.5,pad_cover_m=.05)
    assert r['arrangement_found'] and all(q['path']['kind']=='reta' for q in r['bars'])
    assert r['bars'][0]['tension_required_mm']==pytest.approx(_required(20,m,100))
    assert _required(20,m,0)==200
    assert _required(20,m,100)<_required(20,m,concrete_properties(m)['fyd'])


def test_no_reference_face_or_bar_identity_mismatch():
    m,g,d=sample(face=False);assert not detail_end(g,d,m,pad_h_m=.5,pad_cover_m=.05)['arrangement_found']
    m,g,d=sample();d['bars'][0]['centroid_z_mm']+=1
    with pytest.raises(ValueError):detail_end(g,d,m,pad_h_m=.5,pad_cover_m=.05)


def test_bend_path_fits_prism_and_counts_compression_only_on_straight():
    m,g,d=sample(tension=175.,length=.65)
    # All but the first bar require a short straight continuation.
    for r in d['bars'][1:]:r['tension_MPa']=40
    r=detail_end(g,d,m,pad_h_m=.5,pad_cover_m=.05)
    assert r['arrangement_found'];q=r['bars'][0];p=q['path'];assert p['kind']=='dobra90'
    assert p['mandrel_mm']>=7*20 and p['tail_mm']>=100
    assert p['straight_mm']>=q['compression_required_mm']-1e-8 and p['length_mm']>=q['tension_required_mm']-1e-8
    xyz=np.array(p['axis_mm']);assert abs(xyz[:,2]).max()<=190+1e-8
    assert xyz[:,0].max()<=g['bars'][0]['node_to_limit_mm']+1e-8
    # Compression cannot be developed with the curved part or tail.
    d['bars'][0]['compression_MPa']=175.;q=detail_end(g,d,m,pad_h_m=.5,pad_cover_m=.05)
    assert not q['arrangement_found']


def test_bend_search_never_credits_independent_overlapping_paths():
    m,g,d=sample(tension=175.,length=.65)
    r=detail_end(g,d,m,pad_h_m=.5,pad_cover_m=.05,max_trials=1)
    assert not r['arrangement_found']
    if r.get('trials'):assert r['trial_limit_reached']


def test_assembly_finds_cross_beam_extension_and_keeps_coverage_gaps():
    m,b,c=inputs();ends=[];actions=[dict(name='V1',global_A=[-2.,0.],global_B=[0.,0.]),dict(name='V2',global_A=[.3,-1.],global_B=[.3,1.]),dict(name='V3',global_A=[3.,0.],global_B=[5.,0.])]
    for a in actions[:2]:
        A,B=np.asarray(a['global_A']),np.asarray(a['global_B']);axis=B-A
        for s,P in [('A',A),('B',B)]:
            v=screen_end(box(-5,-5,5,5),P,axis,s,b,c,m,beam_cover_m=.05,pad_cover_m=.05,pad_h_m=.5,support_face=box(P[0]-.2,P[1]-.2,P[0]+.2,P[1]+.2))
            d=dict(complete=True,bars=[dict(r,tension_MPa=100,compression_MPa=10,tension_case={},compression_case={}) for r in v['bars']]);v['detail_screen']=detail_end(v,d,m,pad_h_m=.5,pad_cover_m=.05)
            v.update(beam=a['name'],member='S');ends.append(v)
    q=audit_candidate_assembly(ends,actions,m);assert q['clashes'] and q['beams_without_candidates']==['V3']
    assert 'INCOMPLETA' in q['status']
    with pytest.raises(ValueError):audit_candidate_assembly(ends[:-1],actions,m)
