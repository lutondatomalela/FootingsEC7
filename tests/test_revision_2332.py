import pytest
from math import pi
from footingsec7.data import Materials
from footingsec7.reference_lock import VERSION,CODE_DIGEST,require_reference
from footingsec7.section_biaxial import candidate_bars
from footingsec7.beam_longitudinal_reserve import longitudinal_reserve


def test_reference_lock_rejects_mixed_version_and_modified_code():
    require_reference(VERSION,CODE_DIGEST)
    with pytest.raises(ValueError,match='referência incompatível'):require_reference('2.1.31-candidate',CODE_DIGEST)
    with pytest.raises(ValueError,match='referência incompatível'):require_reference(VERSION,'0'*64)


def fixture(stress=0.):
    mat=Materials(fck=30);beam={'b':.5,'h':.65};candidate={'beam_bar_diameter_mm':20,'beam_stirrup_diameter_mm':10,'As_provided':4*pi*20**2/4,'d_mm':580.,'Asw_s_provided_mm2_mm':1.57}
    bars=candidate_bars(beam,candidate,.05,mat)
    biaxial={'bar_centroids_yz_mm2':bars,'checks':[dict(equilibrium_ok=True,strain_domain_ok=True,steel_compression_MPa=[stress]*len(bars))]}
    return beam,candidate,.05,mat,biaxial


def test_torsion_allocation_conserves_area_and_corners_share_reserve():
    b,c,cover,mat,r=fixture();v=longitudinal_reserve(b,c,cover,mat,[0,0,0,20,0,0],r)
    assert sum(v['torsion_per_bar_mm2'])==pytest.approx(v['torsion_area_mm2'])
    assert sum(v['shear_per_bar_mm2'])==0
    assert len(v['faces'])==4
    assert sum(len(f['bar_indices']) for f in v['faces'])==len(r['bar_centroids_yz_mm2'])+4
    assert not v['spacing_ok'] # side faces contain only the corner bars at 510 mm
    assert not v['passed']


def test_shear_added_both_directions_and_both_faces():
    b,c,cover,mat,r=fixture();v=longitudinal_reserve(b,c,cover,mat,[0,15,20,0,0,0],r)
    from footingsec7.foundation import concrete_properties
    fyd=concrete_properties(mat)['fyd'];assert sum(v['shear_per_bar_mm2'])==pytest.approx(2*(15+20)*1000/fyd)
    assert v['torsion_area_mm2']==0 and v['spacing_ok'] and v['complete']


@pytest.mark.parametrize('sign',[-1,1])
def test_no_reserve_credit_for_steel_already_mobilised(sign):
    from footingsec7.foundation import concrete_properties
    fyd=concrete_properties(Materials(fck=30))['fyd'];b,c,cover,mat,r=fixture(sign*fyd)
    v=longitudinal_reserve(b,c,cover,mat,[0,15,20,0,0,0],r)
    assert not v['passed'];assert sum(v['checks'][0]['reserve_mm2'])==pytest.approx(0.)
    assert v['checks'][0]['sum_shortage_mm2']==pytest.approx(v['additional_shear_area_mm2'])


def test_biaxial_unproven_cannot_produce_favourable_reserve():
    b,c,cover,mat,r=fixture();r['checks'][0]['equilibrium_ok']=False
    v=longitudinal_reserve(b,c,cover,mat,[0,0,0,0,0,0],r)
    assert not v['complete'] and not v['passed']


def test_normal_postprocessing_retains_recovered_actions_and_no_integral_approval():
    from types import SimpleNamespace
    from footingsec7.beam_longitudinal_reserve import attach_beam_interaction
    b,c,cover,mat,_=fixture();b['name']='V';c.update(element='V',section='Viga — ambos os lados');p=SimpleNamespace(geometry=SimpleNamespace(c_nom=cover),materials=mat)
    a=[0.,0.,0.,0.,10.,0.];case=SimpleNamespace(case='101 C1',kind='ELU',status='VERIFICAR',beam_actions=[dict(name='V',span_sections=[dict(section='A',x_m=0.,actions=a)])],horizontal_audit={})
    r=SimpleNamespace(cases=[case],design_screen=[c]);attach_beam_interaction(r,{'beams':[b]},p)
    row=case.horizontal_audit['beam_interaction_reserve'][0]
    assert row['actions']==a and row['nm_satisfied'] and row['status'].endswith('POR VERIFICAR')
    case.beam_actions[0]['span_sections']=[];attach_beam_interaction(r,{'beams':[b]},p)
    assert case.horizontal_audit['beam_interaction_reserve'][0]['status']=='POR VERIFICAR'


def test_catalogue_keeps_original_favourable_first_candidate():
    from footingsec7.network_beam_search import choose_beam_candidate
    from footingsec7.data import ProjectData
    p=ProjectData();a=[[0.,0.,20.,0.,10.,0.]]
    args=(a,a,a,.45,.5,.075,p.geometry,p.materials)
    selected=choose_beam_candidate(*args)
    catalogue=choose_beam_candidate(*args,return_catalogue=True)
    assert catalogue and catalogue[0]==selected
    assert all(c['screen_utilization']<=1+1e-9 for c in catalogue)
