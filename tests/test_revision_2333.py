from copy import deepcopy
from math import pi
import pytest
from shapely.geometry import box
from shapely.ops import unary_union
from footingsec7.data import Materials
from footingsec7.reference_lock import VERSION,CODE_DIGEST
from footingsec7.punching_support_geometry import audit_support_footprint
from footingsec7.punching_audit_merge import merge_support_partitions
from footingsec7.section_biaxial import candidate_bars
from footingsec7.beam_perimeter_catalogue import perimeter_candidates
from footingsec7.beam_longitudinal_reserve import longitudinal_reserve
from footingsec7.network_beam_anchorage import connected_ray_length,screen_end


def parts():
    all_supports=[dict(element=n,node=str(i),geometry=[0.,0.,.4,.4,'rectangular']) for i,n in enumerate(('A','B'))]
    inv=[dict(case='101 C1',kind='ELU',identity='1'),dict(case='102 C1',kind='ELU',identity='2'),dict(case='302',kind='ELS_QP',identity='3')]
    out=[]
    for i,s in enumerate(all_supports):
        rows=[dict(case=r['case'],kind='ELU',details=[dict(element=s['element'],node=s['node'])],d_regions=[],checks=[dict(element=s['element'])],reinforced_checks=[]) for r in inv[:2]]
        out.append(dict(reference_version=VERSION,reference_code_digest=CODE_DIGEST,input_sha256='input',projection_sha256='projection',envelope_sha256='env',inventory=inv,expected_elu=2,partition=dict(count=2,index=i,selected_elements=[s['element']],all_elements=['A','B'],all_supports=all_supports),support_coverage=[dict(s,found=2)],proposals=[dict(element=s['element'],node=s['node'],elu_evaluated=2,elu_total=2,complete=True)],cases=rows))
    return out


def test_merge_exact_support_partitions_keeps_common_candidates():
    out=merge_support_partitions(parts()[::-1]);assert out['fully_evaluated_supports']==2 and out['all_supports_with_evaluable_contours']
    assert len(out['cases'])==2 and all(len(c['details'])==2 for c in out['cases'])
    assert len(out['proposals'])==2


@pytest.mark.parametrize('bad', ['missing_part','duplicate_part','mixed_projection','missing_variant','duplicate_detail','fake_found','missing_proposal','wrong_selection'])
def test_merge_rejects_incomplete_or_incompatible_partitions(bad):
    p=parts()
    if bad=='missing_part':p.pop()
    elif bad=='duplicate_part':p[1]=deepcopy(p[0])
    elif bad=='mixed_projection':p[1]['projection_sha256']='other'
    elif bad=='missing_variant':p[1]['cases'].pop()
    elif bad=='duplicate_detail':p[1]['cases'][0]['details']*=2
    elif bad=='fake_found':p[1]['support_coverage'][0]['found']=1
    elif bad=='missing_proposal':p[1]['proposals']=[]
    else:p[1]['partition']['selected_elements']=['A']
    with pytest.raises(ValueError):merge_support_partitions(p)


def test_coverage_reports_unrecoverable_support_without_approval():
    p=parts();p[1]['support_coverage'][0]['found']=0;p[1]['proposals']=[]
    for c in p[1]['cases']:c['details']=[]
    v=merge_support_partitions(p);assert v['fully_evaluated_supports']==1 and not v['all_supports_with_evaluable_contours']


def test_bearing_footprint_distinguishes_partial_center_outside_and_complete():
    p=box(-1,-1,1,1)
    a=audit_support_footprint(p,(.9,0,.4,.3,'rectangular'))
    assert a['center_inside'] and not a['contained'] and a['outside_fraction']==pytest.approx(.25)
    b=audit_support_footprint(p,(1.05,0,.4,.3,'rectangular'));assert not b['center_inside'] and b['outside_fraction']==pytest.approx(.625)
    assert audit_support_footprint(p,(0,0,.4,.3,'rectangular'))['contained']


def test_circular_bearing_footprint_partial_overlap_not_clipped_to_resistance():
    r=audit_support_footprint(box(-1,-1,1,1),(1,0,.4,.4,'circular'))
    assert not r['contained'] and r['outside_fraction']==pytest.approx(.5)
    with pytest.raises(ValueError):audit_support_footprint(box(-1,-1,1,1),(0,0,.4,.3,'circular'))


def candidate():
    return dict(beam_bar_diameter_mm=20,beam_stirrup_diameter_mm=10,beam_stirrup_spacing_mm=150,As_provided=4*pi*20**2/4,d_mm=580,Asw_s_provided_mm2_mm=1.57,bars='4Ø20 por face')


def test_perimeter_bars_do_not_duplicate_corners_and_torsion_demand_conserved():
    mat=Materials(fck=30);b={'b':.5,'h':.65};c=dict(candidate(),beam_side_bars_per_face=1);bars=candidate_bars(b,c,.05,mat)
    assert len(bars)==10 and len(set(tuple(x[:2]) for x in bars))==10
    r=longitudinal_reserve(b,c,.05,mat,[0,0,0,20,0,0],dict(bar_centroids_yz_mm2=bars,checks=[dict(equilibrium_ok=True,strain_domain_ok=True,steel_compression_MPa=[0.]*len(bars))]))
    assert r['spacing_ok'] and sum(r['torsion_per_bar_mm2'])==pytest.approx(r['torsion_area_mm2'])
    assert r['passed']


def test_perimeter_catalogue_keeps_base_area_and_charges_side_bars():
    mat=Materials(fck=30);b={'b':.5,'h':.65};c=candidate();rows=perimeter_candidates(b,[c],.05,mat)
    assert rows and rows[0]['beam_side_bars_per_face']==1 and rows[0]['As_provided']==c['As_provided']
    assert rows[0]['As_longitudinal_total_mm2']==pytest.approx(2*c['As_provided']+2*pi*20**2/4)
    with pytest.raises(ValueError):candidate_bars(b,dict(c,beam_side_bars_per_face=20),.05,mat)


def test_ray_does_not_count_concrete_beyond_reentrant_gap():
    # Two disconnected pieces or a non-convex connected polygon with a gap
    # along the ray: the far piece cannot serve as straight anchorage.
    p=unary_union([box(0,0,1,1),box(2,0,3,1),box(0,.8,3,1)])
    assert connected_ray_length(p,(.5,.5),(1.,0.))==pytest.approx(.5)
    assert connected_ray_length(p,(1.5,.5),(1.,0.))==0


def test_straight_end_uses_far_face_and_preserves_no_approval():
    b={'b':.5,'h':.65};c=candidate();m=Materials(fck=30);poly=box(-3,-1,3,1);face=box(-.2,-.2,.2,.2)
    v=screen_end(poly,(0.,0.),(1.,0.),'B',b,c,m,beam_cover_m=.05,pad_cover_m=.05,pad_h_m=.65,support_face=face)
    assert v['passed'] and v['minimum_beyond_face_mm']==pytest.approx(2740.) and v['status'].endswith('POR VERIFICAR')
    q=screen_end(poly,(0.,0.),(1.,0.),'B',b,c,m,beam_cover_m=.05,pad_cover_m=.05,pad_h_m=.65)
    assert not q['passed'] and q['minimum_beyond_face_mm'] is None
    u=screen_end(poly,(0.,0.),(1.,0.),'B',b,c,m,beam_cover_m=.05,pad_cover_m=.05,pad_h_m=.2,support_face=face)
    assert not u['passed'] and u['minimum_from_node_mm']==0
