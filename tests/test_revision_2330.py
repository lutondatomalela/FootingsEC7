import pytest
from copy import deepcopy
from footingsec7.d_region_geometry import audit_stm_geometry
from footingsec7.data import Materials
from test_d_region_geometry_2328 import fixture
from test_section_trace_2325 import example
from footingsec7.section_trace import recover_local_trace,OK
from footingsec7.convergence_audit import compare_pair
from test_convergence_2211 import state


def test_dual_trace_conserves_full_wrench():
    a,b=example();r=recover_local_trace(a,b,[0,0],[1,0],.8,1)
    assert r['status']==OK,r
    assert r['dual_full_6d']==pytest.approx(r['full_6d'])
    assert r['max_local_edge_m']==pytest.approx(.8)
    assert any(abs(v)>1e-5 for v in r['dual_difference_6d'])
    full=recover_local_trace(a,b,[0,0],[1,0],2.,1)
    assert full['dual_local_6d']==pytest.approx(full['local_6d'])


def test_dual_unknown_components_preserved():
    a,b=example(False);r=recover_local_trace(a,b,[0,0],[1,0],.8,-1)
    assert r['status']==OK and r['dual_local_6d'][0] is None
    assert r['dual_full_6d'][2:5]==pytest.approx(r['full_6d'][2:5])


def test_convergence_requires_local_refinement_and_recovery_agreement():
    a,b=state(),state(8);key='ELU/101/A/particao/traco_local'
    for st,h in ((a,.1),(b,.05)):
        st['local_trace_resolution']={key:h}
        st['groups']['secções físicas'][key+'/Fz']=(100.,'kN','null')
        st['groups']['secções físicas'][key+'/dual/Fz']=(102.,'kN','null')
    assert compare_pair(a,b)['stable']
    b['local_trace_resolution'][key]=.1
    assert not compare_pair(a,b)['stable']
    b['local_trace_resolution'][key]=.05
    b['groups']['secções físicas'][key+'/dual/Fz']=(120.,'kN','null')
    result=compare_pair(a,b)
    assert not result['stable'] and any('P1/dual' in k for k in result['groups']['secções físicas']['blocked'])


def test_cross_group_bar_collision():
    n,ms,ld,g=fixture()
    # Crossing dispersion bar at same z as main tie: different ID but collision.
    g['spreading_zones']=[dict(i='A',j='C',center_xyz=(-.1,0,.2),direction_xyz=(0,1,0),a_mm=40,b_mm=100,H_mm=500,thickness_mm=300,bars=[dict(id='D1',phi_mm=12,start_xyz=(-.1,-.8,0),end_xyz=(-.1,.8,0))])]
    r=audit_stm_geometry(n,ms,ld,Materials(fck=30),**g)
    assert len(r['bar_conflicts'])==2
    assert all(v['clear_mm']==pytest.approx(-14) for v in r['bar_conflicts'])
    assert any('Interferência' in k for k in r['blockers'])


def test_duplicate_bearing_area_even_with_correct_force_sum():
    n,ms,ld,g=fixture();f=g['external_faces']['C'][0];f['force_kN']=(0,0,-50)
    g['external_faces']['C'].append(deepcopy(f))
    r=audit_stm_geometry(n,ms,ld,Materials(fck=30),**g)
    assert any('dupla contabilização' in k for k in r['blockers'])


def test_exact_intersection_boxes_and_touching():
    import numpy as np
    from footingsec7.stm_volume_geometry import box,intersection,contains
    a=box([0,0,0],np.eye(3),[.5,.5,.5]);b=box([.75,0,0],np.eye(3),[.5,.5,.5])
    pts,v=intersection(a,b);assert v==pytest.approx(.25) and contains(a,pts) and contains(b,pts)
    b=box([1,0,0],np.eye(3),[.5,.5,.5]);assert intersection(a,b)[1]==0


def test_nodal_overlap_requires_actual_zone():
    n,ms,ld,g=fixture();r=audit_stm_geometry(n,ms,ld,Materials(fck=30),**g)
    assert r['compression_volume_overlaps'] and r['nodal_volumes_pending']==['A','B','C']
    g['nodal_volumes']={'C':dict(center_xyz=n['C'],dimensions_m=[.02,.02,.02])}
    r=audit_stm_geometry(n,ms,ld,Materials(fck=30),**g)
    assert any('Face da biela' in b for b in r['blockers'])
    assert any('Sobreposição confinada' in b for b in r['blockers'])


def test_nonincident_struts_overlap_rejected():
    n={'A':(-.5,0,0),'B':(.5,0,0),'C':(0,-.5,0),'D':(0,.5,0)}
    ms=[dict(i='A',j='B',N_kN=-10),dict(i='C',j='D',N_kN=-10)]
    g=dict(footprint=[(-1,-1),(1,-1),(1,1),(-1,1)],z_bottom_m=-.5,z_top_m=.5,cover_mm=30,strut_sections=[dict(i=m['i'],j=m['j'],width_m=.1,height_m=.1,transverse_xyz=[0,0,1]) for m in ms],tie_bars=[],external_faces={})
    r=audit_stm_geometry(n,ms,{},Materials(fck=30),**g)
    assert any('Bielas não incidentes' in b for b in r['blockers'])
    assert r['compression_volume_overlaps'][0]['volume_m3']==pytest.approx(.001)


def test_common_stm_topology_solves_all_concomitant_cases():
    from footingsec7.stm_common_topology import solve_common_topology
    n,ms,ld,g=fixture();members=[dict(i=m['i'],j=m['j'],kind='tie' if m['N_kN']>0 else 'strut') for m in ms]
    cases=[]
    for label,f in [('101',1.),('102',1.5)]:
        faces=deepcopy(g['external_faces'])
        for rows in faces.values():
            for row in rows:row['force_kN']=[x*f for x in row['force_kN']]
        cases.append(dict(case=label,detail=dict(volume_wrench_6d_local=[0,0,-100*f,0,0,0],required_boundary_wrench_6d_local=[0,0,100*f,0,0,0]),interior_loads={'C':(0,0,-100*f)},boundary_loads={'A':(0,0,50*f),'B':(0,0,50*f)},external_faces=faces))
    r=solve_common_topology(n,members,g,Materials(fck=30),cases,expected_case_ids=['101','102'])
    assert r['coverage']['variant_identity_ok']
    for f,row in zip([1.,1.5],r['cases']):
        assert [x['N_kN'] for x in row['forces']]==pytest.approx([x['N_kN']*f for x in ms])
        assert row['review']['stm']['equilibrium_ok'] and row['review']['stm']['adverse']==0
    assert 'POR VALIDAR' in r['status']
    assert solve_common_topology(n,members,g,Materials(),cases[:1],expected_case_ids=['101','102'])['status'].startswith('BLOQUEADO')
    cases[1]['boundary_loads']['A']=(0,0,75.1)
    r=solve_common_topology(n,members,g,Materials(),cases,expected_case_ids=['101','102']);assert r['status'].startswith('NÃO OK')


def test_inactive_tie_bars_still_physically_audited():
    n,ms,ld,g=fixture();ms[-1]['N_kN']=0
    r=audit_stm_geometry(n,ms,ld,Materials(fck=30),**g)
    assert r['bar_pairs_checked']==1
    assert r['measured_members'][-1]['area_mm2']>0
