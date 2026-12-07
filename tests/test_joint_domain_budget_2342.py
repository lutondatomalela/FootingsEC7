import numpy as np
import pytest
from shapely.geometry import box
from footingsec7.joint_domain_budget import union_geometry,wrench_at_origin

def stub(name='B',p=(0,0),q=(1,0),b=.4,h=.5):
    return dict(id=name,node_xy_m=p,cut_xy_m=q,width_m=b,height_m=h)

def test_union_same_height():
    r=union_geometry(box(-.5,-.5,.5,.5),[stub()],.5)
    assert r['pad_volume_m3']==pytest.approx(.5)
    assert r['gross_stub_volume_m3']==pytest.approx(.2)
    assert r['outside_volume_m3']==pytest.approx(.1)
    assert r['duplicate_volume_m3']==pytest.approx(.1)
    assert r['duplicate_first_moments_m4']==pytest.approx([.025,0])
    assert r['union_volume_m3']==pytest.approx(.6)
    assert r['all_ports_unique']

def test_two_overlapping_stubs():
    r=union_geometry(box(-.5,-.5,.5,.5),[stub(),stub('C',q=(0,1))],.5)
    assert r['duplicate_volume_m3']==pytest.approx(.2)
    assert r['union_volume_m3']==pytest.approx(.7)
    assert r['all_ports_unique']

def test_overlap_outside_and_occluded_cut():
    r=union_geometry(box(-.5,-.5,.5,.5),[stub(),stub('C',q=(1.5,0))],.5)
    assert r['duplicate_volume_m3']==pytest.approx(.3)
    assert r['union_volume_m3']==pytest.approx(.7)
    assert not r['all_ports_unique']

def test_coincident_cuts_not_unique():
    r=union_geometry(box(-.5,-.5,.5,.5),[stub(),stub('C')],.5)
    assert not r['all_ports_unique']

def test_oblique_corner():
    r=union_geometry(box(-.5,-.5,.5,.5),[stub(q=(1,1))],.5)
    assert r['all_ports_unique'];assert r['gross_combined_volume_m3']-r['union_volume_m3']==pytest.approx(r['duplicate_volume_m3'])

def test_origin_transport():
    r=wrench_at_origin([1,2,-3,4,5,6],[1,2,3],[0,0,0]);assert r==pytest.approx(np.r_[[1,2,-3],np.array([4,5,6])+np.cross([1,2,3],[1,2,-3])])

@pytest.mark.parametrize('bad',[stub(h=.6),stub(q=(0,0)),stub(p=(2,0),q=(3,0)),stub(b=0),stub(b=float('nan'))])
def test_reject(bad):
    with pytest.raises(ValueError):union_geometry(box(-.5,-.5,.5,.5),[bad],.5)

def test_repeated_id():
    with pytest.raises(ValueError):union_geometry(box(-.5,-.5,.5,.5),[stub(),stub()],.5)

@pytest.mark.parametrize('w,xyz,origin',[([0]*5,[0]*3,[0]*3),([0]*6,[0]*2,[0]*3),([float('nan')]*6,[0]*3,[0]*3)])
def test_reject_wrench(w,xyz,origin):
    with pytest.raises(ValueError):wrench_at_origin(w,xyz,origin)

# Full free-body fixture: three-dimensional force with an exact point moment
# and a uniform weight on one stub. A nonzero horizontal soil reaction makes
# the independent moment-reference diagnostic observable.
def _budget_fixture():
    from footingsec7.joint_entry_actions import recover_entry_action
    from footingsec7.joint_domain_budget import wrench_at_origin
    a=np.array([0.,0.,0.,0.,0.,0.]); b=np.array([0.,0.,8.,0.,8.,0.]);
    beam=dict(name='B',start='P',end='Q',internal_rib=False,global_A=[0.,0.],global_B=[2.,0.],span_m=2.,uniform_weight_kN_m=4.,end_A=a.tolist(),end_B=b.tolist(),global_force_A=a.tolist(),global_force_B=b.tolist())
    # F = (2,-3,-10), column moment = 0; soil force opposite at centre.
    raw=dict(status='VERIFICAR',case='302',kind='ELS_QP',nodal_equilibrium={'status':'EQUILIBRIO_NODAL_LIVRE_CONFORME'},horizontal_audit={'punching_mesh':{'P':[[1]]}},
        contact_points=[dict(pad='P',node=1,x_m=0.,y_m=0.,soil_R_kN=10.,soil_Rx_kN=-2.,soil_Ry_kN=3.)],
        applied_loads=[dict(pad='P',source='REACAO_NODAL:1',node=1,x_m=0.,y_m=0.,Hx_kN=2.,Hy_kN=-3.,N_kN=10.,Mx_kNm=0.,My_kNm=0.,Mz_kNm=0.)],
        beam_actions=[beam],pads=[dict(name='P',N_applied_kN=10.,R_soil_kN=10.)])
    cfg=dict(name='P',x=0.,y=0.,B=1.,L=1.,h=.5,angle_deg=0.)
    geo=dict(B=1.,L=1.,h=.5,bx=.2,ly=.2,c_nom=.075,column_shape='rectangular',column_offset_x=0.,column_offset_y=0.)
    specs={'B':dict(name='B',start='P',end='Q',b=.4,h=.5)}
    return raw,geo,cfg,specs

def test_enlarged_freebody():
    from footingsec7.joint_domain_budget import audit_joint_budget
    raw,geo,cfg,specs=_budget_fixture();r=audit_joint_budget(raw,'P',geo,cfg,specs)
    assert r['discrete_balance_ok']
    assert r['enlarged_residual_6d']==pytest.approx([0]*6)
    assert r['overlap_weight_diagnostic']['removed_duplicate_weight_kN']==pytest.approx(2.)
    assert r['overlap_weight_diagnostic']['correction_6d_at_origin']==pytest.approx([0,0,2,0,-.5,0])
    assert r['soil_reference_diagnostic']['change_in_moment_kNm']==pytest.approx([.75,.5,0])
    assert r['ec2_design_eligibility']=='NÃO'

@pytest.mark.parametrize('fault',['load','beam','geometry'])
def test_budget_rejects_bad_reference(fault):
    from footingsec7.joint_domain_budget import audit_joint_budget
    raw,geo,cfg,specs=_budget_fixture()
    if fault=='load':raw['applied_loads'][0]['N_kN']=11.
    elif fault=='beam':specs['B']['end']='R'
    else:geo['h']=.8
    with pytest.raises(ValueError):audit_joint_budget(raw,'P',geo,cfg,specs)
