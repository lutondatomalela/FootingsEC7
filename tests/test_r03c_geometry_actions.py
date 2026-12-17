import numpy as np
import pytest
from shapely.geometry import box
from footingsec7.r03c_geometry import group_plates, mesh_component, Transfer
from footingsec7.r03c_actions import Source, catalogue_sources, distribute


def pad(x,y=0,h=.6,B=2,L=2,angle_deg=0):
    return dict(x=x,y=y,h=h,B=B,L=L,angle_deg=angle_deg)


def test_union_thickness_and_shift():
    pads={'A':pad(0),'B':pad(1,h=.85),'C':pad(6)}
    groups=group_plates(pads,[['A','B']]);assert groups==[['C'],['A','B']]
    m=mesh_component(pads,groups,['A','B','C'],step=.3,refinement=box(-.2,-.5,.4,.5),grid_shift=(.01,-.02))
    assert m.area.sum()==pytest.approx(10,abs=1e-6)
    assert m.area@m.thickness==pytest.approx(6+4*.25,abs=1e-6)
    assert np.all(m.area>0)


def test_separate_overlap_rejected():
    with pytest.raises(ValueError,match='Overlapping'):
        mesh_component({'A':pad(0),'B':pad(1)},[['A'],['B']],['A','B'],step=.3)


def test_disconnected_join_rejected():
    with pytest.raises(ValueError,match='Disconnected'):
        mesh_component({'A':pad(0),'B':pad(5)},[['A','B']],['A','B'],step=.3)


def test_partial_join_rejected():
    with pytest.raises(ValueError,match='Partial'):
        mesh_component({'A':pad(0),'B':pad(1)},[['A','B']],['A'],step=.3)


def test_shift_rejected():
    with pytest.raises(ValueError,match='inverts'):
        mesh_component({'A':pad(0),'B':pad(1)},[['A','B']],['A','B'],step=.3,grid_shift=(.8,0))


def test_distributed_beam_and_rigid_modes():
    m=mesh_component({'A':pad(0),'B':pad(5)},[['A'],['B']],['A','B'],step=.3)
    b=Transfer(m).beam('A','B',[[0,0],[5,0]],b=.4,h=.6)
    assert b['clear_length']==pytest.approx(3)
    for x in b['interface']:
        assert x['edge_length_m']==pytest.approx(.4)
        assert len(x['blocks'])>2
        assert np.sum([a['B'][2][2] for a in x['blocks']])==pytest.approx(1)


def test_beam_crossing_third_plate_rejected():
    m=mesh_component({'A':pad(0),'B':pad(6),'C':pad(3)},[['A'],['B'],['C']],['A','B','C'],step=.3)
    with pytest.raises(ValueError,match='intersects'):
        Transfer(m).beam('A','B',[[0,0],[6,0]],b=.4,h=.6)


def test_point_and_line_wrench():
    m=mesh_component({'A':pad(0,angle_deg=27)},[['A']],['A'],step=.3)
    t=Transfer(m);v=np.array([[20,-10,-300,4,8,-2],[3,12,-200,8,-2,7]])
    sources=[Source('A','P',(.2,.3),None,v),Source('A','W',(-.4,.1),(.5,.2),v)]
    F,ev=distribute(t,sources,2)
    assert np.allclose(F.sum(1),2*v)
    assert max(x['max_wrench_error'] for x in ev)<1e-10
    with pytest.raises(ValueError):t.weights((3,4))
    with pytest.raises(ValueError):t.weights((0,0),(3,4))


def test_catalogue_explicit_conventions():
    e={'A':dict(kind='isolated',nodes=['P'],geometry=dict(column_offset_x=.3,column_offset_y=.2))}
    rows=[dict(node='P',case='1',active=True,FX=1,FY=2,FZ=3,MX=4,MY=5,MZ=6)]
    q=catalogue_sources(e,{'A':pad(5,angle_deg=90)},rows,['1'],action_reference_policy='footing_top')[0]
    assert q.start==pytest.approx((4.8,.3));assert q.actions.tolist()==[[-1,-2,-3,4,-5,-6]]
    with pytest.raises(ValueError):catalogue_sources(e,{'A':pad(5)},rows,['1'],action_reference_policy='base')
    with pytest.raises(ValueError):catalogue_sources(e,{'A':pad(5)},rows*2,['1'],action_reference_policy='footing_top')


def test_line_segments_share_id_without_double_count():
    w=[dict(x1=-1,y1=0,x2=0,y2=0,source_id='W'),dict(x1=0,y1=0,x2=1,y2=0,source_id='W')]
    z=[dict(case='1',Hx_per_m=0,Hy_per_m=0,N_per_m=100,Mx_per_m=0,My_per_m=0,Mz_per_m=0)]
    e={'A':dict(kind='strip',extended=dict(walls=w,core_line_cases={'W':z}))}
    q=catalogue_sources(e,{'A':pad(0)},[],['1'],action_reference_policy='footing_top')
    assert sum(x.actions[0,2] for x in q)==-200
    w.append(w[0].copy())
    with pytest.raises(ValueError,match='Duplicated'):catalogue_sources(e,{'A':pad(0)},[],['1'],action_reference_policy='footing_top')


def test_registry_components_and_standalone():
    from footingsec7.r03c_registry import read_registry
    def isolated(name,node,offset=0):
        return dict(kind='isolated',name=name,nodes=[node],geometry=dict(B=2,L=2,h=.6,column_offset_x=offset,column_offset_y=0))
    def member(name,x):
        return dict(name=name,**pad(x),Ecm_MPa=33000,nu=.2,ks_kN_m3=16000)
    net=dict(kind='network',name='AB',network=dict(members=[member('A',0),member('B',5)],beams=[dict(name='V',start='A',end='B',start_node='1',end_node='2',b=.4,h=.6)]))
    p=dict(foundation_registry=[isolated('A','1'),isolated('B','2'),isolated('C','3',.25),net],node_coordinates={'1':dict(x=0,y=0),'2':dict(x=5,y=0),'3':dict(x=10,y=0)},independent_mef_settings=dict(ks_kN_m3=18000))
    q=read_registry(p)
    assert {tuple(x) for x in q.components}=={('A','B'),('C',)}
    assert q.pads['C']['x']==9.75 and q.pads['C']['ks_kN_m3']==18000
    assert q.beams[0]['axis_xy']==[[0.,0.],[5.,0.]]
    net['network']['members'][0]['h']=.9
    with pytest.raises(ValueError,match='Stale'):read_registry(p)
    net['network']['members'][0]['h']=.6;net['network']['supplemental_nodal_loads']=[{}]
    with pytest.raises(ValueError,match='Unsupported'):read_registry(p)
