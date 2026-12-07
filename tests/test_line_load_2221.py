import numpy as np
import pytest
from footingsec7.line_load_integration import line_mesh
from footingsec7.foundation_network import NetworkError, NetworkPad, NetworkLoad
from footingsec7.network_opensees3d import (_rect_mesh, _spatial_nodal_equivalents,
    _verify_source_nodal_transfer, NetworkSpatialAction, solve_network_opensees)
from footingsec7.partition_audit import complementary_plans, review_partitions


def cells(n=8):
    return [[(i,0),(i+1,0),(i+1,1),(i,1)] for i in range(n)]

@pytest.mark.parametrize('reverse',[False,True])
@pytest.mark.parametrize('y',[0.,.37,1.])
def test_exact_uniform_line_across_eight_cells(y,reverse):
    q=cells();a,b=(0.,y),(8.,y)
    if reverse:a,b=b,a
    points=line_mesh(a,b,q)
    assert {i for i,_,_ in points}==set(range(8))
    assert sum(w for _,_,w in points)==pytest.approx(1.)
    for i in range(8):
        n=sum((w*s for j,s,w in points if j==i),np.zeros(4))
        assert n==pytest.approx(np.array([1-y,1-y,y,y])/16)


def test_shared_edge_not_duplicated_and_hole_rejected():
    q=cells(4);q+=[[(x,y+1) for x,y in a] for a in q]
    points=line_mesh((0,1),(4,1),q)
    assert sum(w for _,_,w in points)==pytest.approx(1.)
    assert {i for i,_,_ in points}==set(range(4))
    with pytest.raises(NetworkError,match='não coberto'):
        line_mesh((0,.5),(4,.5),[q[0],q[2],q[3]])


def test_real_line_transfer_and_complementary_partition():
    pytest.importorskip('openseespy.opensees')
    p=NetworkPad('W',0.,0.,4.,2.,15000.,h=.5)
    src=[NetworkSpatialAction('W','101','ELU','WALL','line',640.,x1=-1.75,y1=0.,x2=1.75,y2=0.),NetworkSpatialAction('W','101','ELU','WEIGHT','area',160.)]
    plan=dict(member='W',id='section',origin_global=[0.,0.],normal_global=[1.,0.],side=1,strip_width_m=.4,strip_length_m=.4,location='face')
    r=solve_network_opensees('W',[p],[],[NetworkLoad('W','101','ELU',800.)],spatial_actions=src,self_weight_factor=0,nx=8,ny=8,recover_plate_sections=True,allow_independent=True,discrete_strip_plans=complementary_plans([plan],[p]),conform_local_strips=True)
    c=r.cases[0];assert c.status=='VERIFICAR',c.reason
    rows=review_partitions(c.horizontal_audit['discrete_strip_patches'])
    assert rows[0]['status']=='EQUILÍBRIO COMPLEMENTAR — POR VERIFICAR',rows
    assert abs(rows[0]['head_negative_6d'][2])<1e-6
    assert all(v['head_flux']['crossing_line_sources']==1 for v in c.horizontal_audit['discrete_strip_patches'])
    loads=[v for v in c.applied_loads if v['source']=='WALL']
    assert len({v['shell_tag'] for v in loads})>=8
    assert sum(v['N_kN'] for v in loads)==pytest.approx(640.)
    assert sum(v['N_kN']*v['x_m'] for v in loads)==pytest.approx(0.,abs=1e-8)


def test_source_identity_duplicate_labels_cannot_hide_opposite_errors():
    p=NetworkPad('W',0.,0.,4.,2.,15000.,h=.5)
    nodes,quads,*_=_rect_mesh([p],8,8)
    src=[NetworkSpatialAction('W','101','ELU','same','line',100.,x1=-1.,y1=0.,x2=1.,y2=0.) for _ in range(2)]
    _,rows=_spatial_nodal_equivalents([p],nodes,quads,src)
    _verify_source_nodal_transfer([p],src,rows)
    a=next(r for r in rows if r['source_index']==0)
    b=next(r for r in rows if r['source_index']==1 and r['node']==a['node'])
    a['N_kN']+=1;b['N_kN']-=1
    with pytest.raises(NetworkError,match='inconsistente'):_verify_source_nodal_transfer([p],src,rows)


def test_oblique_quads_integrate_first_moment():
    q=[[(0,0),(1,0),(1.2,1),(.1,1)],[(1,0),(2,0),(2.2,1),(1.2,1)]]
    a,b=np.array([.25,.25]),np.array([1.9,.75]);samples=line_mesh(a,b,q)
    centroid=sum((w*(s@np.asarray(q[i])) for i,s,w in samples),np.zeros(2))
    assert centroid==pytest.approx((a+b)/2,abs=1e-9)
