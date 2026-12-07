"""Independent checks of the expanded punching-domain diagnostics."""
import math
import numpy as np
import pytest
from shapely.geometry import Polygon
from shapely import area
from footingsec7.foundation_network import NetworkPad, NetworkCaseResult, NetworkLoad, NetworkResult
from footingsec7.network_opensees3d import NetworkSpatialAction, solve_network_opensees
from footingsec7.network_punching import tributaries,evaluate,_W,_k,_support_shape,punching_checks
from footingsec7.punching_beta import general_open,inward_at_u1
from footingsec7.punching_reinforcement import propose
from footingsec7.network_adaptive_mesh import tributaries as weights
from footingsec7.data import Materials,Geometry,ProjectData
from dataclasses import asdict
from test_network_punching import sample,STEEL,MAT


def test_q4_nonrectangular_preserves_each_spring_area_and_constant_pressure():
    xy=[(-1.,-1.),(1.,-1.),(.7,1.),(-.6,.8)]
    p=NetworkPad('A',0,0,2,2,15000,h=.5,footprint_local=tuple(xy))
    w=weights(xy)
    pts=[dict(node=i+1,pad='A',x_m=x,y_m=y,area_m2=a,q_effective_kPa=100.,soil_R_kN=100*a) for i,((x,y),a) in enumerate(zip(xy,w))]
    _,cells,q,R=tributaries(p,pts,[[1,2,3,4]])
    assert area(cells)==pytest.approx(w,abs=1e-8)
    assert sum(R)==pytest.approx(100*Polygon(xy).area)
    assert sum(g.intersection(Polygon(xy).buffer(-.2)).area for g in cells)==pytest.approx(Polygon(xy).buffer(-.2).area)
    with pytest.raises(ValueError):tributaries(p,pts,[[1,2,3,4],[1,2,3,4]])


def test_eccentric_closed_perimeter_hand_formula():
    p=NetworkPad('A',0,0,5,5,15000,h=.5)
    c=NetworkCaseResult('101','ELU','VERIFICAR','test',contact_points=sample(p,q=40))
    r=evaluate(p,c,(0.,0.,.4,.4,'rectangular'),'1',[NetworkSpatialAction('A','101','ELU','REACAO_NODAL:1','point',1000,30,0)],STEEL,MAT,{})
    g=r['perimeters'][-1];a=.78;u=1.6+2*math.pi*a;A=.16+1.6*a+math.pi*a*a
    W=.4**2/2+.4*.4+4*.4*a+math.pi*.4*a+4*a*a # correct W derived below
    # W = integral |y| dl: horizontal sides 2*b*(l/2+a), vertical sides l^2/2,
    # four arcs: 4*(l/2*a*pi/2 + a*a).  Horizontal terms already include b*l.
    W=.4**2/2+.4*.4+2*.4*a+math.pi*.4*a+4*a*a
    assert g['vEd_MPa']==pytest.approx(((1000-40*A)/u+.6*30/W)/390,rel=5e-4)


def test_centroid_transport_general_open():
    seg=[((0,0),(0,1)),((0,1),(2,1)),((2,1),(2,0))]
    # u=4, centroid=(1,.75). The resultant acts at that centroid.
    r=general_open(seg,0,0,1,1,400,200,150,200,_W,_k)
    assert (r['gx_m'],r['gy_m'])==pytest.approx((1,.75))
    assert (r['Mx_G_kNm'],r['My_G_kNm'])==pytest.approx((0,0))
    assert r['vEd_MPa']==pytest.approx(200/(4*400))


def test_inward_edge_and_corner_reference():
    d=.39;b=.4;l=.4
    from footingsec7.network_punching import _segments
    from shapely.geometry import box
    f=box(-b/2,-l/2,b/2,l/2).buffer(2*d,quad_segs=128)
    seg=_segments(f.boundary.intersection(box(-10,-l/2,10,10)))
    r=inward_at_u1(seg,0,0,b,l,d,400,20,0,[10,10,0,10],_W,_k)
    assert r['vEd_MPa']==pytest.approx(400/((b+l+2*math.pi*d)*390))
    assert inward_at_u1(seg,0,0,b,l,d,400,-20,0,[10,10,0,10],_W,_k) is None
    r=inward_at_u1(seg,0,0,b,l,d,400,20,20,[0,10,0,10],_W,_k)
    assert r['vEd_MPa']==pytest.approx(400/((b/2+l/2+math.pi*d)*390))


def test_offset_edge_compares_open_and_closed_at_same_a():
    p=NetworkPad('A',0,0,3,3,15000,h=.5)
    c=NetworkCaseResult('101','ELU','VERIFICAR','test',contact_points=sample(p,q=60.))
    r=evaluate(p,c,(-1.,0,.4,.4,'rectangular'),'1',[NetworkSpatialAction('A','101','ELU','REACAO_NODAL:1','point',540,0,30,x1=-1.)],STEEL,MAT,{})
    rows=[g for g in r['perimeters'] if 0<g['a_m']<.1]
    assert any(g['contour_kind']=='aberto_0' for g in rows)
    assert any(g['contour_kind']=='equidistante' and not g['clipped'] for g in rows)
    assert r['edge']


def test_union_real_solver_records_physical_footprint_and_actions():
    pytest.importorskip('openseespy.opensees')
    p=[NetworkPad('A',-1,0,3,3,15000,h=.5),NetworkPad('B',1,0,3,3,15000,h=.5)]
    src=[NetworkSpatialAction('A','101','ELU','REACAO_NODAL:1','point',600,x1=-1),NetworkSpatialAction('B','101','ELU','REACAO_NODAL:2','point',600,x1=1)]
    r=solve_network_opensees('U',p,[],[NetworkLoad('A','101','ELU',600),NetworkLoad('B','101','ELU',600)],spatial_actions=src,self_weight_factor=0,nx=6,ny=6,recover_plate_sections=True,merged_plate_groups=[['A','B']]);c=r.cases[0]
    assert c.status=='VERIFICAR',c.reason
    pp=NetworkPad(**c.horizontal_audit['punching_union_pads'][0]);rows=c.contact_points
    assert sum(t['area_m2'] for t in rows)==pytest.approx(15.)
    _,cells,q,R=tributaries(pp,rows,c.horizontal_audit['punching_mesh'][pp.name])
    assert sum(area(cells))==pytest.approx(15.) and sum(R)==pytest.approx(1200.,rel=1e-7)
    entries=[dict(name=z.name,kind='isolated',nodes=[str(i)],geometry=asdict(Geometry(B=3,L=3,h=.5,bx=.4,ly=.4))) for i,z in enumerate(p,1)]
    project=ProjectData();project.materials=MAT
    punching_checks(r,{},entries,project,p,src)
    details=c.horizontal_audit.get('punching_details',[])
    assert len(details)==2,c.horizontal_audit.get('ec2_candidate_checks')
    assert all(v['physical_element']==pp.name and 'ensaio' in v['steel_basis'] for v in details)
    assert all(v['governing']['Rsoil_kN']>0 for v in details)


def test_common_reinforcement_candidate_and_maximum_limit():
    p=NetworkPad('A',0,0,6,6,15000,h=.5);sup=(0,0,.4,.4,'rectangular')
    def make(v):return dict(d_mm=390.,face={'ratio':.7},edge=False,interference=False,reverse=False,perimeters=[dict(a_m=.78,u_m=1.6+2*math.pi*.78,vEd_MPa=v,vRd_MPa=.7,ratio=v/.7,clipped=False,contour_kind='equidistante')])
    pr=propose(p,sup,[make(.8),make(.95)],MAT,75,_support_shape)
    assert pr['status'].startswith('CANDIDATO'),pr
    assert pr['vRd_cs_u1_MPa']>=.95
    assert len(pr['rings'])>=2 and all(r['min_local_ratio']<=1. for r in pr['rings'])
    assert propose(p,sup,[make(1.1)],MAT,75,_support_shape)['status'].startswith('LIMITE')
    x=make(.8);x['face']['ratio']=1.01
    assert propose(p,sup,[x],MAT,75,_support_shape)['status'].startswith('SEM SOLUÇÃO')


def test_oblique_union_real_contact_recovery_and_rotated_support():
    pytest.importorskip('openseespy.opensees')
    from footingsec7.network_plate_union import _polygon_from_cells
    from footingsec7.network_punching import _union_frame,_local
    p=[NetworkPad('A',-3,0,8,2,15000,h=.5,angle_deg=1.5),NetworkPad('B',0,3,2,8,15000,h=.5)]
    A=_polygon_from_cells(p)[1]
    loads=[NetworkLoad(z.name,'101','ELU',1600) for z in p]
    src=[s for i,z in enumerate(p,1) for s in (NetworkSpatialAction(z.name,'101','ELU','REACAO_NODAL:'+str(i),'point',800,x1=z.x,y1=z.y),NetworkSpatialAction(z.name,'101','ELU','PESO_SAPATA_ATERRO_MENOS_IMPULSAO','area',800))]
    r=solve_network_opensees('U',p,[],loads,spatial_actions=src,self_weight_factor=0,nx=8,ny=4,recover_plate_sections=True,merged_plate_groups=[['A','B']]);c=r.cases[0]
    assert c.status=='VERIFICAR',c.reason
    pp=NetworkPad(**c.horizontal_audit['punching_union_pads'][0]);q=_union_frame(pp,p[0]);rows=c.contact_points
    _,cells,_,R=tributaries(q,rows,c.horizontal_audit['punching_mesh'][pp.name])
    assert sum(area(cells))==pytest.approx(A,abs=1e-7)
    assert sum(R)==pytest.approx(1600+50*A,abs=.001)
    sources=[NetworkSpatialAction(**s) for s in c.horizontal_audit['punching_union_sources']]
    r=evaluate(q,c,(*_local(q,p[0].x,p[0].y),.4,.4,'rectangular'),'1',sources,STEEL,MAT,{})
    assert r['face']['downward_inside_kN']==pytest.approx(808.,rel=1e-6)
    assert r['governing']['Rsoil_kN']>0


def test_nonuniform_pressure_reconstruction_converges_to_analytic():
    p=NetworkPad('A',0,0,4,4,15000,h=.5);sup=(.17,-.1,.4,.4,'rectangular');a=.78
    # q(x)=100+20x, everywhere positive; integrate over the rounded rectangle.
    A=.16+1.6*a+math.pi*a*a;exact=A*(100+20*sup[0]);err=[]
    src=[NetworkSpatialAction('A','101','ELU','REACAO_NODAL:1','point',1600,0,100,x1=sup[0],y1=sup[1])]
    for n in (6,12,24):
        pts=sample(p,n=n)
        for row in pts:
            row['q_effective_kPa']=100+20*row['x_m'];row['soil_R_kN']=row['q_effective_kPa']*row['area_m2']
        c=NetworkCaseResult('101','ELU','VERIFICAR','test',contact_points=pts)
        v=evaluate(p,c,sup,'1',src,STEEL,MAT,{})
        err.append(abs(v['perimeters'][-1]['Rsoil_kN']-exact))
    assert err[-1]<.002*exact
    assert err[-1]<err[0]


def test_regular_flush_open_reinforcement_candidate():
    p=NetworkPad('A',0,0,6,6,15000,h=.5);sup=(0,-2.8,.4,.4,'rectangular')
    u1=1.2+math.pi*.78
    r=dict(d_mm=390.,face={'ratio':.7},edge=True,interference=False,reverse=False,perimeters=[dict(a_m=.78,u_m=u1,vEd_MPa=.9,vRd_MPa=.7,ratio=.9/.7,clipped=True,contour_kind='equidistante')])
    pr=propose(p,sup,[r],MAT,75,_support_shape)
    assert pr['status'].startswith('CANDIDATO'),pr
    assert pr['layout']=='aberto regular' and pr['vRd_cs_u1_MPa']>=.9
    assert all(y>=-3+(75+pr['diameter_mm']/2)/1000-1e-8 for ring in pr['rings'] for x,y in ring['coordinates_local_m'])
    assert 'armadura especial' in pr['reason'].lower()


def test_opposite_free_edges_keep_unqualified_diagnostic():
    p=NetworkPad('A',0,0,1.5,1.2,15000,h=.5)
    c=NetworkCaseResult('101','ELU','VERIFICAR','test',contact_points=sample(p,q=100.))
    r=evaluate(p,c,(-.4,.05,.4,.4,'rectangular'),'1',[NetworkSpatialAction('A','101','ELU','REACAO_NODAL:1','point',180,5,10,x1=-.4,y1=.05)],STEEL,MAT,{})
    assert r['unqualified_contour'] is not None
    assert r['unqualified_contour']['mechanism_pending']
    assert not r['governing']['mechanism_pending']
