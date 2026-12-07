import json,gzip
from dataclasses import asdict
import pytest
from footingsec7.foundation_network import NetworkPad, NetworkBeam, NetworkLoad
from footingsec7.network_opensees3d import solve_network_opensees, NetworkSpatialAction
from footingsec7.response_checkpoint import encode

@pytest.fixture
def model():
    p=[NetworkPad('A',0,0,2,2,15000.,h=.5),NetworkPad('B',5,0,2,2,15000.,h=.5)]
    b=[NetworkBeam('A','B',.4,.5,name='V')]
    loads=[NetworkLoad(n,c,k,N) for c,k in [('101','ELU'),('302','ELS_QP')] for n,N in [('A',200.),('B',300.)]]
    return p,b,loads

def test_real_checkpoint_resume_complete_and_recompute_changed(model,tmp_path):
    pytest.importorskip('openseespy.opensees')
    p,b,loads=model;kw=dict(nx=4,ny=4,self_weight_factor=0.,recover_plate_sections=True)
    partial=solve_network_opensees('R',p,b,loads[:2],response_checkpoint_dir=tmp_path,**kw)
    assert partial.mesh_audit['response_checkpoint']['saved']==1,partial.mesh_audit['response_checkpoint']
    full=solve_network_opensees('R',p,b,loads,response_checkpoint_dir=tmp_path,**kw)
    assert full.mesh_audit['response_checkpoint']['reused']==1 and full.mesh_audit['response_checkpoint']['saved']==1
    direct=solve_network_opensees('R',p,b,loads,**kw)
    assert encode([asdict(c) for c in full.cases])==encode([asdict(c) for c in direct.cases])
    modified=[NetworkLoad('A','101','ELU',210.),*loads[1:]]
    changed=solve_network_opensees('R',p,b,modified,response_checkpoint_dir=tmp_path,**kw)
    assert changed.mesh_audit['response_checkpoint']['reused']==1 and changed.mesh_audit['response_checkpoint']['saved']==1
    assert changed.cases[0].pads[0].N_applied_kN==210.

def test_corruption_and_rejected_results_never_reused(model,tmp_path):
    p,b,loads=model;kw=dict(nx=4,ny=4,self_weight_factor=0.,response_checkpoint_dir=tmp_path)
    r=solve_network_opensees('R',p,b,loads[:2],**kw)
    assert r.mesh_audit['response_checkpoint']['saved']==1
    path=next(tmp_path.glob('*.json.gz'));path.write_bytes(b'corrupt')
    r=solve_network_opensees('R',p,b,loads[:2],**kw)
    assert r.mesh_audit['response_checkpoint']['invalid'] and r.mesh_audit['response_checkpoint']['saved']==1
    r=solve_network_opensees('R',p,b,[NetworkLoad('A','102','ELU',-200.),NetworkLoad('B','102','ELU',-100.)],**kw)
    assert r.cases[0].status=='NÃO OK' and not r.mesh_audit['response_checkpoint']['saved']

def test_spatial_merged_raw_cache_roundtrip(tmp_path):
    p=[NetworkPad('A',0,0,2,2,15000.,h=.5),NetworkPad('B',1,0,2,2,15000.,h=.5)]
    l=[NetworkLoad('A','101','ELU',200.),NetworkLoad('B','101','ELU',300.)]
    s=[NetworkSpatialAction('A','101','ELU','a','point',200.,x1=0,y1=0),NetworkSpatialAction('B','101','ELU','b','point',300.,x1=1,y1=0)]
    kw=dict(nx=4,ny=4,self_weight_factor=0.,recover_plate_sections=True,spatial_actions=s,merged_plate_groups=[['A','B']],response_checkpoint_dir=tmp_path)
    r=solve_network_opensees('R',p,[],l,**kw)
    assert r.cases[0].status=='VERIFICAR',r.cases[0].reason
    assert r.mesh_audit['response_checkpoint']['saved']==1,r.mesh_audit['response_checkpoint']
    u=solve_network_opensees('R',p,[],l,**kw)
    assert u.mesh_audit['response_checkpoint']['reused']==1
    assert encode(asdict(r.cases[0]))==encode(asdict(u.cases[0]))
