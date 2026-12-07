import pytest
from footingsec7 import network_opensees3d as net
from footingsec7.foundation_network import NetworkError,NetworkResult
from footingsec7.network_polygon_mesh import PolygonMeshQualityError

def test_finer_neighbour_only_after_quality_failure(monkeypatch):
    seen=[]
    def mesh(p,nx,ny,b,**kw):
        seen.append((nx,ny,kw))
        if (nx,ny)==(8,4):raise PolygonMeshQualityError('quality')
        return [1,2],[(0,1,2,3,4)],[],{}
    monkeypatch.setattr(net,'_rect_mesh',mesh)
    m,a=net._select_network_mesh([],8,4,[],automatic=True,adaptive=True)
    assert [(x,y) for x,y,_ in seen]==[(8,4),(8,6)]
    assert all(v[2]=={'adaptive':True} for v in seen)
    assert a['requested']==[8,4] and a['used']==[8,6] and a['recovered']
    assert len(a['attempts'])==2
    with pytest.raises(PolygonMeshQualityError):net._select_network_mesh([],8,4,[],automatic=False)

def test_invalid_geometry_not_retried(monkeypatch):
    seen=[]
    def mesh(*args,**kwargs):seen.append(1);raise NetworkError('invalid physical anchor')
    monkeypatch.setattr(net,'_rect_mesh',mesh)
    with pytest.raises(NetworkError,match='invalid physical anchor'):net._select_network_mesh([],8,4,[],automatic=True)
    assert len(seen)==1

def test_no_relaxation_if_all_fail(monkeypatch):
    seen=[]
    def mesh(p,nx,ny,b,**kw):seen.append((nx,ny));raise PolygonMeshQualityError('quality')
    monkeypatch.setattr(net,'_rect_mesh',mesh)
    with pytest.raises(PolygonMeshQualityError,match='24×24'):net._select_network_mesh([],22,22,[],automatic=True)
    assert seen==[(22,22),(22,24),(24,22),(24,24)]

def test_original_valid_mesh_preserved_and_reported(tmp_path):
    pytest.importorskip('openseespy.opensees')
    from footingsec7.foundation_network import NetworkPad,NetworkBeam,NetworkLoad
    from footingsec7.network_export import export_html,export_xlsx
    from openpyxl import load_workbook
    p=[NetworkPad('A',0,0,2,2,15000),NetworkPad('B',5,0,2,2,15000)]
    r=net.solve_network_opensees('test',p,[NetworkBeam('A','B',.4,.5,name='V')],[NetworkLoad('A','302','ELS_QP',250),NetworkLoad('B','302','ELS_QP',300)],nx=4,ny=4,auto_mesh_recovery=True)
    assert r.cases[0].status=='VERIFICAR'
    assert r.mesh_audit['used']==[4,4] and not r.mesh_audit['recovered']
    export_html(r,tmp_path/'a.html');assert 'Discretização efetiva' in (tmp_path/'a.html').read_text(encoding="utf-8")
    export_xlsx(r,tmp_path/'a.xlsx');w=load_workbook(tmp_path/'a.xlsx',read_only=True);assert 'Malha_efetiva' in w.sheetnames and 'Malha_tentativas' in w.sheetnames;w.close()

def test_mesh_audit_disallows_substituted_grid():
    from footingsec7.network_mesh_audit import run_network_mesh_audit
    def solve(nx,ny):return NetworkResult('test',[],mesh_audit={'used':[8,6]})
    with pytest.raises(NetworkError,match='malha efetiva'):run_network_mesh_audit(solve,meshes=((4,4),(8,6),(12,12)))

def test_max_down_is_not_reference_and_keeps_governing_case():
    from footingsec7.foundation_network import NetworkCaseResult,NetworkPadResult
    from footingsec7.network_export import envelopes
    from footingsec7.network_summary import case_summary_rows
    def case(name,ref,values):
        return NetworkCaseResult(name,'ELS_QP','VERIFICAR','test',pads=[NetworkPadResult('A',1,1,0,350,1,ref,0,0,'VERIFICAR')],contact_points=[dict(pad='A',displacement_Z_mm=v) for v in values])
    r=NetworkResult('test',[case('302',24,[-24,-27,1]),case('306',25,[-25,-26])])
    a=envelopes(r)[0][0];assert a['w']==25 and a['w_case']=='306'
    assert a['w_max']==27 and a['w_max_case']=='302'
    assert list(case_summary_rows(r))[0]['deslocamento_descendente_max_mm']==27
    r.cases[1].contact_points.append(dict(pad='A',displacement_Z_mm=float('nan')))
    assert envelopes(r)[0][0]['w_max'] is None
