import pytest
from types import SimpleNamespace
from footingsec7.partition_audit import complementary_plans,review_partitions


def _pair():
    r=dict(physical_element='P',member='P',partition_pair='X',full_partition=True,origin_global=[0,0],normal_global=[1,0],status='EQUILÍBRIO DISCRETO — POR VERIFICAR',target_geometry_match=True,plate_area_m2=2,plate_cells=2)
    h=dict(status='INTERVALO NODAL — POR VERIFICAR',head_ambiguous_nodes=0,head_length_m=1,head_fixed_6d=[1.,2.,3.,4.,5.,6.])
    a=dict(r,side=-1,patch_boundary_global_m=[(-1,0),(0,0),(0,1),(-1,1)],selected_shell_tags=[1],head_flux=h)
    b=dict(r,side=1,patch_boundary_global_m=[(0,0),(1,0),(1,1),(0,1)],selected_shell_tags=[2],head_flux=dict(h,head_fixed_6d=[1.,2.,-3.,4.,5.,-6.]))
    return a,b


def test_complementary_6d_frame():
    a,b=_pair();r=review_partitions([a,b])[0]
    assert r['status']=='EQUILÍBRIO COMPLEMENTAR — POR VERIFICAR'
    assert r['residual_6d']==[0.]*6

@pytest.mark.parametrize('defect',['corner','overlap','area','moment','missing'])
def test_no_false_completion(defect):
    a,b=_pair()
    if defect=='corner':b['head_flux']['head_ambiguous_nodes']=1
    if defect=='overlap':b['selected_shell_tags']=[1]
    if defect=='area':b['plate_area_m2']=4
    if defect=='moment':b['head_flux']['head_fixed_6d'][4]+=1
    r=review_partitions([a] if defect=='missing' else [a,b])[0]
    assert r['status']!='EQUILÍBRIO COMPLEMENTAR — POR VERIFICAR'


def test_plans_preserve_station_and_create_two_sides():
    p=SimpleNamespace(x=0,y=0,B=2,L=1)
    plans=complementary_plans([dict(id='X',origin_global=[0,0],normal_global=[1,0],side=1,strip_width_m=.3,strip_length_m=.5)],[p])
    assert {r['side'] for r in plans}=={-1,1}
    assert all(r['origin_global']==[0,0] and r['strip_width_m']>2 and r['full_partition'] for r in plans)


def test_coverage_ids_detect_repeated_and_missing_even_equal_count():
    from footingsec7.variant_coverage import compare_variant_ids
    a=('101 C1 G_fav','ELU');b=('302 ELS G_ELS','ELS_QP')
    assert compare_variant_ids([a,b],[b,a])['variant_identity_ok']
    r=compare_variant_ids([a,b],[a,a]);assert not r['variant_identity_ok']
    assert r['missing_variant_ids']==[b] and r['unexpected_variant_ids']==[a]
    assert not compare_variant_ids([a,a],[a,a])['variant_identity_ok']
    assert not compare_variant_ids([],[])['variant_identity_ok']


def test_real_complementary_partition_and_exports(tmp_path):
    pytest.importorskip('openseespy.opensees')
    from test_physical_plate_cuts_2214 import example
    from footingsec7.network_opensees3d import solve_network_opensees
    from footingsec7.foundation_network import NetworkLoad
    from footingsec7.network_export import export_html,export_xlsx
    from openpyxl import load_workbook
    p,_,src=example()
    plan=dict(member='A',id='section',origin_global=[-.8,0.],normal_global=[1.,0.],side=1,strip_width_m=.4,strip_length_m=.4,location='face')
    r=solve_network_opensees('A',[p],[],[NetworkLoad('A','101','ELU',800.)],spatial_actions=src,self_weight_factor=0,nx=8,ny=8,recover_plate_sections=True,allow_independent=True,discrete_strip_plans=complementary_plans([plan],[p]),conform_local_strips=True)
    assert r.cases[0].status=='VERIFICAR'
    rows=review_partitions(r.cases[0].horizontal_audit['discrete_strip_patches'])
    assert len(rows)==1 and rows[0]['status']=='EQUILÍBRIO COMPLEMENTAR — POR VERIFICAR'
    assert rows[0]['length_m']==pytest.approx(2.)
    assert rows[0]['max_relative_residual']<1e-7
    r.cases[0].horizontal_audit['complementary_partitions']=rows
    h=tmp_path/'a.html';x=tmp_path/'a.xlsx';export_html(r,h);export_xlsx(r,x)
    assert 'Partições complementares integrais' in h.read_text(encoding="utf-8")
    w=load_workbook(x,read_only=True);assert 'Particoes_complementares' in w.sheetnames;w.close()


def test_independent_mef_summary_without_network_and_failed_coverage():
    from footingsec7.foundation_network import NetworkResult,NetworkCaseResult,NetworkPadResult
    from footingsec7.project_calculation import element_rows
    c=NetworkCaseResult('302','ELS_QP','VERIFICAR','',pads=[NetworkPadResult('A',1,1,0,410,1,1,0,0,'VERIFICAR')],horizontal_audit={'els_pressure':{'A':dict(q_kPa=410,limit_kPa=400,basis='bruta',status='NÃO OK',ratio=1.025)}})
    r=NetworkResult('test',[c]);job=dict(result=r,entry=dict(name='A',kind='isolated'),members=['A'],error='')
    rows=element_rows(job);assert len(rows)==1 and rows[0]['state']=='NÃO OK'
    r.mesh_audit['coverage']={'variant_identity_ok':False}
    rows=element_rows(job);assert rows[0]['state']=='BLOQUEADO' and rows[0]['q'] is None
