import json
from math import sqrt
from types import SimpleNamespace
import numpy as np
import pytest
from shapely.geometry import box
from shapely.strtree import STRtree
from footingsec7.network_plate_sections import recover_shell_elements
from footingsec7.local_strip_balance import StripField,gauss_trace
from footingsec7.cage_geometry import _polyline_distance,_segment_distance,_path
from footingsec7.foundation_network import NetworkResult,NetworkCaseResult,NetworkPadResult
from footingsec7.scenario_audit import zone_rows


def test_skew_shell_manufactured_membrane_and_bending_real():
    ops=pytest.importorskip('openseespy.opensees')
    xy=[(0.,0.),(2.,0.),(2.5,1.3),(.3,1.)]
    try:
        ops.wipe();ops.model('basic','-ndm',3,'-ndf',6)
        for i,(x,y) in enumerate(xy,1):ops.node(i,x,y,0.);ops.fix(i,1,1,1,1,1,1)
        ops.section('ElasticMembranePlateSection',1,30e6,.2,.5,0.)
        ops.element('ShellMITC4',400000,1,2,3,4,1)
        for i,(x,y) in enumerate(xy,1):
            for k,v in enumerate([.001*x+.0003*y,.0001*x-.0002*y,0.,.0004*y,-.0002*x,0.],1):ops.setNodeDisp(i,k,v,'-commit')
        r=recover_shell_elements(ops,[SimpleNamespace(name='A')],[SimpleNamespace(tag=i,x=x,y=y) for i,(x,y) in enumerate(xy,1)],[(0,1,2,3,4)])[0]
        v=[r[k] for k in ('Nxx_kN_m','Nyy_kN_m','Nxy_kN_m','Mxx_kNm_m','Myy_kNm_m','Mxy_kNm_m')]
        assert v==pytest.approx([15000.,0.,2500.,-91.1458333333,-143.2291666667,0.],abs=1e-7)
        assert sum(r['gauss_area_weights_m2'])==pytest.approx(r['area_m2'])
        assert len(set(round(w,8) for w in r['gauss_area_weights_m2']))>1
    finally:ops.wipe()


def test_gauss_trace_linear_natural_field_on_skew_element():
    xy=np.array([(0.,0.),(2.,0.),(2.5,1.3),(.3,1.)])
    from footingsec7.network_adaptive_mesh import shape
    g=1/sqrt(3);gps=[(-g,-g),(g,-g),(g,g),(-g,g)]
    f=lambda x,y:np.arange(8)+2*x-3*y+x*y
    e=dict(corners=xy.tolist(),global_gauss=[f(x,y).tolist() for x,y in gps]);u,v=.82,.23
    p=shape(u,v)[0]@xy
    assert gauss_trace(e,p)==pytest.approx(f(2*u-1,2*v-1))


def test_asymmetric_boundary_moment_arm_keeps_sign():
    field=StripField.__new__(StripField);field.base_global=box(-1,-1,1,3)
    field.polygons=[box(-1,0,0,1),box(-1,1,0,2)];field.tree=STRtree(field.polygons)
    field.elements=[]
    for p,q in zip(field.polygons,[10.,20.]):
        field.elements.append(dict(corners=list(p.exterior.coords)[:-1],Nxx_kN_m=0.,Nyy_kN_m=0.,Nxy_kN_m=0.,Mxx_kNm_m=0.,Myy_kNm_m=0.,Mxy_kNm_m=0.,Vx_kN_m=q,Vy_kN_m=0.,global_gauss=[[0.,0.,0.,0.,0.,0.,q,0.]]*4))
    r=field.edge([0,0],[0,2],[0,0]);assert r['wrench']==pytest.approx([0,0,30,35,0,0]);assert r['gauss_trace_wrench']==pytest.approx(r['wrench'])


def test_vectorized_segment_minima_matches_scalar():
    rng=np.random.default_rng(42)
    for _ in range(20):
        a,b=rng.normal(size=(6,3)),rng.normal(size=(5,3))
        m=_polyline_distance(a,b,matrix=True)
        ref=[[_segment_distance(x,y,u,v) for u,v in zip(b,b[1:])] for x,y in zip(a,a[1:])]
        assert m==pytest.approx(np.array(ref),abs=1e-11)


def test_invalid_bend_recess_is_rejected():
    with pytest.raises(ValueError,match='Recuo'):_path(-300,300,75,[dict(setback_mm=-10,axis_radius_mm=40,required_tail_mm=100),None])


def test_zone_pressure_conversion_is_not_raw_contact_pressure():
    c=NetworkCaseResult('302','ELS','VERIFICAR','diagnostic',pads=[NetworkPadResult('A',1,1,0,390,1,1,0,0,'VERIFICAR')],contact_points=[dict(pad='A',x_m=0,y_m=0,q_effective_kPa=390,displacement_Z_mm=-2)],horizontal_audit={'els_pressure':{'A':dict(q_kPa=410,limit_kPa=400,basis='bruta',status='NÃO OK')}})
    cfg={'members':[dict(name='A',x=0,y=0,B=1,L=1)]};r=list(zone_rows(NetworkResult('audit',[c]),cfg))[0]
    assert r['q_effective_max_kPa']==390 and r['q_reference_max_kPa']==410
    assert r['pressure_comparison']=='NÃO OK' and r['pressure_ratio']==pytest.approx(410/400)
    c.horizontal_audit={};assert list(zone_rows(NetworkResult('audit',[c]),cfg))[0]['pressure_comparison']=='NÃO AVALIÁVEL'


def test_resume_only_reuses_verified_artifacts(tmp_path):
    from tools.auditar_cenarios_mef import digest,valid_completed
    files=['cases.json','zones.csv','report.html'];row={'execution':'CONCLUÍDO','artifacts':{}}
    for name in files:
        p=tmp_path/name;p.write_text(name);row['artifacts'][name]=digest(p.read_bytes())
    assert valid_completed(row,tmp_path)
    (tmp_path/'zones.csv').write_text('alterado')
    assert not valid_completed(row,tmp_path)


def test_cage_export_keeps_individual_path_and_conflicts(tmp_path):
    from footingsec7.network_export import cage_layout_rows,export_html,export_xlsx
    from openpyxl import load_workbook
    layout=dict(axis='x',face='inferior',count=2,diameter_mm=12,spacing_mm=100,phase_mm=0,transverse_axes_mm=[-50,50],area_mm2=226,bar_axis_long_z_mm=[[-100,50],[100,50]],individual_paths=[dict(bar_index=1,axis_long_z_mm=[[-80,50],[100,50]])])
    cage=dict(status='POR VERIFICAR',bars=2,bent_ends=1,layouts=[layout],clashes=[],uncertain=[])
    rows=list(cage_layout_rows(cage));assert rows[0]['individual'] and rows[0]['axis_long_z_mm'][0][0]==-80 and not rows[1]['individual']
    r=NetworkResult('test',[],mesh_audit=dict(requested=[8,8],used=[8,8],recovered=False,scope='test',attempts=[],candidate_cage=cage,cage_search=dict(status='POR VERIFICAR',best=cage,details=[],individual_details=[])))
    h=tmp_path/'a.html';x=tmp_path/'a.xlsx';export_html(r,h);export_xlsx(r,x)
    assert 'Gaiola alternativa' in h.read_text(encoding="utf-8")
    w=load_workbook(x,read_only=True);assert 'Gaiola_alternativa_eixos' in w.sheetnames;w.close()
