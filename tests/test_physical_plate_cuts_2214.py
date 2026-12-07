import numpy as np
import pytest
from footingsec7.physical_plate_cuts import PlateField,plan_member
from footingsec7.foundation_network import NetworkPad, NetworkPadResult, NetworkCaseResult, NetworkLoad
from footingsec7.network_opensees3d import NetworkSpatialAction,solve_network_opensees
from footingsec7.data import Geometry
from test_network_punching import sample


def example():
    p=NetworkPad('A',0.,0.,4.,2.,15000.,h=.5)
    pts=sample(p,8,100.)
    # two column loads plus uniform dead weight
    src=[NetworkSpatialAction('A','101','ELU','REACAO_NODAL:1','point',320.,x1=-1.,y1=0.),NetworkSpatialAction('A','101','ELU','REACAO_NODAL:2','point',320.,x1=1.,y1=0.),NetworkSpatialAction('A','101','ELU','PESO','area',160.)]
    c=NetworkCaseResult('101','ELU','VERIFICAR','test',contact_points=pts)
    return p,c,src


def test_two_supports_and_signed_integral():
    p,c,src=example();f=PlateField(p,c,src)
    a=f.cut((-.8,0.),(1.,0.))
    assert a['width_m']==pytest.approx(2.)
    # left console contains 320kN downward at x=-1
    assert a['sides'][0]['V_signed_kN']==pytest.approx(80*2*1.2-320)
    assert a['sides'][0]['M_bottom_signed_kNm']==pytest.approx(80*2*1.2**2/2-320*.2)
    assert a['sides'][1]['M_bottom_signed_kNm']==pytest.approx(a['sides'][0]['M_bottom_signed_kNm'])
    assert a['sides'][0]['wrench_global'][0] is None
    assert a['status']=='RESULTANTE — POR VERIFICAR'
    assert a['sides'][0]['source_labels']==['REACAO_NODAL:1']
    assert f.cut((-1,0),(1,0))['status']=='NÃO AVALIÁVEL'
    assert f.cut((-2,0),(1,0))['status']=='SEM CORTE INTERIOR'


def test_oblique_cut_rotation_invariance():
    p,c,src=example();f=PlateField(p,c,src);v=f.cut((0.,0.),(1.,1.))
    assert v['width_m']==pytest.approx(2*2**.5)
    assert all(abs(t)<1e-8 for t in v['partition_residual'] if t is not None)
    assert sum(a['area_m2'] for a in v['sides'])==pytest.approx(8.)
    # reverse normal swaps the sides and leaves moment convention unchanged
    w=f.cut((0.,0.),(-1.,-1.))
    assert w['sides'][1]['M_bottom_signed_kNm']==pytest.approx(v['sides'][0]['M_bottom_signed_kNm'])


def test_line_crosses_cut_and_is_integrated():
    p,c,src=example()
    src=[NetworkSpatialAction('A','101','ELU','WALL','line',640.,x1=-1.,y1=0.,x2=1.,y2=0.),src[-1]]
    f=PlateField(p,c,src);v=f.cut((0.,0.),(1.,0.))
    assert v['crossing_lines']==['WALL']
    assert v['sides'][0]['V_signed_kN']==pytest.approx(0.)
    assert v['sides'][0]['M_bottom_signed_kNm']==pytest.approx(160.)
    assert f.cut((0,0),(0,1))['status']=='NÃO AVALIÁVEL'


def test_beam_end_force_and_couple_are_not_dropped():
    p,c,src=example()
    from dataclasses import replace
    # replace the second column by a real globalForce beam end (downward 320).
    c.beam_actions=[dict(start='A',end='B',name='VE',global_A=(1.,0.),global_force_A=(0,0,320,0,0,0))]
    f=PlateField(p,c,src[:1]+src[2:]);v=f.cut((.8,0.),(1.,0.))
    assert 'VIGA:VE' in v['sides'][1]['source_labels']
    assert v['sides'][1]['V_signed_kN']==pytest.approx(80*2*1.2-320)
    c.beam_actions[0]['global_force_A']=(0,0,320,0,100,0)
    with pytest.raises(ValueError,match='Equilíbrio discreto'):PlateField(p,c,src[:1]+src[2:])
    c.beam_actions[0]['internal_rib']=True
    with pytest.raises(ValueError,match='Nervura incremental'):PlateField(p,c,src[:1]+src[2:])


def test_real_combined_mef():
    pytest.importorskip('openseespy.opensees')
    p,c,src=example()
    r=solve_network_opensees('A',[p],[],[NetworkLoad('A','101','ELU',800.)],spatial_actions=src,self_weight_factor=0,nx=8,ny=8,recover_plate_sections=True,allow_independent=True)
    actual=r.cases[0];assert actual.status=='VERIFICAR',actual.reason
    f=PlateField(p,actual,src);v=f.cut((0.,0.),(1.,0.))
    assert v['sides'][0]['V_signed_kN']==pytest.approx(0,abs=1e-7)
    assert v['sides'][0]['M_bottom_signed_kNm']==pytest.approx(v['sides'][1]['M_bottom_signed_kNm'],abs=1e-7)


def test_member_wall_oblique_geometry():
    p=NetworkPad('W',10.,20.,4.,3.,10000.,h=.5,angle_deg=30)
    e=dict(name='W',kind='core',extended=dict(kind='core',name='W',B=4.,L=3.,h=.5,walls=[dict(x1=-1,y1=-1,x2=1,y2=1,thickness=.2,source_id='1')]))
    rows=plan_member(p,e,{},.4)
    assert len(rows)==4
    a=np.asarray(rows[0]['origin_global']);b=np.asarray(rows[1]['origin_global']);assert np.linalg.norm(a-b)==pytest.approx(.4)
    assert rows[0]['normal_global'][0]==pytest.approx(-np.sin(np.deg2rad(75)))


def test_cut_export(tmp_path):
    from footingsec7.foundation_network import NetworkResult
    from footingsec7.network_export import export_html,export_xlsx
    from openpyxl import load_workbook
    import json
    p,c,src=example();v=PlateField(p,c,src).cut((0,0),(1,0))
    c.horizontal_audit['physical_plate_cuts']=[dict(member='A',physical_element='A',id='pilar 1/X/-1/face',location='face',side=-1,d_reference_m=.4,origin_global=[0,0],normal_global_ref=[1,0],**v)]
    json.dumps(c.horizontal_audit,allow_nan=False)
    r=NetworkResult('test',[c]);h=tmp_path/'a.html';export_html(r,h);assert 'Cortes integrais da placa' in h.read_text(encoding="utf-8")
    x=tmp_path/'a.xlsx';export_xlsx(r,x);w=load_workbook(x,read_only=True);assert 'Cortes_integrais_placa' in w.sheetnames;assert len(list(w['Cortes_integrais_placa'].values))==3;w.close()


def test_convergence_registers_both_partitions_and_missing_components():
    from footingsec7.convergence_audit import snapshot
    from footingsec7.foundation_network import NetworkResult
    p,c,src=example();v=PlateField(p,c,src).cut((0,0),(1,0))
    c.horizontal_audit['physical_plate_cuts']=[{**dict(member='A',physical_element='A',id='physical',location='face',side=-1,d_reference_m=.4,origin_global=[0,0],normal_global=[1,0]),**v}]
    # Synthetic case includes no calibrated tangential contact. Unknown
    # horizontal components must remain missing rather than zero.
    a=snapshot(NetworkResult('test',[c]));print(a.keys())
    assert any('corte_integral/physical/partição/-1/Fz' in k for k in a['groups']['secções físicas'])
    assert any('corte_integral/physical/partição/1/Fy' in k for k in a['missing']['secções físicas'])
