import json
from math import hypot
import numpy as np
import pytest
from footingsec7.local_strip_balance import StripField,flexure_diagnostic
from footingsec7.physical_plate_cuts import PlateField
from footingsec7.foundation_network import NetworkLoad,NetworkResult
from footingsec7.network_opensees3d import solve_network_opensees
from footingsec7.console_stm import screen_console,console_compression
from footingsec7.data import Materials
from test_physical_plate_cuts_2214 import example


def real_case(mesh=16,plans=()):
    pytest.importorskip('openseespy.opensees')
    p,_,src=example()
    r=solve_network_opensees('A',[p],[],[NetworkLoad('A','101','ELU',800.)],spatial_actions=src,self_weight_factor=0,nx=mesh,ny=mesh,recover_plate_sections=True,allow_independent=True,discrete_strip_plans=plans)
    c=r.cases[0];assert c.status=='VERIFICAR',c.reason
    return p,c,src


def test_shell_trace_checks_independent_force_and_moment_equilibrium():
    p,c,src=real_case();f=StripField(PlateField(p,c,src),c.plate_elements)
    v=f.audit((-1.4,0),(1,0),-1,2.,.5)
    assert v['status']=='FECHO NUMÉRICO — POR VERIFICAR'
    assert v['max_relative_residual']<.01
    assert v['head_Mnn_kNm']<0 and v['head_bottom_moment_kNm']>0
    assert v['external_wrench'][0] is None
    assert sum(e['free_length_m'] for e in v['edges'])==pytest.approx(1.,abs=1e-6)
    assert len(v['edges'])==4
    # Non-equilibrating narrow strip: never produce a bending candidate.
    narrow=f.audit((-1.4,0),(1,0),-1,.3,.5)
    assert narrow['status']=='RESIDUAL EXCEDIDO — POR VERIFICAR'
    assert flexure_diagnostic(narrow,Materials(),.4,True) is None
    # reversing the normal and side leaves the physical strip unchanged
    rev=f.audit((-1.4,0),(-1,0),1,2.,.5)
    assert rev['head_Mnn_kNm']==pytest.approx(v['head_Mnn_kNm'])
    assert rev['residual'][2]==pytest.approx(v['residual'][2])


def test_strip_missing_shells_and_point_on_boundary_rejected():
    p,c,src=real_case();f=PlateField(p,c,src)
    with pytest.raises(ValueError,match='cobre'):StripField(f,c.plate_elements[:-1])
    field=StripField(f,c.plate_elements)
    assert field.audit((-1.,0),(1,0),-1,1.,.5)['status']=='NÃO AVALIÁVEL'
    assert field.audit((-2.1,0),(1,0),-1,1.,.5)['status']=='SEM FAIXA INTERIOR'


def test_conditional_bending_uses_both_faces_and_never_uses_unbalanced_strip():
    base=dict(status='FECHO NUMÉRICO — POR VERIFICAR',head_width_m=.5,head_bottom_moment_kNm=10.,head_top_moment_kNm=20.,components_available=[0,1,2,3,4,5])
    r=flexure_diagnostic(base,Materials(),.4,True)
    assert r['As_bottom_pure_bending_mm2']>0
    assert r['As_top_pure_bending_mm2']>2*r['As_bottom_pure_bending_mm2']
    assert flexure_diagnostic(base,Materials(),.4,False) is None
    assert flexure_diagnostic({**base,'status':'RESIDUAL EXCEDIDO — POR VERIFICAR'},Materials(),.4,True) is None


def test_discrete_patch_matches_geometry_for_conforming_strip():
    # Actual 16 x 16 mesh: x step .25 and y step .125.
    common=dict(member='A',id='test',origin_global=[-1.5,0.],normal_global=[1.,0.],side=-1,strip_width_m=1.,strip_length_m=.5,location='face',d_reference_m=.4)
    tiny={**common,'id':'tiny','origin_global':[-1.48,.01],'strip_width_m':.001,'strip_length_m':.001}
    p,c,src=real_case(16,[common,tiny]);v,w=c.horizontal_audit['discrete_strip_patches']
    assert v['status']=='EQUILÍBRIO DISCRETO — POR VERIFICAR',v
    assert v['coverage_target']==pytest.approx(1.) and v['coverage_patch']==pytest.approx(1.)
    assert v['geometry_hausdorff_m']<1e-8
    assert v['max_relative_residual']<1e-7
    assert v['boundary_nodal'] and v['patch_cells']>0
    assert v['boundary_wrench'][0] is None
    assert w['status']=='NÃO AVALIÁVEL' and 'centroide' in w['reason']
    json.dumps(c.horizontal_audit,allow_nan=False)


def test_discrete_patch_never_equates_geometrical_mismatch_to_exact_strip():
    p,c,src=real_case(8,[dict(member='A',id='nonmatching',origin_global=[-1.48,0.],normal_global=[1.,0.],side=-1,strip_width_m=.4,strip_length_m=.4,location='face',d_reference_m=.4)])
    v=c.horizontal_audit['discrete_strip_patches'][0]
    assert v['status']=='EQUILÍBRIO DISCRETO — POR VERIFICAR',v
    assert v['geometry_difference_m2']>0.01 and v['geometry_hausdorff_m']>0.01
    from footingsec7.convergence_audit import snapshot
    s=snapshot(NetworkResult('audit',[c]))
    assert any('volume_discreto/nonmatching' in k for k in s['missing']['secções físicas'])


def test_stm_compression_required_area_and_geometric_bounds():
    opts=dict(V_kN=100.,M_kNm=25.,projection_m=.5,d_mm=400.,As_mm2=500.,materials=Materials(fck=30.),nonnegative_pressure=True,width_m=1.,h_m=.5)
    v=screen_console(**opts);rows={r['face']:r for r in v['compression']['faces']}
    assert rows['strut']['reference_MPa']==pytest.approx(.6*.88*20.)
    assert rows['strut']['required_area_m2']==pytest.approx(v['strut_kN']/(1000*.6*.88*20.))
    assert rows['B_soil']['required_area_m2']==pytest.approx(100/(1000*.85*.88*20))
    assert rows['strut']['ratio'] is None
    assert rows['strut']['status']=='POR VERIFICAR'
    # Declare an actual area too small: a specific negative comparison is legitimate.
    b=screen_console(**opts,effective_areas_m2={'strut':.002})
    assert b['compression']['status']=='CANDIDATO DESFAVORÁVEL'
    assert b['status']=='CANDIDATO DESFAVORÁVEL'
    # An impossibly large effective section cannot be credited.
    with pytest.raises(ValueError,match='Área efetiva'):screen_console(**opts,effective_areas_m2={'strut':10.})
    # Narrow width makes the geometric upper bound impossible.
    b=screen_console(**{**opts,'width_m':.001})
    assert b['compression']['status']=='CANDIDATO DESFAVORÁVEL'


def test_local_export_keeps_geometry_and_signed_boundary_wrench(tmp_path):
    p,c,src=real_case(16,[dict(member='A',id='patch',origin_global=[-1.5,0.],normal_global=[1.,0.],side=-1,strip_width_m=1.,strip_length_m=.5,location='face',d_reference_m=.4)])
    f=PlateField(p,c,src);v=f.cut((-1.4,0),(1,0));v['local_strip']=StripField(f,c.plate_elements).audit((-1.4,0),(1,0),-1,2.,.5)
    c.horizontal_audit['physical_plate_cuts']=[dict(member='A',physical_element='A',id='cut',location='face',side=-1,d_reference_m=.4,origin_global=[-1.4,0.],**v)]
    c.horizontal_audit['independent_sections']={'sections':[{'element':'A','id':'face','console_stm':screen_console(V_kN=100.,M_kNm=25.,projection_m=.5,d_mm=400.,As_mm2=500.,materials=Materials(),nonnegative_pressure=True)}]}
    from footingsec7.network_export import export_html,export_xlsx
    from openpyxl import load_workbook
    r=NetworkResult('test',[c]);h=tmp_path/'audit.html';x=tmp_path/'audit.xlsx'
    export_html(r,h);export_xlsx(r,x)
    assert 'Volumes discretos locais' in h.read_text(encoding="utf-8") and 'áreas efetivas de compressão requeridas' in h.read_text(encoding="utf-8")
    w=load_workbook(x,read_only=True)
    assert {'Volumes_discretos','Volumes_fluxos_nodais','Faixas_locais','Faixas_fluxos_fronteira','Regioes_D_compressao'}<=set(w.sheetnames);w.close()


def test_local_audit_opt_in_does_not_change_default_solver():
    p,c,src=real_case(8)
    assert 'discrete_strip_patches' not in c.horizontal_audit
    v=screen_console(V_kN=100.,M_kNm=25.,projection_m=.5,d_mm=400.,As_mm2=500.,materials=Materials(fck=60.),nonnegative_pressure=True,width_m=1.,h_m=.5)
    assert v['compression']['faces'][0]['reference_MPa']==pytest.approx(.6*(1-60/250)*40)
    assert v['compression']['faces'][0]['declared_area_m2'] is None


def test_pure_flexure_candidate_requires_full_head_and_six_components():
    row=dict(status='FECHO NUMÉRICO — POR VERIFICAR',head_width_m=.5,width_requested_m=.6,head_bottom_moment_kNm=10.,head_top_moment_kNm=20.,components_available=[0,1,2,3,4,5])
    assert flexure_diagnostic(row,Materials(),.4,True) is None
    assert flexure_diagnostic({**row,'width_requested_m':.5,'components_available':[2,3,4]},Materials(),.4,True) is None
