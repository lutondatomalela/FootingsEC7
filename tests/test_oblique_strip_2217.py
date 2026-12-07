from dataclasses import replace
import pytest
from shapely.geometry import Polygon, LineString
from shapely.ops import unary_union
from footingsec7.oblique_strip_mesh import constrained_quads, plan_oblique
from footingsec7.foundation_network import NetworkError
from test_physical_plate_cuts_2214 import example


def test_exact_oblique_segments_and_anchors():
    base=Polygon([(0,0),(2,0),(3,1),(1,1)])
    line=LineString([(1,0),(2,1)])
    pts,faces,weights,ids=constrained_quads(base,[line],[(1,0),(2,1)],.5)
    assert sum(weights.values())==pytest.approx(base.area)
    q=[Polygon([pts[i] for i in f]) for f in faces]
    assert unary_union(q).symmetric_difference(base).area<1e-8
    edges=unary_union([v.boundary for v in q])
    assert line.difference(edges.buffer(1e-8)).length<1e-8
    assert all(i in weights for i in ids)


def test_reject_outside_anchor():
    with pytest.raises(NetworkError,match='fora'):
        constrained_quads(Polygon([(0,0),(1,0),(1,1),(0,1)]),[],[(2,0)],.2)


def test_plan_keeps_rejected_rows():
    p,_,_=example();p=replace(p,footprint_local=((-2.,-1.),(2.,-1.),(2.,1.),(-2.,.8)))
    s=dict(member='A',id='invalid',origin_global=[10.,10.],normal_global=[1.,1.],side=1,strip_width_m=.4,strip_length_m=.4,location='face')
    mesh,rows=plan_oblique(p,8,8,[],[s]);assert mesh is None and rows[0]['status']=='NÃO CONFORMADA'


def test_real_oblique_mef_strip():
    pytest.importorskip('openseespy.opensees')
    from footingsec7.network_opensees3d import solve_network_opensees
    from footingsec7.foundation_network import NetworkLoad
    p,_,src=example()
    p=replace(p,footprint_local=((-2.,-1.),(2.,-1.),(2.,1.),(-2.,.8)))
    s=dict(member='A',id='oblique',origin_global=[0.,0.],normal_global=[1.,1.],side=1,strip_width_m=.6,strip_length_m=.6,location='face')
    r=solve_network_opensees('A',[p],[],[NetworkLoad('A','101','ELU',800.,Mx_kNm=-7.859649122807017,My_kNm=5.614035087719298)],spatial_actions=src,self_weight_factor=0,nx=8,ny=8,recover_plate_sections=True,allow_independent=True,discrete_strip_plans=[s],conform_local_strips=True)
    assert r.cases[0].status=='VERIFICAR',r.cases[0].reason
    row=r.mesh_audit['strip_conformity_plan'][0]
    print(row)
    assert row['status']=='SEGMENTOS RECUPERADOS'
    v=r.cases[0].horizontal_audit['discrete_strip_patches'][0]
    assert v['target_geometry_match'] and v['max_relative_residual']<1e-7


def test_upper_bond_signed_moment():
    from footingsec7.upper_anchorage import check_upper_samples
    from footingsec7.data import Materials
    opts=dict(phi_mm=16,d_mm=400,As_mm2=1000,materials=Materials())
    assert check_upper_samples([dict(x_m=.25,available_mm=175,M_bottom_signed_kNm=80)],**opts)['tension_samples']==0
    r=check_upper_samples([dict(x_m=.25,available_mm=175,M_bottom_signed_kNm=-80)],**opts)
    assert r['Fs_kN']==pytest.approx(80/.36)
    assert r['sigma_sd_MPa']==pytest.approx(r['Fs_kN'])
    assert r['lbd_mm']>=160 and r['status']!='OK'


def test_cage_detects_collision_and_preserves_touching_orthogonal_layers():
    from footingsec7.cage_geometry import audit_cage
    from footingsec7.data import Materials,Geometry
    geo=Geometry(B=1.,L=1.,h=.5,c_nom=.075)
    x=dict(bar_diameter_mm=12.,bar_spacing_mm=150.,d_mm=419.)
    y=dict(bar_diameter_mm=12.,bar_spacing_mm=150.,d_mm=407.)
    r=audit_cage(geo,Materials(),dict(x=x,y=y),[])
    assert r['status']=='POR VERIFICAR' and not r['clashes']
    r=audit_cage(geo,Materials(),dict(x=x,y={**y,'d_mm':419.}),[])
    assert r['status']=='CANDIDATO DESFAVORÁVEL' and r['clashes']


def test_paired_config_keeps_monolithic_and_contact():
    from footingsec7.scenario_audit import paired_configs
    config=dict(analysis_engine='opensees3d',spatial_load_mode='physical',members=[{'name':n,'ks_kN_m3':k} for n,k in [('A',100),('B',200),('C',300)]],beams=[dict(start='B',end='C')],continuity_pairs=[['A','B']],merged_plate_groups=[['A','B']],friction_contact=dict(mu=.5,kt_kN_m3=100.,reference='test',by_pad={'A':{'mu':.3},'B':{'mu':.4},'C':{'mu':.5}}))
    models=paired_configs(config)
    assert len(models)==3 and models[0][1]['merged_plate_groups']==[['A','B']]
    assert models[1][1]['independent_mef'] is True and models[1][1]['friction_contact']['by_pad']=={'C':{'mu':.5}}
    assert all(not c['beams'] for s,c in models if s=='A')
    assert config['beams']==models[-1][1]['beams']
    with pytest.raises(NetworkError,match='nervuras'):
        paired_configs({**config,'embedded_beam_names':['VE1']})


def test_zone_rows_does_not_partition_reaction():
    from footingsec7.scenario_audit import zone_rows
    from footingsec7.foundation_network import NetworkResult,NetworkCaseResult
    case=NetworkCaseResult('302','ELS_QP','VERIFICAR','',contact_points=[dict(pad='AB',x_m=0.,y_m=0.,q_effective_kPa=20.,displacement_Z_mm=-2.),dict(pad='AB',x_m=1.,y_m=0.,q_effective_kPa=30.,displacement_Z_mm=-3.)])
    r=NetworkResult('test',[case],union_audit=[dict(name='AB',members=['A','B'])]);cfg=dict(members=[dict(name=n,x=x,y=0,B=1,L=1) for n,x in [('A',0),('B',1)]])
    rows=list(zone_rows(r,cfg));assert [x['q_effective_max_kPa'] for x in rows]==[20,30]
    assert [x['downward_max_mm'] for x in rows]==[2,3]
    assert all('R_soil_kN' not in x for x in rows)


def test_independent_settings_round_trip_and_validation():
    from footingsec7.independent_mef import configured_independent
    from footingsec7.data import ProjectData,Geometry
    from dataclasses import asdict
    p=ProjectData();p.node_coordinates={'1':dict(x=0.,y=0.,z=0.)}
    entry=dict(name='S1',kind='isolated',nodes=['1'],geometry=asdict(Geometry()))
    p.independent_mef_settings=dict(enabled=True,ks_kN_m3=12000.,kt_kN_m3=5000.,mu=.45,reference='Ensaio',mesh_nx=8,mesh_ny=8)
    p=ProjectData.from_dict(p.to_dict());cfg=configured_independent(entry,p)
    assert cfg['independent_mef'] is True and cfg['members'][0]['ks_kN_m3']==12000
    assert cfg['friction_contact']['mu']==.45 and cfg['mesh_nx']==8
    p.independent_mef_settings['reference']=''
    with pytest.raises(NetworkError,match='referência'):configured_independent(entry,p)


def test_gui_selected_mef_uses_registered_route():
    from footingsec7.gui import FootingsEC7GUI
    from types import SimpleNamespace
    from unittest.mock import Mock
    g=SimpleNamespace(vars={'imef.enabled':SimpleNamespace(get=lambda:True)},foundation_registry=[])
    entry=dict(name='S1',kind='isolated',nodes=['1']);g.foundation_registry=[entry];g._active_registered_foundation=lambda:entry
    g._site_update_active_registry=Mock();g._site_calculate_registered=Mock()
    FootingsEC7GUI.calculate_selected_gui(g)
    g._site_calculate_registered.assert_called_once_with(entry=entry)
