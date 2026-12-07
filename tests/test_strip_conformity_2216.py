import json
from math import cos,sin,radians
import numpy as np
import pytest
from footingsec7.strip_conforming_mesh import plan_grid,MAX_ASPECT
from footingsec7.network_opensees3d import solve_network_opensees,_rect_mesh
from footingsec7.foundation_network import NetworkPad,NetworkLoad,NetworkError
from test_physical_plate_cuts_2214 import example


def spec(id='strip',**kw):
    return dict(member='A',id=id,origin_global=[-1.42,.04],normal_global=[1.,0.],side=-1,strip_width_m=.42,strip_length_m=.43,location='face',d_reference_m=.4,**kw)


def test_exact_grid_and_quality():
    p,_,_=example();g,r=plan_grid(p,8,8,[],[spec()]);x,y=g
    assert r[0]['status']=='ESTAÇÕES INSERIDAS'
    for a in (-1.42,-1.85):assert min(abs(v-a) for v in x)<1e-8
    for a in (-.17,.25):assert min(abs(v-a) for v in y)<1e-8
    dx,dy=np.diff(x),np.diff(y)
    assert max(dx.max()/dy.min(),dy.max()/dx.min())<=MAX_ASPECT+1e-7
    nodes,quads,_,_=_rect_mesh([p],8,8,strip_specs_by_pad={'A':[spec()]})
    assert sum(n.area for n in nodes)==pytest.approx(p.B*p.L)
    assert sum(n.area*n.x for n in nodes)==pytest.approx(0.,abs=1e-8)
    assert sum(n.area*n.y for n in nodes)==pytest.approx(0.,abs=1e-8)


def test_rotated_pad_uses_local_axes():
    from dataclasses import replace
    p,_,_=example();p=replace(p,x=10.,y=20.,angle_deg=31.)
    a=radians(p.angle_deg);R=np.array([[cos(a),-sin(a)],[sin(a),cos(a)]])
    s=spec();s['origin_global']=(R@np.asarray(s['origin_global'])+[p.x,p.y]).tolist();s['normal_global']=(R@np.array([1.,0.])).tolist()
    g,r=plan_grid(p,8,8,[],[s]);assert r[0]['status']=='ESTAÇÕES INSERIDAS'
    assert min(abs(v+1.42) for v in g[0])<1e-8


def test_conflicts_and_oblique_not_silently_snapped():
    p,_,_=example();s=spec();g,r=plan_grid(p,8,8,[(0,'A',-1.425,.0)],[s]);assert g is None and r[0]['status']=='NÃO CONFORMADA'
    g,r=plan_grid(p,8,8,[],[{**s,'normal_global':[1.,1.]}]);assert g is None and 'oblíqua' in r[0]['reason']
    g,r=plan_grid(p,8,8,[],[{**s,'origin_global':[-3.,0.]}]);assert g is None and 'sem área' in r[0]['reason']
    from dataclasses import replace
    p=replace(p,footprint_local=((-2.,-1.),(2.,-1.),(2.,1.),(-2.,.8)))
    g,r=plan_grid(p,8,8,[],[s]);assert g is None and 'oblíquo' in r[0]['reason']


def test_real_conformed_strip_matches_on_two_nominal_grids():
    pytest.importorskip('openseespy.opensees')
    p,_,src=example()
    for n in (8,12):
        r=solve_network_opensees('A',[p],[],[NetworkLoad('A','101','ELU',800.)],spatial_actions=src,self_weight_factor=0,nx=n,ny=n,recover_plate_sections=True,allow_independent=True,discrete_strip_plans=[spec()],conform_local_strips=True)
        assert r.mesh_audit['strip_conformity_plan'][0]['status']=='ESTAÇÕES INSERIDAS'
        c=r.cases[0];assert c.status=='VERIFICAR',c.reason
        v=c.horizontal_audit['discrete_strip_patches'][0]
        assert v['status']=='EQUILÍBRIO DISCRETO — POR VERIFICAR',v
        assert v['target_geometry_match'] and v['geometry_hausdorff_m']<1e-7
        assert v['max_relative_residual']<1e-7
        json.dumps(r.mesh_audit,allow_nan=False)


def test_conforming_option_demands_plans():
    pytest.importorskip('openseespy.opensees')
    p,_,src=example()
    with pytest.raises(NetworkError,match='planos físicos'):
        solve_network_opensees('A',[p],[],[NetworkLoad('A','101','ELU',800.)],spatial_actions=src,self_weight_factor=0,allow_independent=True,conform_local_strips=True)


def test_head_intervals_preserve_full_width_and_reject_boundary_load():
    pytest.importorskip('openseespy.opensees')
    p,_,src=example()
    s={**spec(),'origin_global':[-1.42,0.],'strip_width_m':2.,'strip_length_m':.58}
    crossing={**s,'id':'boundary','origin_global':[-1.,0.],'strip_length_m':1.}
    narrow={**spec(),'id':'narrow'}
    r=solve_network_opensees('A',[p],[],[NetworkLoad('A','101','ELU',800.)],spatial_actions=src,self_weight_factor=0,nx=8,ny=8,recover_plate_sections=True,allow_independent=True,discrete_strip_plans=[s,crossing,narrow],conform_local_strips=True)
    c=r.cases[0];assert c.status=='VERIFICAR',c.reason
    rows={v['id']:v for v in c.horizontal_audit['discrete_strip_patches']}
    h=rows['strip']['head_flux'];assert h['status']=='INTERVALO NODAL — POR VERIFICAR',h
    assert h['head_ambiguous_nodes']==0
    assert h['head_lower_6d']==h['head_upper_6d']
    assert h['head_lower_6d'][2]==pytest.approx(-h['source_allocated_body_6d'][2],abs=1e-6)
    assert h['head_lower_6d'][4]==pytest.approx(-h['source_allocated_body_6d'][4],abs=1e-6)
    assert h['head_length_m']==pytest.approx(2.)
    h=rows['narrow']['head_flux'];assert h['status']=='INTERVALO NODAL — POR VERIFICAR',h
    assert h['head_ambiguous_nodes']==2
    for i in (2,3,4):assert h['head_lower_6d'][i]<=h['head_fixed_6d'][i]<=h['head_upper_6d'][i]
    h=rows['boundary']['head_flux'];assert h['status']=='NÃO AVALIÁVEL' and 'fronteira' in h['reason']


def test_head_export_and_convergence_uses_interval_endpoints(tmp_path):
    pytest.importorskip('openseespy.opensees')
    p,_,src=example()
    r=solve_network_opensees('A',[p],[],[NetworkLoad('A','101','ELU',800.)],spatial_actions=src,self_weight_factor=0,nx=8,ny=8,recover_plate_sections=True,allow_independent=True,discrete_strip_plans=[spec()],conform_local_strips=True)
    from footingsec7.convergence_audit import snapshot
    s=snapshot(r)
    assert any('/cabeca/Fz/head_lower_6d' in k for k in s['groups']['secções físicas'])
    from footingsec7.network_export import export_html,export_xlsx
    from openpyxl import load_workbook
    h=tmp_path/'audit.html';x=tmp_path/'audit.xlsx';export_html(r,h);export_xlsx(r,x)
    assert 'estações físicas das faixas' in h.read_text(encoding="utf-8") and 'limites de transferência nodal' in h.read_text(encoding="utf-8")
    w=load_workbook(x,read_only=True);assert {'Malha_faixas','Faixas_cabeca_intervalos'}<=set(w.sheetnames);w.close()


def test_source_inside_strip_and_crossing_wall_are_distinguished():
    pytest.importorskip('openseespy.opensees')
    from footingsec7.network_opensees3d import NetworkSpatialAction
    p,_,src=example()
    s={**spec(),'origin_global':[-.8,0.],'strip_width_m':2.,'strip_length_m':1.2}
    opts=dict(self_weight_factor=0,nx=8,ny=8,recover_plate_sections=True,allow_independent=True,discrete_strip_plans=[s],conform_local_strips=True)
    loads=[NetworkLoad('A','101','ELU',800.)]
    r=solve_network_opensees('A',[p],[],loads,spatial_actions=src,**opts)
    v=r.cases[0].horizontal_audit['discrete_strip_patches'][0]['head_flux']
    assert v['status']=='INTERVALO NODAL — POR VERIFICAR',v
    assert v['head_ambiguous_nodes']==0
    assert v['head_lower_6d'][2]==pytest.approx(-v['source_allocated_body_6d'][2],abs=1e-6)
    line=NetworkSpatialAction('A','101','ELU','WALL','line',640.,x1=-1.2,y1=0.,x2=1.2,y2=0.)
    r=solve_network_opensees('A',[p],[],loads,spatial_actions=[line,src[-1]],**opts)
    h=r.cases[0].horizontal_audit['discrete_strip_patches'][0]['head_flux']
    assert h['status']=='INTERVALO NODAL — POR VERIFICAR',h
    assert h['crossing_line_sources']==1
    assert h['head_ambiguous_nodes']==0
    assert h['head_lower_6d'][2]==pytest.approx(-h['source_allocated_body_6d'][2],abs=1e-6)
    # Source lies along the head: no physically unique attribution.
    from dataclasses import replace
    aligned=replace(line,x1=-.8,x2=-.8,y1=-.8,y2=.8)
    r=solve_network_opensees('A',[p],[],[NetworkLoad('A','101','ELU',800.,My_kNm=-512.)],spatial_actions=[aligned,src[-1]],**opts)
    h=r.cases[0].horizontal_audit['discrete_strip_patches'][0]['head_flux']
    assert h['status']=='NÃO AVALIÁVEL' and 'WALL' in h['reason']
