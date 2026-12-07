import pytest
from footingsec7.foundation_network import NetworkPad, NetworkPadResult, NetworkCaseResult
from footingsec7.network_opensees3d import NetworkSpatialAction
from footingsec7.independent_sections import recover
from footingsec7.data import Materials, Geometry
from test_network_punching import sample

STEEL={k:dict(d_mm=d,bar_diameter_mm=12.,bar_spacing_mm=150.,As_provided=753.98223686) for k,d in [('x',419.),('y',407.)]}

def example(q=100.,weight=180.,p=None,g=None):
    p=p or NetworkPad('A',0.,0.,3.,3.,15000.,h=.5)
    g=g or Geometry(B=p.B,L=p.L,h=p.h,bx=.4,ly=.4,D=.5,c_nom=.075)
    pts=sample(p,8,q)
    N=q*p.B*p.L-weight
    s=[NetworkSpatialAction('A','101','ELU','REACAO_NODAL:1','point',N,x1=p.x,y1=p.y),NetworkSpatialAction('A','101','ELU','PESO_SAPATA_ATERRO_MENOS_IMPULSAO','area',weight)]
    c=NetworkCaseResult('101','ELU','VERIFICAR','test',pads=[NetworkPadResult('A',q*p.B*p.L,q*p.B*p.L,0,q,1,1,0,0,'VERIFICAR')],contact_points=pts)
    return p,c,s,g

def test_exact_uniform_net_pressure_and_anchor():
    p,c,s,g=example();r=recover(p,c,s,g,Materials(),STEEL)
    assert len(r['sections'])==8 and len(r['anchorage'])==4
    for v in r['sections']:
        length=1.3-(v['d_mm']/1000 if v['location']=='a_d' else 0)
        assert v['V_kN']==pytest.approx(80*3*length)
        assert v['M_kNm']==pytest.approx(80*3*length**2/2)
        assert v['tension_face']=='inferior'
    for a in r['anchorage']:
        d=STEEL[a['axis']]['d_mm']/1000;x=a['x_m']
        assert a['Fs_kN']==pytest.approx(80*3*x*(1.5-x/2-.15*.4)/(.9*d))
        assert a['available_mm']==pytest.approx(1000*x-75)
        assert a['status']!='OK'

def test_reverse_pressure_is_signed():
    p,c,s,g=example(q=10.,weight=180.)
    r=recover(p,c,s,g,Materials(),STEEL)
    assert all(v['M_kNm']<0 and v['tension_face']=='superior' for v in r['sections'])
    assert all(v['status'].startswith('REGIÃO D') for v in r['anchorage'])

def test_reject_extra_point_and_nonconservative_load():
    p,c,s,g=example()
    with pytest.raises(ValueError,match='único pilar'):recover(p,c,s+[s[0]],g,Materials(),STEEL)
    from dataclasses import replace
    with pytest.raises(ValueError,match='Equilíbrio vertical'):recover(p,c,[replace(s[0],N_kN=10),s[1]],g,Materials(),STEEL)

def test_rotated_pad_and_short_console():
    p,c,s,g=example(p=NetworkPad('A',11.,-2.,1.3,1.3,15000.,h=.5,angle_deg=31),g=Geometry(B=1.3,L=1.3,h=.5,bx=1.1,ly=.3,D=.5,c_nom=.075),weight=10.)
    r=recover(p,c,s,g,Materials(),STEEL)
    assert all(v['status'].startswith('REGIÃO D') for v in r['sections'] if v['axis']=='x' and v['location']=='a_d')
    assert all(v['status'].startswith('REGIÃO D') for v in r['anchorage'] if v['axis']=='x')

def test_anchorage_constraint_changes_catalogue_not_moment():
    from footingsec7.network_rebar_search import choose_pair
    g=Geometry(B=1.8,L=1.8,h=.5,bx=.4,ly=.4,D=.5,c_nom=.075)
    mat=Materials();demands=[(150.,70.,100.),(150.,70.,100.)]
    result=choose_pair(demands,g,mat,anchorage={'x':[(175.,175.)],'y':[(175.,175.)]})
    assert result is not None
    for r,details in result:
        assert 'anchorage_screen_utilization' in details
        assert details['screen_utilization']>=details['anchorage_screen_utilization']
        assert r.MEd_kNm_per_m==150 and r.As_required_mm2_per_m>0
    if max(v['screen_utilization'] for _,v in result)<=1:
        assert max(r.diameter_mm for r,_ in result)<=16

def test_serializable_recovery_and_exports(tmp_path):
    import json
    from footingsec7.foundation_network import NetworkResult
    from footingsec7.network_export import export_html,export_xlsx
    from openpyxl import load_workbook
    p,c,s,g=example();c.horizontal_audit['independent_sections']=recover(p,c,s,g,Materials(),STEEL)
    json.dumps(c.horizontal_audit,allow_nan=False)
    r=NetworkResult('test',[c]);path=tmp_path/'test.html';export_html(r,path);assert 'Consolas independentes' in path.read_text(encoding='utf-8')
    x=tmp_path/'test.xlsx';export_xlsx(r,x)
    w=load_workbook(x,read_only=True);assert 'Consolas_cortes_fisicos' in w.sheetnames;assert 'Consolas_amarracao' in w.sheetnames;w.close()

def test_90_bend_geometry_mandrel_and_no_reclassification():
    from footingsec7.anchorage_bend import screen_bend_90
    from footingsec7.foundation import concrete_properties
    from math import pi
    mat=Materials();geo=Geometry(B=1.8,L=1.8,h=.5,bx=.4,ly=.4,D=.5,c_nom=.075)
    r=screen_bend_90(geo,mat,phi=20.,spacing=120.,d_mm=415.,other_phi=20.,checks=[dict(sigma_sd_MPa=100.,x_m=.25)])
    assert r['mandrel_concrete_min_mm']==pytest.approx(100*pi*20**2/4*(1/60+1/40)/concrete_properties(mat)['fcd'])
    assert r['mandrel_mm']>=140 and r['required_length_mm']>=200
    assert r['geometry_screen_satisfied'] and r['status'].startswith('ALTERNATIVA GEOMÉTRICA')
    r=screen_bend_90(geo,mat,phi=20.,spacing=120.,d_mm=415.,other_phi=20.,checks=[dict(sigma_sd_MPa=430.,x_m=.25)])
    assert not r['geometry_screen_satisfied']
    assert r['status']=='ALTERNATIVA INSUFICIENTE'

def test_real_single_pad_contact_and_physical_resultants():
    pytest.importorskip('openseespy.opensees')
    from footingsec7.network_opensees3d import solve_network_opensees
    from footingsec7.foundation_network import NetworkLoad
    p,c,s,g=example()
    r=solve_network_opensees('A',[p],[],[NetworkLoad('A','101','ELU',900.)],spatial_actions=s,self_weight_factor=0,nx=8,ny=8,recover_plate_sections=True,allow_independent=True)
    actual=r.cases[0];assert actual.status=='VERIFICAR',actual.reason
    audit=recover(p,actual,s,g,Materials(),STEEL)
    assert len(audit['sections'])==8
    assert abs(audit['balance']['vertical_residual_kN'])<1e-5
    assert all(abs(v)<1e-5 for v in audit['balance']['discrete_moment_residual_kNm'])
    # Symmetry of an independent central point load; compare the two opposed faces.
    for axis in ('x','y'):
        cuts=[v for v in audit['sections'] if v['axis']==axis and v['location']=='face']
        assert cuts[0]['M_kNm']==pytest.approx(cuts[1]['M_kNm'],rel=1e-8)
