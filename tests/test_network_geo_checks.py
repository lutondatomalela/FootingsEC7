import pytest
from dataclasses import replace
from footingsec7.network_geo_checks import da1_variants,validate_da1_coverage,service_checks,bearing_checks
from footingsec7.data import Soil,ReactionTableConfig
from footingsec7.foundation_network import NetworkPad,NetworkPadResult,NetworkCaseResult,NetworkBeam,NetworkLoad,NetworkResult


def test_da1_explicit_cases_do_not_cross_factor_groups():
    cfg=ReactionTableConfig(ec7_mode='explicit_da1',c1_cases='101',c2_cases='102',sls_quasi_permanent_cases='302')
    cases={('101','ELU'),('102','ELU'),('302','ELS_QP')}
    validate_da1_coverage(cfg,cases)
    assert da1_variants(cfg,'101','ELU')==[('C1 G_fav',1.),('C1 G_unf',1.35)]
    assert da1_variants(cfg,'102','ELU')==[('C2 G_A2',1.)]
    with pytest.raises(ValueError):validate_da1_coverage(cfg,cases-{('102','ELU')})
    with pytest.raises(ValueError):validate_da1_coverage(cfg,cases-{('302','ELS_QP')})
    with pytest.raises(ValueError):validate_da1_coverage(cfg,cases|{('103','ELU')})


def sample(kind='ELU',name='A'):
    # 400 kN at x=0.25, y=0 in local geometry B=L=2 m; Aeff=3 m².
    p=NetworkPad(name,0,0,2,2,15000.)
    r=NetworkCaseResult('101 C1 G_fav',kind,'VERIFICAR','test',pads=[NetworkPadResult(name,400,400,0,200,1.,10.,0.,0.,'CONTACTO TOTAL')])
    r.contact_points=[dict(pad=name,x_m=x,y_m=y,area_m2=1.,soil_R_kN=R,soil_Rx_kN=0.,soil_Ry_kN=0.,displacement_Z_mm=w) for x,y,R,w in [(-.5,-.5,50.,-5.),(-.5,.5,50.,-5.),(.5,-.5,150.,-15.),(.5,.5,150.,-15.)]]
    return r,p


def test_qrd_effective_area_and_no_sigma_adm_conversion():
    c,p=sample();s=Soil(geotechnical_input_mode='limit',limit_state='uls',q_rd_kpa=130.,q_rd_source='Estudo geotécnico de teste',q_rd_scope='both')
    v=bearing_checks(c,[p],{'A':1.},s)[0]
    assert v['effect']==pytest.approx(400/3)
    assert v['ratio']==pytest.approx(400/3/130)
    assert v['status']=='NÃO OK'
    s.limit_state='sls';s.sigma_adm_kpa=400
    assert bearing_checks(c,[p],{'A':1.},s)[0]['ratio'] is None


def test_rectangular_bearing_rotation_invariance():
    c,p=sample();s=Soil(geotechnical_input_mode='limit',limit_state='uls',q_rd_kpa=200.,q_rd_source='Teste',q_rd_scope='C1')
    v=bearing_checks(c,[p],{'A':1.},s)[0]
    for row in c.contact_points:row['x_m'],row['y_m']=-row['y_m'],row['x_m']
    q=bearing_checks(c,[replace(p,angle_deg=90.)],{'A':1.},s)[0]
    assert q['effect']==pytest.approx(v['effect'])
    assert q['status']=='LIMITE SATISFEITO — VERIFICAR'


def test_missing_or_union_not_approximated():
    c,p=sample();s=Soil()
    assert bearing_checks(c,[],{},s)[0]['status']=='POR VERIFICAR'
    c.status='NÃO OK';assert bearing_checks(c,[p],{},s)==[]


def test_els_nodal_max_and_difference():
    c,p=sample('ELS_QP');s=Soil(settlement_limit_mm=12.,differential_settlement_limit_mm=15.)
    assert service_checks(c,s)[0]['effect']==15
    assert service_checks(c,s)[0]['status']=='NÃO OK'
    c.pads.append(replace(c.pads[0],name='B'))
    c.contact_points += [dict(r,pad='B',x_m=r['x_m']+5,displacement_Z_mm=r['displacement_Z_mm']-20) for r in c.contact_points]
    v=service_checks(c,s)
    assert v[2]['effect']==pytest.approx(20.)
    assert v[3]['effect']==pytest.approx(.004)
    assert v[3]['status']=='NÃO OK'


def test_real_opensees_service_and_capacity():
    pytest.importorskip('openseespy.opensees')
    from footingsec7.network_opensees3d import solve_network_opensees
    pads=[NetworkPad('A',0,0,2,2,15000.),NetworkPad('B',5,0,2,2,15000.)]
    b=[NetworkBeam('A','B',.4,.5,name='AB')]
    loads=[NetworkLoad(p.name,case,kind,300.) for p in pads for case,kind in [('101 C1 G_fav','ELU'),('302 ELS G_ELS','ELS_QP')]]
    res=solve_network_opensees('Teste',pads,b,loads,nx=4,ny=4,self_weight_factor=0.)
    assert all(c.status=='VERIFICAR' for c in res.cases)
    for c in res.cases:
        if c.kind=='ELU':
            v=bearing_checks(c,pads,{'A':1.,'B':1.},Soil(analysis_mode='drained'))
            assert all(x['limit']>0 for x in v)
        else:
            v=service_checks(c,Soil())
            assert v[0]['effect']==pytest.approx(max(-p['displacement_Z_mm'] for p in c.contact_points if p['pad']=='A'))
            assert sum(p['area_m2']*(-p['displacement_Z_mm']) for p in c.contact_points if p['pad']=='A')/4==pytest.approx(5.,abs=.001)
            assert v[2]['effect']==pytest.approx(0.,abs=.001)


def test_pure_torsion_can_exceed_design_friction_without_net_horizontal_force():
    from footingsec7.network_contact_audit import sliding_design_screen
    rows=[dict(x_m=x,y_m=0.,soil_R_kN=100.,soil_Rx_kN=0.,soil_Ry_kN=hy,mu=.5) for x,hy in [(-1.,-50.),(1.,50.)]]
    r=sliding_design_screen(rows,gamma_phi=1.25)
    assert r['Hd_kN']==0 and r['Rd_kN']==80
    assert r['torque_utilization_bound']==pytest.approx(1.25)
    assert r['torque_bound_exceeded'] and not r['translation_bound_exceeded']
    assert r['status']=='LIMITE NECESSÁRIO EXCEDIDO'


def test_explicit_service_pressure_and_minimum_contact_limits():
    c,p=sample('ELS_QP');c.pads[0].contact_fraction=.7
    checks=service_checks(c,Soil(q_sls_limit=180.,min_contact_ratio_sls_pct=80.))
    assert checks[1]['status']=='NÃO OK' and checks[1]['ratio']==pytest.approx(200/180)
    assert checks[2]['status']=='NÃO OK' and checks[2]['ratio']==pytest.approx(80/70)


def test_els_kind_mismatch_rejected():
    cfg=ReactionTableConfig(sls_quasi_permanent_cases='302')
    with pytest.raises(ValueError,match='Classe ELS'):
        validate_da1_coverage(cfg,{('101','ELU'),('302','ELS_F')})


def test_export_exposes_actual_geo_limit_and_reference(tmp_path):
    from footingsec7.network_export import export_xlsx, export_html
    from openpyxl import load_workbook
    c,p=sample('ELS_QP');c.horizontal_audit['geo_checks']=service_checks(c,Soil(settlement_limit_mm=12.))
    res=NetworkResult('Sintético',[c]);x=tmp_path/'memoria.xlsx';h=tmp_path/'memoria.html'
    export_xlsx(res,x);export_html(res,h)
    wb=load_workbook(x,read_only=True); rows=list(wb['GEO_ELS'].values); wb.close()
    v=dict(zip(rows[0],rows[1]));assert v['effect']==15 and v['limit']==12 and v['status']=='NÃO OK'
    assert '6.6.2' in v['reference'] and 'Winkler' in v['note']
    assert '6.6.2' in h.read_text(encoding="utf-8") and 'Deslocamento vertical descendente máximo' in h.read_text(encoding="utf-8")
