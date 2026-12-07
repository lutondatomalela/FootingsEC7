import pytest
from footingsec7.data import Materials,ProjectData
from footingsec7.network_design_checks import beam_shear_torsion_bounds,candidate_checks
from footingsec7.network_contact_audit import sliding_design_screen
from footingsec7.foundation_network import NetworkResult,NetworkCaseResult,NetworkPadResult
from footingsec7.network_summary import case_summary_rows


def test_concomitant_vt_interaction_matches_629():
    m=Materials(fck=30)
    r=beam_shear_torsion_bounds([0,0,100,10,0,0],500,500,393,75,16,20,m)
    assert r['interaction']==pytest.approx(100/r['VRdmax_kN']+10/r['TRdmax_kNm'])
    v=beam_shear_torsion_bounds([0,0,.6*r['VRdmax_kN'],.6*r['TRdmax_kNm'],0,0],500,500,393,75,16,20,m)
    assert v['interaction']==pytest.approx(1.2)
    assert v['Asw_s_required_mm2_mm']>0 and v['Asl_torsion_required_mm2']>0


def test_combined_sliding_witness():
    rows=[dict(x_m=x,y_m=0,soil_R_kN=100.,soil_Rx_kN=10.,soil_Ry_kN=y,mu=.5) for x,y in [(-1.,-10.),(1.,10.)]]
    v=sliding_design_screen(rows,gamma_phi=1.25,combined=True)
    assert v['combined_interaction']['lambda_upper']==pytest.approx(2**.5/4)
    assert v['combined_interaction']['status']=='CAMPO ADMISSÍVEL — MODELO DISCRETO'


def test_combined_sliding_detects_interaction_beyond_separate_bounds():
    # Each contact has design capacity 40. H=64 and M=64 are individually
    # below 80, but the pair needs sqrt(32^2+32^2)>40 at one or both nodes.
    rows=[dict(x_m=x,y_m=0,soil_R_kN=100.,soil_Rx_kN=32.,soil_Ry_kN=y,mu=.5) for x,y in [(-1.,-32.),(1.,32.)]]
    v=sliding_design_screen(rows,gamma_phi=1.25,combined=True)
    assert not v['translation_bound_exceeded'] and not v['torque_bound_exceeded']
    assert v['combined_interaction']['lambda_outer']>1
    assert v['status']=='LIMITE NECESSÁRIO EXCEDIDO'


def test_candidate_rows_and_summary_keep_numeric_acceptance(tmp_path):
    p=ProjectData();p.materials.fck=30
    case=NetworkCaseResult('101','ELU','VERIFICAR','Teste',pads=[NetworkPadResult('A',100,100,0,25,1,1,0,0,'CONTACTO TOTAL')])
    case.plate_elements=[dict(pad='A',element=1,Vx_kN_m=900.,Vy_kN_m=10.)]
    case.beam_actions=[dict(name='V1',end_A=[0,0,900,20,0,0],end_B=[0,0,10,0,0,0])]
    r=NetworkResult('Teste',[case]);r.design_screen=[dict(element='A',section='x — ambas',As_provided=1500.,d_mm=400.),dict(element='A',section='y — ambas',As_provided=1500.,d_mm=384.),dict(element='V1',section='Viga — ambos',d_mm=393.,beam_bar_diameter_mm=20.)]
    cfg={'members':[dict(name='A')],'beams':[dict(name='V1',b=.5,h=.5)]}
    candidate_checks(r,cfg,p)
    checks=case.horizontal_audit['ec2_candidate_checks'];assert len(checks)==4
    assert checks[0]['status']=='CANDIDATO DESFAVORÁVEL'
    assert checks[2]['status']=='CANDIDATO DESFAVORÁVEL'
    assert case.status=='VERIFICAR'
    assert next(case_summary_rows(r))['qualificacao_EC2_EC7']=='CANDIDATO EC2 DESFAVORÁVEL'
    from footingsec7.network_export import export_html,export_xlsx
    from openpyxl import load_workbook
    f=tmp_path/'a.html';x=tmp_path/'a.xlsx';export_html(r,f);export_xlsx(r,x)
    assert 'Triagem Vy–Vz–T' in f.read_text(encoding="utf-8")
    wb=load_workbook(x,read_only=True);assert 'EC2_comparacoes' in wb.sheetnames;wb.close()


def test_beam_search_combines_service_and_vt():
    from footingsec7.network_beam_search import choose_beam_candidate
    from footingsec7.data import Geometry
    m=Materials(fck=30);g=Geometry(h=.5,c_nom=.075)
    elu=[[0,0,90,8,90,0],[0,0,40,15,85,0]];qp=[[0,0,15,0,50,0]]
    r=choose_beam_candidate(elu,qp,qp,.5,.5,.075,g,m)
    assert r and r['screen_utilization']<=1
    assert r['wk_mm']<=m.crack_width_limit_mm
    assert r['Asw_s_provided_mm2_mm']>=r['Asw_s_required_mm2_mm']
    assert r['Asl_torsion_additional_required_mm2']>0
    assert r['d_mm']==pytest.approx(500-75-r['beam_stirrup_diameter_mm']-r['beam_bar_diameter_mm']/2)
    assert r['service_complete'] and 'regiões D' in r['reason']


def test_small_rotations_not_rounded_to_zero_in_reports():
    from footingsec7.network_export import _fmt
    assert _fmt(.002)=='0,002'
    assert _fmt(.0001234)=='0,0001234'


def test_incremental_rib_not_treated_as_complete_section():
    p=ProjectData();c=NetworkCaseResult('101','ELU','VERIFICAR','Teste')
    c.beam_actions=[dict(name='V1',internal_rib=True,end_A=[0,0,10,2,0,0],end_B=[0,0,10,2,0,0])]
    r=NetworkResult('Teste',[c]);r.design_screen=[dict(element='V1',section='Viga — ambos',d_mm=393.,beam_bar_diameter_mm=20.)]
    candidate_checks(r,{'members':[],'beams':[dict(name='V1',b=.5,h=.5)]},p)
    assert len(c.horizontal_audit['ec2_candidate_checks'])==1
    assert c.horizontal_audit['ec2_candidate_checks'][0]['status']=='POR VERIFICAR'
