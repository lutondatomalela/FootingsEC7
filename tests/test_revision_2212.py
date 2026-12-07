from types import SimpleNamespace
import pytest
from footingsec7.mef_peak_audit import weighted_quantile,shell_peaks,beam_end_balance,FIELDS
from footingsec7.vertical_estimate import soil_reference_limits,estimate,reference_limit_warning
from footingsec7.data import Soil
from footingsec7.convergence_audit import compare_pair
from test_convergence_2211 import state

def test_area_percentile_keeps_true_maximum():
    rows=[dict(pad='A',area_m2=99.5,element=1,center_x_m=0,center_y_m=0,**{k:10. for k in FIELDS}),dict(pad='A',area_m2=.5,element=2,center_x_m=1,center_y_m=1,**{k:-100. for k in FIELDS})]
    r=shell_peaks(rows)
    assert all(x['p99']==10 and x['maximum']==100 and x['signed_peak']==-100 and x['area_above_p99']==pytest.approx(.005) for x in r)
    assert rows[1]['Mxx_kNm_m']==-100
    with pytest.raises(ValueError):weighted_quantile([(1,0)],.99)

def test_beam_preserves_equilibrated_large_force():
    b=dict(name='V',global_A=(0,0),global_B=(5,0),global_force_A=(0,0,400,0,2000,0),global_force_B=(0,0,-400,0,-4000,0))
    r=beam_end_balance([b])[0];assert r['residual_force_kN']==0 and r['residual_moment_kNm']==0
    assert b['global_force_B'][4]==-4000

def test_reference_only_active_limit_and_no_silent_change():
    assert soil_reference_limits('parameters','sls',400,250,25)==(250,25)
    assert soil_reference_limits('limit','uls',400,0,25)==('',25)
    assert soil_reference_limits('sigma_adm','uls',400,0,25)==(400,25)
    rec=estimate('reference',dict(dq_kPa=400,dw_mm=30),1.3,1.3,'study')
    assert reference_limit_warning(rec,Soil(geotechnical_input_mode='limit',sigma_adm_kpa=400,settlement_limit_mm=25))
    assert rec['ks_kN_m3']==pytest.approx(400000/30)

def test_no_beam_is_not_missing_but_other_missing_domains_remain():
    a,b=state(),state(8)
    for s in (a,b):s['not_applicable']=['vigas'];s['groups']['vigas']={}
    t=compare_pair(a,b);assert t['groups']['vigas']['status']=='NÃO APLICÁVEL' and t['stable']
    b['missing']['punçoamento']=['incomplete'];assert not compare_pair(a,b)['stable']

def test_signed_punching_reverse_shear_is_not_clipped():
    from footingsec7.calc import punching_check,solve_no_tension_contact
    from footingsec7.data import ActionSet,Geometry,Materials,Reinforcement
    g=Geometry(B=1.3,L=1.3,h=.5,bx=.4,ly=.25,D=1.,column_offset_y=-.45,c_nom=.075)
    a=ActionSet('101',100.,Mx=-30.)
    # Deliberately impose reaction greater than the point load, to isolate
    # the control-volume sign regression independent of the contact solver.
    c=solve_no_tension_contact(300.,-90.,0.,g.B,g.L)
    r=Reinforcement('x',0,1000,500,1000,12,100,1130,419,350,50,200)
    result=punching_check(c,a,g,Materials(),r,r,dead_factor=0.)
    reverse=[v for v in result['perimeters'] if v['Rsoil_net_kN']>a.N]
    assert reverse
    assert all(v['Vred_kN']==pytest.approx(a.N-v['Rsoil_net_kN']) and v['reverse_shear'] for v in reverse)

def test_sigma_adm_comparison_independent_of_source():
    from footingsec7.calc import _append_sls_checks,solve_no_tension_contact
    for n,expected in [(100,'OK'),(500,'NÃO OK')]:
        c=solve_no_tension_contact(n,0,0,1,1);rows=[]
        _append_sls_checks(rows,[],Soil(geotechnical_input_mode='sigma_adm',sigma_adm_kpa=400),'302',c,{})
        assert rows[0].status==expected

def test_real_single_plate_explicit_and_no_fictitious_beam():
    pytest.importorskip('openseespy.opensees')
    from footingsec7.foundation_network import NetworkPad,NetworkLoad,NetworkError
    from footingsec7.network_opensees3d import solve_network_opensees
    pads=[NetworkPad('A',0,0,2,2,15000,h=.5)]
    loads=[NetworkLoad('A','302','ELS_QP',400.)]
    with pytest.raises(NetworkError):solve_network_opensees('A',pads,[],loads,self_weight_factor=0,nx=4,ny=4)
    r=solve_network_opensees('A',pads,[],loads,self_weight_factor=0,nx=4,ny=4,allow_independent=True)
    c=r.cases[0];assert c.status=='VERIFICAR',c.reason
    assert not c.beam_actions and c.total_up_kN==pytest.approx(400,abs=1e-4)
