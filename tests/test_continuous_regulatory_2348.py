import copy
from dataclasses import asdict,replace
import numpy as np
import pytest
from shapely.geometry import box
from footingsec7.data import Materials,Soil,Geometry
from footingsec7.foundation_network import NetworkPad,NetworkBeam,NetworkLoad,NetworkError
from footingsec7.network_opensees3d import NetworkSpatialAction,NetworkFriction3D
from footingsec7.network_continuous_solver import solve_network_continuous
from footingsec7.network_continuous_sections import ContinuousFieldAudit,joint_region,wrench_at,shifted
from footingsec7.continuous_regulatory import *

P=[NetworkPad('A',0,0,1.2,1.2,15000,h=.5),NetworkPad('B',2.4,.2,1.2,1.2,15000,h=.5)]
B=[NetworkBeam('A','B',.4,.5,name='AB')]
F=NetworkFriction3D(.5,10000,'synthetic')
L=[NetworkLoad('A','1','ELU',100,3,4,2,1,1),NetworkLoad('B','1','ELU',100)]
S=[NetworkSpatialAction('A','1','ELU','A','point',100,3,4,Hx_kN=2,Hy_kN=1,Mz_kNm=1),NetworkSpatialAction('B','1','ELU','B','point',100,x1=2.4,y1=.2)]
M=Materials(fck=30)

@pytest.fixture(scope='module')
def real():
    pytest.importorskip('openseespy.opensees')
    r=asdict(solve_network_continuous('test',P,B,L,sources=S,beam_dead_factors={('1','ELU'):1.},friction_contact=F,step=.3))
    assert r['cases'][0]['status']=='VERIFICAR',r['cases'][0]['reason'];return r

@pytest.fixture(scope='module')
def audit(real):return ContinuousFieldAudit(real,real['cases'][0],P,B,S,1.)


def test_wrench_transport():
    a=wrench_at([[2,3]],[[1,2,4,1,2,3]],[1,1]);assert a==pytest.approx([1,2,4,9,-2,3]);assert shifted(a,[1,1],[0,0])==pytest.approx(wrench_at([[2,3]],[[1,2,4,1,2,3]]))


def test_joint_geometry():
    r,p=joint_region(P[0],P,B,.3);assert r.area>1.44;assert list(p)==['AB'];assert p['AB']['line'].length==pytest.approx(.4)

@pytest.mark.parametrize('bad',[0,-1,float('nan'),5])
def test_joint_bad_extension(bad):
    with pytest.raises((NetworkError,ValueError)):joint_region(P[0],P,B,bad)


def test_independent_source_and_element_equilibrium(audit):
    assert audit.verified_source_count==2;assert audit.nodal_residual_max<1e-5;assert audit.element_residual_max<1e-6;assert max(abs(np.asarray(audit.physical_global_residual)))<1e-5

@pytest.mark.parametrize('e',[.2,.3,.5])
def test_cut_equilibrium(audit,e):
    r,ports=joint_region(P[0],P,B,e);q=audit.control_volume(r,ports,[0,0]);assert q['all_ports_attributed'];assert len(q['ports'])==1;assert q['ports'][0]['mixed_elements']>0;assert max(abs(np.asarray(q['discrete_residual'])))<1e-5;assert not q['design_eligible']
    port=q['ports'][0];w=shifted(port['discrete_wrench_global'],port['center_m'],[0,0]);assert np.asarray(q['discrete_external'])+w==pytest.approx([0]*6,abs=1e-5)


def test_region_partition(audit):
    from shapely.geometry import box
    l=audit.domain.intersection(box(-10,-10,1.2,10));r=audit.domain.difference(l);w=audit.physical(audit.domain,[0,0]);a=audit.physical(l,[0,0]);b=audit.physical(r,[0,0]);
    for key in ('applied','ground_quadrature','ground_reconstructed'):assert a[key]+b[key]==pytest.approx(w[key],abs=1e-6)


def test_physical_point_on_cut(audit):
    with pytest.raises(NetworkError,match='pontual'):audit.physical(audit.domain.intersection(box(-10,-10,0,10)),[0,0])

@pytest.mark.parametrize('bad',['source','case','point','field','geometry','duplicate'])
def test_reject_inconsistent_archive(real,bad):
    r=copy.deepcopy(real);c=r['cases'][0];s=S
    if bad=='source':s=[replace(S[0],N_kN=101),replace(S[1],N_kN=99)]
    elif bad=='case':s=[replace(S[0],case='x'),S[1]]
    elif bad=='point':c['contact_points'][0]['shape_weights'][0]+=.01
    elif bad=='field':c['nodal_equilibrium']['continuous_field']['elements'][0]['global_nodal_forces'][0][0]+=1
    elif bad=='geometry':r['mesh_audit']['geometry_sha256']='bad'
    elif bad=='duplicate':c['contact_points'][1]['point']=c['contact_points'][0]['point']
    with pytest.raises(NetworkError):ContinuousFieldAudit(r,c,P,B,s,1.)


def test_normative_parameters():
    rows=ec2_parameters(M);r={x['symbol']:x['value'] for x in rows};assert r['fcd']==20;assert r['fyd']==pytest.approx(500/1.15);assert r['sigma_strut_cracked']==pytest.approx(10.56);assert r['sigma_CCC']==pytest.approx(17.6);assert r['sigma_CCT']==pytest.approx(14.96);assert r['sigma_CTT']==pytest.approx(13.2);assert r['kmax']==1.5;assert r['phi_min_footing']==10;assert all(x['clause'] and x['origin'] and x['unit'] for x in rows)

@pytest.mark.parametrize('bad',[replace(M,fck=55),replace(M,gamma_s=0),replace(M,alpha_cc=1.1)])
def test_invalid_materials(bad):
    with pytest.raises(ValueError):ec2_parameters(bad)

@pytest.mark.parametrize('phi',[10,16,25,32,40])
def test_anchorage_reference(phi):
    fyd=500/1.15;a=anchorage_reference(M,phi,1.,fyd);b=anchorage_reference(M,phi,.7,fyd);assert b['fbd_MPa']==pytest.approx(.7*a['fbd_MPa']);assert b['lb_rqd_mm']==pytest.approx(a['lb_rqd_mm']/.7);assert b['lbd_mm']>=max(10*phi,100);assert b['eta2']==pytest.approx(min(1,(132-phi)/100));assert b['alpha']==[1]*5

@pytest.mark.parametrize('args',[(0,1,200),(16,.8,200),(16,.7,-1),(16,.7,500)])
def test_invalid_anchorage(args):
    with pytest.raises(ValueError):anchorage_reference(M,*args)


def test_trial_reinforcement():
    t=trial_footing(M,.5,.075,16,150);assert t['d_mean_mm']==409;assert t['As_mm2_m']==pytest.approx(np.pi*16**2/4*1000/150);assert t['axes'][0]['d_mm']==417;assert t['axes'][1]['d_mm']==401;assert all(r['minimum_area_comparison'] for r in t['axes']);assert not t['design_eligible']

@pytest.mark.parametrize('args',[(.5,.075,8,150),(.5,.075,16,30),(.1,.075,16,150)])
def test_trial_reinforcement_invalid(args):
    with pytest.raises(ValueError):trial_footing(M,*args)


def test_punching_geometry(audit):
    g=Geometry(B=1.2,L=1.2,h=.5,bx=.3,ly=.3,column_shape='rectangular',column_offset_x=0.,column_offset_y=0.,c_nom=.075);t=trial_footing(M,.5,.075,16,150);r=punching_contours(audit,P[0],g,t)
    assert len(r)==4;assert r[0]['u_physical_m']==pytest.approx(1.2+2*np.pi*.5*.409,rel=1e-4);assert r[-1]['outside_footing_area_m2']>0;assert r[0]['vRd_c_reference_MPa']==pytest.approx(4*t['vRd_base_MPa']);assert all(not x['design_eligible'] for x in r)


def test_punching_outside(audit):
    g=Geometry(B=1.2,L=1.2,h=.5,bx=.3,ly=.3,column_offset_x=.6)
    with pytest.raises(NetworkError):punching_contours(audit,P[0],g,trial_footing(M,.5,.075,16,150))


def test_common_trials(audit):
    r,p=joint_region(P[0],P,B,.3);q=audit.control_volume(r,p,[0,0]);q.update(pad='A',extension_m=.3);z=common_beam_trials([q],M);assert len(z)==4;assert z[0]['ratio']>=z[-1]['ratio'];assert all(not x['design_eligible'] for x in z)


def test_common_trials_case_identity(audit):
    r,p=joint_region(P[0],P,B,.3);q=audit.control_volume(r,p,[0,0]);q.update(pad='A',extension_m=.3)
    with pytest.raises(ValueError):common_beam_trials([q,q],M)


def test_da1_parameters():
    a,b=geo_parameters(Soil(phi_k_deg=30));assert a['sets']=='A1+M1+R1';assert b['sets']=='A2+M2+R1';assert a['phi_d_deg']==pytest.approx(30);assert b['phi_d_deg']==pytest.approx(24.79128,rel=1e-5);assert b['gamma_cu']==1.4;assert a['gamma_G_unf']==1.35 and b['gamma_Q_unf']==1.3


def test_coverage_ids():
    a=[('1','ELU'),('2','ELU')];assert coverage(a,a)['complete'];assert not coverage(a,[a[0],a[0]])['complete'];assert coverage(a,[a[0]])['missing']==[['2','ELU']];assert not coverage([],[])['complete']


def test_pressure_gate():
    soil=Soil(geotechnical_input_mode='limit',limit_state='sls',sigma_adm_kpa=400,sigma_adm_type='gross');s={'kind':'ELS_QP','case':'302','metrics':{'A':{'q_peak_kPa':410,'sample_settlement_max_mm':27}}};a=service_screen(s,soil,dry_base_confirmed=True);assert a[0]['utilization']==pytest.approx(1.025);assert all(r['status'].startswith('EXCEDE') for r in a);assert all(not r['design_eligible'] for r in a);assert service_screen(s,soil)[0]['limit'] is None;s['kind']='ELU';assert service_screen(s,soil)==[]


def test_pressure_net_not_compared():
    soil=Soil(geotechnical_input_mode='limit',limit_state='sls',sigma_adm_kpa=400,sigma_adm_type='net',sigma0_reference_kpa=10);s={'kind':'ELS_QP','case':'302','metrics':{'A':{'q_peak_kPa':410,'sample_settlement_max_mm':27}}};assert service_screen(s,soil,dry_base_confirmed=True)[0]['limit'] is None


def test_pending_never_pass():assert all(not r['design_eligible'] and r['status']=='POR VERIFICAR' for r in pending_checks())


def test_raw_section_capture(real):
    f=real['cases'][0]['nodal_equilibrium']['continuous_field']
    assert f['raw_section_components']==['p11','p22','p12','m11','m22','m12','q1','q2']
    for e in f['elements']:
        for k in ('raw_local_section_resultants','raw_local_section_deformations'):
            a=np.asarray(e[k]);assert a.shape==(3,8) and np.all(np.isfinite(a))
