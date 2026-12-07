import math
import pytest
from footingsec7.foundation_network import NetworkPad,NetworkCaseResult
from footingsec7.network_opensees3d import NetworkSpatialAction
from footingsec7.network_punching import evaluate
from footingsec7.punching_closure import audit_outer_actual
from test_network_punching import sample,STEEL,MAT

@pytest.mark.parametrize('a',[.8,1.,1.2])
def test_actual_outer_integration_additional_load(a):
    p=NetworkPad('A',0,0,6,6,15000,h=.5)
    c=NetworkCaseResult('101','ELU','VERIFICAR','test',contact_points=sample(p,q=40))
    # Second load is outside u1 but inside exterior control volume.
    src=[NetworkSpatialAction('A','101','ELU','REACAO_NODAL:1','point',1000),NetworkSpatialAction('A','101','ELU','REACAO_NODAL:2','point',100,x1=.99)]
    r=evaluate(p,c,(0,0,.4,.4,'rectangular'),'1',src,STEEL,MAT,{},radii_override=(a,))
    g=next(g for g in r['perimeters'] if g['a_m']==a)
    assert g['downward_inside_kN']==pytest.approx(1100)
    assert g['Rsoil_kN']==pytest.approx(40*(.16+1.6*a+math.pi*a*a),rel=4e-4)
    assert r['interference']
    prop=dict(aout_m=a,perimeter_checks=[dict(case='101',contour_kind='exterior 6.54',effect_MPa=.01,resistance_MPa=2.,status='OK GEOMÉTRICO')])
    audit_outer_actual(prop,'101',r)
    q=prop['perimeter_checks'][0]
    assert q['status']=='POR VERIFICAR' and q['actual_Vred_kN']==pytest.approx(g['Vred_kN']) and q['effect_MPa']==g['vEd_MPa']

def test_outer_never_improves_original_or_accepts_missing():
    p=dict(aout_m=1.,perimeter_checks=[dict(case='101',contour_kind='exterior 6.54',effect_MPa=1.5,resistance_MPa=1.,status='NÃO OK')])
    audit_outer_actual(p,'101',None,error='sem geometria')
    assert p['perimeter_checks'][0]['status']=='NÃO OK'
    p['perimeter_checks'][0]['status']='OK GEOMÉTRICO'
    audit_outer_actual(p,'101',None,error='sem geometria')
    assert p['perimeter_checks'][0]['status']=='POR VERIFICAR'

@pytest.mark.parametrize('mu,kt',[(.4,8000.),(.6,12000.),(.8,18000.)])
@pytest.mark.parametrize('moment',[0.,180.])
def test_contact3d_real_normal_friction_equilibrium(monkeypatch,mu,kt,moment):
    pytest.importorskip('openseespy.opensees')
    import footingsec7.network_opensees3d as net
    from footingsec7.foundation_network import NetworkBeam,NetworkLoad
    monkeypatch.setattr(net,'_contact_attempts',lambda f,t,policy='auto':[('Contact3D',20)])
    p=[NetworkPad('A',0,0,2,2,15000,h=.5),NetworkPad('B',5,0,2,2,15000,h=.5)]
    b=[NetworkBeam('A','B',.4,.5,name='V')]
    loads=[NetworkLoad('A','101','ELU',250.,Mx_kNm=moment,Hx_kN=10.,Hy_kN=5.,Mz_kNm=3.),NetworkLoad('B','101','ELU',300.)]
    r=net.solve_network_opensees('test',p,b,loads,friction_contact=net.NetworkFriction3D(mu,kt,'Synthetic'),self_weight_factor=0,nx=4,ny=4,recover_plate_sections=True).cases[0]
    assert r.status=='VERIFICAR',r.reason
    assert r.horizontal_audit['contact_method']=='Contact3D'
    assert sum(v['soil_R_kN'] for v in r.contact_points)==pytest.approx(550.,abs=1e-5)
    assert sum(v['soil_Rx_kN'] for v in r.contact_points)==pytest.approx(-10.,abs=1e-5)
    assert sum(v['soil_Ry_kN'] for v in r.contact_points)==pytest.approx(-5.,abs=1e-5)
    assert r.nodal_equilibrium['status']=='EQUILIBRIO_NODAL_LIVRE_CONFORME'
    for v in r.contact_points:
        assert v['soil_R_kN']==pytest.approx(v['area_m2']*15000*max(0,-v['displacement_Z_mm']/1000),abs=1e-5)
        assert math.hypot(v['soil_Rx_kN'],v['soil_Ry_kN'])<=mu*v['soil_R_kN']+1e-5
    if moment:assert any(v['soil_R_kN']<1e-8 for v in r.contact_points)


def test_fallback_is_not_allowed_on_chained_seams():
    from footingsec7.network_opensees3d import _contact_attempts
    assert ('Contact3D',10) in _contact_attempts(True,[])
    assert all(k!='Contact3D' for k,n in _contact_attempts(True,[(1,2,'A','B')]))


def test_all_344_wall_sections_retained_even_if_unavailable():
    from footingsec7.network_plate_sections import plate_cuts_for_network
    p=NetworkPad('A',0,0,20,20,15000,h=.5)
    src=[NetworkSpatialAction('A','101','ELU',f'LINE_{i}','line',1.,x1=-9+i*.1,x2=-8.95+i*.1,y1=0.,y2=0.) for i in range(172)]
    cuts,missing=plate_cuts_for_network([p],[],src,[])
    assert len(cuts)==len(missing)==344
    assert len(set(missing))==344
    assert all(c['status']=='NÃO AVALIÁVEL' and c['Mnn_kNm'] is None for c in cuts)

@pytest.mark.parametrize('angle',[0.,31.,90.])
def test_irregular_wrench_with_rotated_axes_and_surface_reactions(angle):
    from footingsec7.d_region_stm import irregular_demand
    p=NetworkPad('A',2,3,6,6,15000,h=.5,angle_deg=angle)
    co,si=math.cos(math.radians(angle)),math.sin(math.radians(angle))
    pts=sample(p,q=40)
    # uniform local soil traction of (-2,+1) kPa
    for v in pts:
        v['soil_Rx_kN']=(-2*co-si)*v['area_m2'];v['soil_Ry_kN']=(-2*si+co)*v['area_m2']
    c=NetworkCaseResult('101','ELU','VERIFICAR','test',contact_points=pts)
    # local +20,+10 kN point force and +7 kNm torsion at the origin
    src=[NetworkSpatialAction('A','101','ELU','REACAO_NODAL:1','point',1000.,x1=2,y1=3,Hx_kN=20*co-10*si,Hy_kN=20*si+10*co,Mz_kNm=7.)]
    r=evaluate(p,c,(0,0,.4,.4,'rectangular'),'1',src,STEEL,MAT,{},radii_override=(.9,))
    g=next(g for g in r['perimeters'] if g['a_m']==.9)
    a=.16+1.6*.9+math.pi*.9**2
    assert g['wrench_6d_local']==pytest.approx([20-2*a,10+a,-1000+40*a,0.,0.,7.],rel=4e-4,abs=1e-7)
    d=irregular_demand(dict(governing=g))
    assert d['required_boundary_wrench_6d_local']==pytest.approx([-v for v in g['wrench_6d_local']])


@pytest.mark.parametrize('P,a,z',[(100.,.3,.4),(300.,.5,.4),(600.,.8,.5)])
def test_stm_matches_both_volume_force_partitions(P,a,z):
    from footingsec7.d_region_stm import verify_control_volume_stm
    from test_punching_closure217 import truss
    n,ms,loads,faces=truss(P,a,z,area_t=2000.,area_s=100000.)
    detail=dict(volume_wrench_6d_local=[0,0,-P,0,0,0],required_boundary_wrench_6d_local=[0,0,P,0,0,0])
    r=verify_control_volume_stm(detail,n,ms,{'C':loads['C']},{'A':loads['A'],'B':loads['B']},MAT,loaded_faces=faces)
    assert r['interior']['passed'] and r['boundary']['passed'] and r['stm']['equilibrium_ok']
    # Balanced entire model but partition does not match FE actions.
    r=verify_control_volume_stm(detail,n,ms,{'C':(0,0,-P*.9)},{'A':(0,0,P*.45),'B':(0,0,P*.45)},MAT)
    assert r['status'].startswith('NÃO OK') and r['stm'] is None
    # Same force, wrong moment: load redistribution between boundary nodes.
    r=verify_control_volume_stm(detail,n,ms,{'C':loads['C']},{'A':(0,0,P*.6),'B':(0,0,P*.4)},MAT)
    assert not r['boundary']['passed']
