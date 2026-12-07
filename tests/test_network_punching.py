import math
import pytest
from footingsec7.foundation_network import NetworkPad,NetworkCaseResult,NetworkLoad,NetworkBeam
from footingsec7.network_opensees3d import NetworkSpatialAction,solve_network_opensees
from footingsec7.network_punching import tributaries,evaluate,_W,_moment
from footingsec7.data import Materials

STEEL=[dict(d_mm=400.,As_provided=2000.),dict(d_mm=380.,As_provided=2000.)]
MAT=Materials(fck=30)

def sample(p,n=12,q=100.):
    import numpy as np
    a=math.radians(p.angle_deg);c,s=math.cos(a),math.sin(a)
    pts=[]
    for i,x in enumerate(np.linspace(-p.B/2,p.B/2,n+1)):
        for j,y in enumerate(np.linspace(-p.L/2,p.L/2,n+1)):
            area=p.B*p.L/n**2*(.5 if i in (0,n) else 1)*(.5 if j in (0,n) else 1)
            pts.append(dict(pad=p.name,x_m=p.x+c*x-s*y,y_m=p.y+s*x+c*y,area_m2=area,q_effective_kPa=q,soil_R_kN=q*area))
    return pts

def test_concentric_analytic_punching_at_every_contour():
    p=NetworkPad('A',0,0,3,3,15000,h=.5)
    c=NetworkCaseResult('101','ELU','VERIFICAR','test',contact_points=sample(p))
    src=[NetworkSpatialAction('A','101','ELU','REACAO_NODAL:1','point',900)]
    r=evaluate(p,c,(0,0,.4,.4,'rectangular'),'1',src,STEEL,MAT,{})
    assert not r['edge'] and not r['interference']
    d=.39
    for a in r['perimeters']:
        z=a['a_m'];u=1.6+2*math.pi*z;area=.16+1.6*z+math.pi*z*z
        assert a['u_m']==pytest.approx(u,rel=1e-4)
        assert a['Rsoil_kN']==pytest.approx(area*100,rel=4e-4)
        assert a['Vred_kN']==pytest.approx(900-area*100,rel=4e-4)
        assert a['Mx_red_kNm']==pytest.approx(0,abs=1e-8)
        if z>0:assert a['vEd_MPa']==pytest.approx((900-area*100)/(u*390),rel=4e-4)
    assert r['face']['vEd_MPa']==pytest.approx(900/(1.6*390))
    assert r['governing']['a_m']<=2*d

def test_rotation_and_area_force_conservation():
    p=NetworkPad('A',10,-3,3,2,15000,h=.5,angle_deg=31)
    pts=sample(p,8)
    xy,cells,q,R=tributaries(p,pts)
    assert sum(R)==pytest.approx(600)
    pts[0]['area_m2']*=1.1
    with pytest.raises(ValueError,match='tributárias'):tributaries(p,pts)
    assert _moment(p,math.cos(math.radians(31))*40,-math.sin(math.radians(31))*40)==pytest.approx((40,0))

def test_edge_is_diagnostic_and_does_not_count_free_edge():
    p=NetworkPad('A',0,0,2,2,15000,h=.5)
    c=NetworkCaseResult('101','ELU','VERIFICAR','test',contact_points=sample(p))
    src=[NetworkSpatialAction('A','101','ELU','REACAO_NODAL:1','point',400,x1=-.8)]
    r=evaluate(p,c,(-.8,0,.4,.4,'rectangular'),'1',src,STEEL,MAT,{})
    assert r['edge'] and r['face']['u_m']==pytest.approx(1.2)
    assert any(v['clipped'] for v in r['perimeters'])
    assert 'fundamentar' in r['governing']['method']

def test_beam_global_force_sign_and_real_equilibrium():
    pytest.importorskip('openseespy.opensees')
    p=[NetworkPad('A',0,0,3,3,15000,h=.5),NetworkPad('B',5,0,3,3,15000,h=.5)]
    b=[NetworkBeam('A','B',.4,.5,name='V')]
    loads=[NetworkLoad('A','101','ELU',200),NetworkLoad('B','101','ELU',700)]
    src=[NetworkSpatialAction('A','101','ELU','REACAO_NODAL:1','point',200),NetworkSpatialAction('B','101','ELU','REACAO_NODAL:2','point',700,x1=5)]
    c=solve_network_opensees('test',p,b,loads,spatial_actions=src,self_weight_factor=0,nx=8,ny=8,recover_plate_sections=True).cases[0]
    assert c.status=='VERIFICAR',c.reason
    for pad,source,pr,side,node in zip(p,src,c.pads,('A','B'),('1','2')):
        # Beam internal vertical force has same sign as N acting on plate.
        beamN=c.beam_actions[0]['global_force_'+side][2]
        assert source.N_kN+beamN==pytest.approx(pr.R_soil_kN,abs=1e-5)
        r=evaluate(pad,c,(0,0,.4,.4,'rectangular'),node,[source],STEEL,MAT,{})
        assert r['face']['beam_N_inside_kN']==pytest.approx(beamN)
        assert r['face']['downward_inside_kN']==pytest.approx(pr.R_soil_kN)
        # At each perimeter retain coincident beam force, not add it a second time.
        assert all(v['downward_inside_kN']==pytest.approx(pr.R_soil_kN) for v in r['perimeters'])

def test_wall_interference_is_retained():
    p=NetworkPad('A',0,0,3,3,15000,h=.5)
    c=NetworkCaseResult('101','ELU','VERIFICAR','test',contact_points=sample(p))
    src=[NetworkSpatialAction('A','101','ELU','REACAO_NODAL:1','point',200),NetworkSpatialAction('A','101','ELU','REACAO_LINEAR:2','line',700,x1=-1,x2=1)]
    r=evaluate(p,c,(0,0,.4,.4,'rectangular'),'1',src,STEEL,MAT,{})
    assert r['interference']
    assert r['face']['downward_inside_kN']==pytest.approx(340.)

def test_corrected_ec2_face_limit():
    from footingsec7.foundation import punching_vrdmax
    assert punching_vrdmax(Materials(fck=30,alpha_cc=1,gamma_c=1.5))==pytest.approx(4.224)

def test_centered_clipped_uniform_reference():
    p=NetworkPad('A',0,0,1.3,1.3,15000,h=.5)
    c=NetworkCaseResult('101','ELU','VERIFICAR','test',contact_points=sample(p))
    src=[NetworkSpatialAction('A','101','ELU','REACAO_NODAL:1','point',169)]
    r=evaluate(p,c,(0,0,.4,.4,'rectangular'),'1',src,STEEL,MAT,{})
    assert not r['edge'] and any(v['clipped'] for v in r['perimeters'])
    assert all(v['beta']==pytest.approx(1) for v in r['perimeters'][1:] if v['Vred_kN']>1e-8)
    assert r['face']['vEd_MPa']==pytest.approx(169/(1.6*390))

def test_u0_edge_corner_caps():
    from footingsec7.foundation import punching_u0
    assert punching_u0(.8,.3,.2,[0,2,1,1],'rectangular',1.9)==pytest.approx(.9)
    assert punching_u0(.8,.3,.2,[0,2,0,1],'rectangular',1.1)==pytest.approx(.6)
    assert punching_u0(.8,.3,.2,[1,2,1,1],'rectangular',2.2)==pytest.approx(2.2)

def test_isolated_face_no_soil_credit_and_correct_resistance():
    from footingsec7.calc import punching_check
    from footingsec7.data import ContactResult,ActionSet,Geometry,Reinforcement
    g=Geometry(B=3,L=3,h=.5,bx=.4,ly=.4,D=.5)
    c=ContactResult(900,0,0,100,0,0,100,100,{},True,9,1,0,0,contact_polygon=[(-1.5,-1.5),(1.5,-1.5),(1.5,1.5),(-1.5,1.5)])
    reb=Reinforcement('x',0,2000,500,2000,16,100,2000,390,350,50,200)
    r=punching_check(c,ActionSet('101',900),g,MAT,reb,reb,dead_factor=0)
    assert r['vRdmax_MPa']==pytest.approx(4.224)
    assert r['vEd0_MPa']==pytest.approx(900/(1.6*390))
