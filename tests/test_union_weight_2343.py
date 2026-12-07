import numpy as np
import pytest
from shapely.geometry import box
from shapely.affinity import translate
from footingsec7.network_concrete_weight import moments,plan_weight,equivalent_load,section_at,recover_sections
from footingsec7.foundation_network import NetworkPad,NetworkBeam,NetworkError


def pads():return [NetworkPad('A',0,0,2,2,10000,h=.5),NetworkPad('B',6,0,2,2,10000,h=.5)]
def beam(**kw):return NetworkBeam('A','B',.4,.5,name='AB',**kw)

@pytest.mark.parametrize('x0,x1,y0,y1',[(0,4,-.2,.2),(1,3,0,.4),(-2,1,-1,2),(0,1,1,2)])
def test_exact_rect_integrals(x0,x1,y0,y1):
    p=box(x0,y0,x1,y1)
    expected=[(x1**(k+1)-x0**(k+1))/(k+1)*(y1-y0) for k in range(4)]
    expected += [(x1**(k+1)-x0**(k+1))/(k+1)*(y1*y1-y0*y0)/2 for k in range(2)]
    assert moments(p)==pytest.approx(expected,abs=1e-10)

def test_hole_and_union():
    p=box(0,0,5,4).difference(box(1,1,2,3));assert moments(p)==pytest.approx(moments(box(0,0,5,4))-moments(box(1,1,2,3)))

def test_pad_overlap():
    rows,a=plan_weight(pads(),[beam()]);assert a['overlap_plate_volume_m3']==pytest.approx(.4)
    assert a['net_beam_volume_m3']==pytest.approx(.8);assert a['union_volume_m3']==pytest.approx(4.8)
    assert rows[0]['integrals'][1]==pytest.approx(4.8)

def test_beam_overlap_order_invariant():
    p=pads()+[NetworkPad('C',3,-3,1,1,10000,h=.5),NetworkPad('D',3,3,1,1,10000,h=.5)]
    b=[beam(),NetworkBeam('C','D',.4,.5,name='CD')];r,a=plan_weight(p,b);r2,a2=plan_weight(p,b[::-1]);assert a==a2
    assert a['overlap_beam_volume_m3']==pytest.approx(.08)

def test_different_heights_block():
    with pytest.raises(NetworkError):plan_weight(pads(),[NetworkBeam('A','B',.4,.6,name='AB')])

def test_duplicate_names_block():
    with pytest.raises(NetworkError):plan_weight(pads(),[beam(),beam()])

def test_full_uniform_consistent_load():
    p=box(0,-.2,6,.2);r=dict(length=6,direction=(1,0),integrals=moments(p),density=12.5,polygon=p,name='U')
    a,b,ga,gb=equivalent_load(r,1.)
    assert a==pytest.approx([0,0,-15,0,15,0]);assert b==pytest.approx([0,0,-15,0,-15,0])
    assert ga==pytest.approx(a);assert gb==pytest.approx(b)
    sections,res=recover_sections(r,1,-a,-b);assert res==pytest.approx([0]*6,abs=1e-9)
    assert sections[1]['x_m']==pytest.approx(3.)

def test_asymmetric_load_and_torsion_balance():
    p=box(1,.1,3,.3);r=dict(length=6,direction=(0,1),integrals=moments(p),density=12.5,polygon=p,name='U')
    a,b,ga,gb=equivalent_load(r,1.35);W=6.75
    assert a[2]+b[2]==pytest.approx(-W);assert a[3]+b[3]==pytest.approx(-.2*W)
    assert a[4]+b[4]-6*b[2]==pytest.approx(2*W)
    assert ga[4]+gb[4]==pytest.approx(-.2*W)
    assert section_at(r,1.35,-a,6)==pytest.approx(-b,abs=1e-9)

@pytest.mark.parametrize('factor',[0,1,1.35])
def test_resultants_and_sections(factor):
    rows,_=plan_weight(pads(),[beam()]);r=rows[0];a,b,*_=equivalent_load(r,factor)
    assert a[2]+b[2]==pytest.approx(-20*factor);assert section_at(r,factor,-a,6)==pytest.approx(-b,abs=1e-9)

@pytest.mark.parametrize('angle',[(6,0),(3.6,4.8)])
@pytest.mark.parametrize('factor',[0.,1.,1.35])
def test_real_network_weight(angle,factor):
    pytest.importorskip('openseespy.opensees')
    from footingsec7.foundation_network import NetworkLoad
    from footingsec7.network_opensees3d import solve_network_opensees,NetworkSpatialAction
    p=[pads()[0],NetworkPad('B',*angle,2,2,10000,h=.5)]
    b=[beam()];_,budget=plan_weight(p,b)
    loads=[NetworkLoad(z.name,'302','ELS_QP',250) for z in p]
    sources=[s for z in p for s in (NetworkSpatialAction(z.name,'302','ELS_QP','N','point',200,x1=z.x,y1=z.y),NetworkSpatialAction(z.name,'302','ELS_QP','PESO','area',50))]
    result=solve_network_opensees('test',p,b,loads,nx=4,ny=4,self_weight_factor=0.,beam_dead_factors={('302','ELS_QP'):factor},spatial_actions=sources,recover_plate_sections=True,experimental_union_weight=True)
    r=result.cases[0];assert r.status=='VERIFICAR',r.reason
    assert r.total_down_kN==pytest.approx(500+budget['net_beam_volume_m3']*25*factor)
    assert r.total_up_kN==pytest.approx(r.total_down_kN,abs=1e-5)
    assert r.nodal_equilibrium['status']=='EQUILIBRIO_NODAL_LIVRE_CONFORME'
    row=r.beam_actions[0];assert row['uniform_weight_kN_m'] is None
    assert max(map(abs,row['span_balance_residual']))<1e-5
    assert result.mesh_audit['experimental_union_weight']==budget


def test_opensees_uniform_equivalence():
    ops=pytest.importorskip('openseespy.opensees')
    from footingsec7.opensees_runtime import OPENSEES_LOCK
    p=box(0,-.2,6,.2);r=dict(length=6,direction=(1,0),integrals=moments(p),density=12.5,polygon=p,name='U')
    a,b,ga,gb=equivalent_load(r,1.)
    outcomes=[]
    with OPENSEES_LOCK:
        for equivalent in (False,True):
            try:
                ops.wipe();ops.model('basic','-ndm',3,'-ndf',6)
                ops.node(1,0,0,0);ops.node(2,6,0,0);ops.fix(1,1,1,1,1,1,1)
                ops.geomTransf('Linear',1,0,0,1)
                ops.element('elasticBeamColumn',1,1,2,.2,31e6,12e6,.002,.0041667,.0026667,1)
                ops.timeSeries('Linear',1);ops.pattern('Plain',1,1)
                if equivalent:ops.load(1,*ga.tolist());ops.load(2,*gb.tolist())
                else:ops.eleLoad('-ele',1,'-type','-beamUniform',0.,-5.,0.)
                ops.constraints('Plain');ops.numberer('Plain');ops.system('BandGeneral');ops.algorithm('Linear');ops.integrator('LoadControl',1);ops.analysis('Static');assert ops.analyze(1)==0
                end=np.array(ops.eleResponse(1,'localForce'))
                if equivalent:end-=np.r_[a,b]
                outcomes.append((ops.nodeDisp(2),end))
            finally:ops.wipe()
    assert outcomes[0][0]==pytest.approx(outcomes[1][0],abs=1e-10)
    assert outcomes[0][1]==pytest.approx(outcomes[1][1],abs=1e-9)
