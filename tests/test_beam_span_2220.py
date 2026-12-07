import pytest
from footingsec7.beam_span_actions import uniform_span_actions,beam_action_points
from footingsec7.foundation_network import NetworkPad,NetworkBeam,NetworkLoad
from footingsec7.network_opensees3d import solve_network_opensees,NetworkSpatialAction

def test_simple_supported_uniform():
    p,r=uniform_span_actions((0,0,30,0,0,0),(0,0,30,0,0,0),6,10)
    assert p[1]['x_m']==3
    assert p[1]['actions'][4]==-45
    assert max(map(abs,r))==0

def test_reject_inconsistent_end_forces():
    with pytest.raises(ValueError,match='Equilíbrio'):
        uniform_span_actions((0,0,30,0,0,0),(0,0,20,0,0,0),6,10)

@pytest.mark.parametrize('angle',[(6,0),(3.6,4.8)])
@pytest.mark.parametrize('factor',[0.,1.,1.35])
def test_real_uniform_weight(angle,factor):
    pytest.importorskip('openseespy.opensees')
    p=[NetworkPad('A',0,0,2,2,18000,h=.65),NetworkPad('B',*angle,2,2,18000,h=.65)]
    b=[NetworkBeam('A','B',.4,.75,name='VE')]
    loads=[NetworkLoad(x.name,'302','ELS_QP',200) for x in p]
    sources=[NetworkSpatialAction(x.name,'302','ELS_QP','N','point',200,x1=x.x,y1=x.y) for x in p]
    r=solve_network_opensees('test',p,b,loads,nx=4,ny=4,self_weight_factor=0.,beam_dead_factors={('302','ELS_QP'):factor},spatial_actions=sources,recover_plate_sections=True).cases[0]
    assert r.status=='VERIFICAR',r.reason
    assert r.total_down_kN==pytest.approx(400+45*factor)
    assert r.total_up_kN==pytest.approx(r.total_down_kN,abs=1e-5)
    assert r.nodal_equilibrium['status']=='EQUILIBRIO_NODAL_LIVRE_CONFORME'
    row=r.beam_actions[0]
    assert row['uniform_weight_kN_m']==pytest.approx(7.5*factor)
    assert max(map(abs,row['span_balance_residual']))<1e-5
    if factor:
        pts=beam_action_points(row)
        assert len(pts)==3
        assert abs(pts[1][0][4])>max(abs(pts[0][0][4]),abs(pts[-1][0][4]))

def test_uniform_global_audit_and_envelope():
    from types import SimpleNamespace
    from footingsec7.mef_peak_audit import beam_end_balance
    from footingsec7.network_export import envelopes
    a=(0,0,30,0,0,0);b=a
    p,res=uniform_span_actions(a,b,6,10)
    beam=dict(name='V',start='A',end='B',global_A=(0,0),global_B=(6,0),global_force_A=a,global_force_B=b,end_A=a,end_B=b,span_sections=p,uniform_weight_kN_m=10)
    assert beam_end_balance([beam])[0]['residual_force_kN']==0
    assert beam_end_balance([beam])[0]['residual_moment_kNm']==0
    c=SimpleNamespace(kind='ELU',case='101',status='VERIFICAR',pads=[],beam_actions=[beam],contact_points=[{}])
    # Use accepted numerical case with a pad; ELS data not read for this case.
    from footingsec7.foundation_network import NetworkPadResult
    c.pads=[NetworkPadResult('A',1,1,0,1,1,0,0,0,'OK')]
    c.contact_points=[{'pad':'A','uz_mm':0}]
    assert envelopes(SimpleNamespace(cases=[c]))[1][0]['My']==-45
