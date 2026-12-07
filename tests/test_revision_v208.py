from dataclasses import replace
from math import cos,sin,radians
import pytest
from footingsec7.foundation_network import NetworkPad,NetworkBeam,NetworkLoad,NetworkError
from footingsec7.network_opensees3d import (_rect_mesh,NetworkFriction3D,solve_network_opensees,NetworkSpatialAction)
from footingsec7.network_interfaces import validated_continuity_pairs
from footingsec7.network_contact_audit import contact_metrics,sliding_design_screen
from footingsec7.network_dependencies import network_components,compose_networks
from footingsec7.network_adaptive_mesh import adaptive_rectangle,quad_weights
from footingsec7.interface_estimate import estimate_interface,contact_settings
from footingsec7.data import ProjectData


def test_seam_only_heterogeneous_soil_real():
    pytest.importorskip('openseespy.opensees')
    pads=[NetworkPad('A',-1,0,2,2,10000,h=.5),NetworkPad('B',1,0,2,3,20000,h=.5)]
    loads=[NetworkLoad('A','101','ELU',150.,Hx_kN=10.),NetworkLoad('B','101','ELU',250.,Hx_kN=20.)]
    fc=NetworkFriction3D(.4,8000.,'test',{'A':dict(mu=.4,kt_kN_m3=8000.,reference='A test'),'B':dict(mu=.5,kt_kN_m3=16000.,reference='B test')})
    r=solve_network_opensees('test',pads,[],loads,friction_contact=fc,self_weight_factor=0,nx=4,ny=4,continuity_pairs=[['A','B']]);c=r.cases[0]
    assert c.status=='VERIFICAR',c.reason
    assert c.total_up_kN==pytest.approx(400,rel=1e-6)
    assert sum(v['area_m2'] for v in c.contact_points)==pytest.approx(10)
    assert {v['kt_kN_m3'] for v in c.contact_points}=={8000,16000}
    assert {v['mu'] for v in c.contact_points}=={.4,.5}
    assert c.horizontal_audit['resultant_friction_ratio']<1


def test_adaptive_preserves_anchors_area_and_affine_weights():
    a=[(0,'A',.15,-1.2),(1,'A',.15884,1.3)]
    xy,faces,areas,center,joins=adaptive_rectangle(1,4,8,4,a)
    assert sum(areas.values())==pytest.approx(4.)
    assert xy[joins[0,'A']]==pytest.approx(a[0][2:]);assert xy[joins[1,'A']]==pytest.approx(a[1][2:])
    assert sum(xy[i][0]*v for i,v in areas.items())==pytest.approx(0,abs=1e-8)
    for q in faces[:10]:
        corners=[xy[i] for i in q];p=tuple(sum(v[i] for v in corners)/4 for i in (0,1));w=quad_weights(corners,p)
        assert sum(w)==pytest.approx(1.);assert w.min()>=0
    with pytest.raises(NetworkError,match='pontos físicos'):
        adaptive_rectangle(1,4,8,4,[(0,'A',.2,1.),(1,'A',.205,1.)])


def test_saturated_node_not_global_failure_and_design_bound():
    rows=[dict(x_m=i,y_m=0.,area_m2=a,soil_R_kN=n,soil_Rx_kN=t,soil_Ry_kN=0.,mu=.5,friction_ratio=t/(.5*n)) for i,(a,n,t) in enumerate([(1,100,50),(3,300,30)])]
    m=contact_metrics(rows);assert m['peak_friction_ratio']==1;assert m['resultant_friction_ratio']==pytest.approx(.4);assert m['saturated_area_fraction']==pytest.approx(.25)
    g=sliding_design_screen(rows,gamma_phi=1.25);assert g['utilization']==pytest.approx(.5);assert g['max_design_local_ratio']==pytest.approx(1.25);assert not g['provenance']
    assert 'POR VERIFICAR' in g['combined_field_status']


def test_continuity_component_graph_and_rotated_seam_mesh():
    r=radians(27);a=NetworkPad('A',0,0,2,2,10000,h=.5,angle_deg=27);b=NetworkPad('B',2*cos(r),2*sin(r),2,3,20000,h=.5,angle_deg=27)
    nodes,*_= _rect_mesh([a,b],4,4,continuity_pairs=[['A','B']])
    assert len(validated_continuity_pairs([a,b],nodes,[['A','B']]))>=5
    assert network_components(dict(members=[dict(name='A'),dict(name='B')],beams=[],continuity_pairs=[['A','B']]))==[('A','B')]


def test_estimated_heterogeneous_contact_keeps_distinct_values():
    a=estimate_interface(30,1,.3,10000);b=estimate_interface(30,1,.3,20000)
    d=contact_settings({'A':(a,a.reference('test','local')),'B':(b,b.reference('test','local'))});f=NetworkFriction3D(**d)
    assert f.for_pad('B').kt_kN_m3==pytest.approx(2*f.for_pad('A').kt_kN_m3)
    with pytest.raises(NetworkError,match='não definido'):f.for_pad('C')


def test_preliminary_design_preserves_governing_case():
    from footingsec7.foundation_network import NetworkResult,NetworkCaseResult,NetworkPadResult
    from footingsec7.network_design_screen import design_screen
    p=ProjectData();pad=NetworkPadResult('A',100,100,0,100,1.,1.,0,0,'VERIFICAR')
    e=dict(pad='A',element=42,Mxx_kNm_m=30.,Myy_kNm_m=20.,Mxy_kNm_m=5.)
    c=NetworkCaseResult('101','ELU','VERIFICAR','test',[pad],plate_elements=[e]);qp=NetworkCaseResult('302','ELS_QP','VERIFICAR','test',[pad],plate_elements=[dict(e,Mxx_kNm_m=15.)])
    result=NetworkResult('test',[c,qp]);cfg=dict(members=[dict(name='A',B=1.5,L=1.5,h=.5)],beams=[])
    rows=design_screen(result,cfg,[dict(name='A',geometry=dict(c_nom=.05))],p)
    assert rows[0]['MEd_case']=='101' and rows[0]['MEd']==35
    assert rows[0]['QP_case']=='302' and rows[0]['wk_mm']>=0
    assert rows[0]['status']=='POR VERIFICAR'


def test_max_geometry_lock_never_increases_original(monkeypatch):
    from footingsec7 import batch
    from footingsec7.data import CalculationError
    p=ProjectData();original=(p.geometry.B,p.geometry.L,p.geometry.h);seen=[]
    monkeypatch.setattr(batch,'validate_project',lambda p:None)
    def failure(pr):
        seen.append((pr.geometry.B,pr.geometry.L,pr.geometry.h));raise CalculationError('resultante fora')
    monkeypatch.setattr(batch,'calculate_project',failure)
    with pytest.raises(CalculationError,match='Limite de implantação'):
        batch.auto_size_project(p,max_dimensions=original,max_iterations=3)
    assert seen==[original]
    assert (p.geometry.B,p.geometry.L,p.geometry.h)==original


def test_identical_generated_estimates_preserve_two_origins():
    a=estimate_interface(30,1,.3,15000)
    def config(x,y,source):
        fr=dict(mu=a.mu,kt_kN_m3=a.kt,reference=a.reference(source,'local'))
        return dict(name=x+y,analysis_engine='opensees3d',members=[dict(name=x),dict(name=y)],beams=[dict(name=x+y,start=x,end=y)],friction_contact=fr)
    c=compose_networks([config('A','B','origem A'),config('B','C','origem B')],'R');fr=c['friction_contact']
    assert not fr.get('by_pad')
    assert fr['reference'].count('origem A')==1 and fr['reference'].count('origem B')==1
