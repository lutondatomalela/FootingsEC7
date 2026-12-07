from copy import deepcopy
from math import pi
import numpy as np
import pytest
from footingsec7.foundation_network import NetworkCaseResult,NetworkPadResult,NetworkResult
from footingsec7.data import Materials,Geometry
from footingsec7.common_envelope import project_case,coverage_by_element,apply_element_coverage,evaluate
from footingsec7.network_design_checks import beam_biaxial_shear_torsion_screen,beam_shear_torsion_bounds
from footingsec7.section_biaxial import section_response,check_biaxial,candidate_bars,check_candidate_biaxial
from footingsec7.d_region_geometry import audit_stm_geometry
from test_d_region_geometry_2328 import fixture


def make_case(case='101',kind='ELU'):
    pads=[NetworkPadResult('A',1,1,0,350,1,24,0,0,'VERIFICAR')]
    values=[(10,20,1,1,2),(-90,3,7,-4,8),(20,-60,2,2,-15),(15,12,4,50,5),(0,0,0,1,0)]
    return NetworkCaseResult(case,kind,'VERIFICAR','test',pads=pads,plate_elements=[dict(zip(('Mxx_kNm_m','Myy_kNm_m','Mxy_kNm_m','Vx_kN_m','Vy_kN_m'),v),pad='A',element=i) for i,v in enumerate(values)],beam_actions=[dict(name='V',span_sections=[dict(section='A',x_m=0,actions=[0,0,1,0,2,0])])])


def test_projection_preserves_signed_governing_rows():
    c=make_case();cfg={'members':[dict(name='A',angle_deg=17)],'beams':[dict(name='V')]};q=project_case(c,cfg)
    assert len(q.plate_elements)<len(c.plate_elements)
    from math import radians,cos,sin
    a=radians(17);u,v=cos(a),sin(a)
    def values(e):
        x,y,t=(e[k] for k in ('Mxx_kNm_m','Myy_kNm_m','Mxy_kNm_m'));q,r=e['Vx_kN_m'],e['Vy_kN_m'];w=abs((y-x)*u*v+t*(u*u-v*v))
        return [abs(x*u*u+y*v*v+2*t*u*v)+w,abs(x*v*v+y*u*u-2*t*u*v)+w,abs(q*u+r*v),abs(-q*v+r*u)]
    assert np.max([values(e) for e in c.plate_elements],axis=0)==pytest.approx(np.max([values(e) for e in q.plate_elements],axis=0))
    assert c.beam_actions==q.beam_actions
    assert all(e in c.plate_elements for e in q.plate_elements)


def test_coverage_blocks_missing_element_and_missing_span():
    a,b=make_case(),make_case('302','ELS_QP');b.plate_elements=[];b.beam_actions[0]['span_sections']=[]
    cfg={'members':[dict(name='A')],'beams':[dict(name='V')]}
    r=NetworkResult('test',[a,b],design_screen=[dict(element='A',section='x — ambas',complete=True),dict(element='V',section='Viga',complete=True)])
    cov,invalid=apply_element_coverage(r,cfg);assert not any(v['complete'] for v in cov);assert len(invalid)==1
    assert not any(v['complete'] for v in r.design_screen)
    with pytest.raises(ValueError,match='bloqueada'):evaluate([a,a],[('101','ELU'),('302','ELS_QP')],cfg,[],None)


def test_biaxial_uniform_compression_and_tension_exact():
    mat=Materials(fck=30);bars=[(x,z,314.) for x in (-150.,150.) for z in (-250.,250.)]
    from footingsec7.foundation import concrete_properties
    cp=concrete_properties(mat);a=section_response(400,600,bars,mat,[.002,0,0])['actions']
    expected=-(cp['fcd']*(400*600-4*314)+400*4*314)/1000
    assert a==pytest.approx([expected,0,0],abs=1e-8)
    a=section_response(400,600,bars,mat,[-.001,0,0])['actions'];assert a==pytest.approx([200*4*314/1000,0,0],abs=1e-8)

@pytest.mark.parametrize('plane',[[.0002,.001,-.0008],[.001,.0006,.0009],[-.0005,0,0]])
def test_biaxial_manufactured_equilibrium(plane):
    mat=Materials(fck=30);bars=[(x,z,314.) for x in (-150.,150.) for z in (-250.,250.)];a=section_response(400,600,bars,mat,plane)['actions'];q=check_biaxial(400,600,bars,mat,a)
    assert q['equilibrium_ok'] and q['strain_domain_ok'];assert q['recovered']==pytest.approx(a,abs=1e-5)


def test_biaxial_extreme_tension_cannot_find_equilibrium():
    bars=[(x,z,314.) for x in (-150.,150.) for z in (-250.,250.)];q=check_biaxial(400,600,bars,Materials(fck=30),[1e5,0,0]);assert not q['equilibrium_ok'];assert q['status'].startswith('NÃO DEMONSTRADO')


def test_candidate_minimum_eccentricity_both_axes():
    mat=Materials(fck=30);beam={'b':.5,'h':.65};candidate={'beam_bar_diameter_mm':20,'beam_stirrup_diameter_mm':10,'As_provided':4*pi*20**2/4}
    r=check_candidate_biaxial(beam,candidate,.05,mat,[-100,0,0,0,0,0]);assert len(r['checks'])==4;assert r['minimum_eccentricities_mm']==pytest.approx([650/30,20]);assert r['actions'][4:]==[0,0]


def test_biaxial_shear_includes_concomitant_horizontal_component():
    mat=Materials(fck=30);base=[0,0,200,25,100,0];args=(500,700,600,50,10,20,mat)
    v=beam_shear_torsion_bounds(base,*args);a=beam_biaxial_shear_torsion_screen(base,*args);b=beam_biaxial_shear_torsion_screen([0,300,200,25,100,0],*args)
    assert a['interaction_biaxial_screen']==pytest.approx(v['interaction']);assert b['interaction_biaxial_screen']>a['interaction_biaxial_screen'];assert b['Asw_s_required_closed_loop_mm2_mm']>=v['Asw_s_required_mm2_mm']


def test_tie_bar_cross_section_must_fit_nodal_zone():
    n,ms,ld,g=fixture();g['nodal_volumes']={'A':dict(center_xyz=n['A'],dimensions_m=[.19,.10,.19])}
    r=audit_stm_geometry(n,ms,ld,Materials(fck=30),**g)
    assert len(r['tie_node_checks'])==2 and all(not x['passed'] for x in r['tie_node_checks'])
    assert any('Varão atravessa' in x for x in r['blockers'])


def test_trace_base_mesh_controls_only_oblique_plate(monkeypatch):
    from footingsec7.foundation_network import NetworkPad
    from footingsec7.partition_audit import complementary_plans
    import footingsec7.oblique_strip_mesh as m
    from test_integral_oblique_2222 import plan
    p=NetworkPad('U',0.,0.,4.,2.,15000.,footprint_local=((-2.,-1.),(2.,-1.),(2.,1.),(-2.,.8)))
    plans=complementary_plans([plan(normal=(1.,0.))],[p]);calls=[]
    real=m.constrained_quads
    def record(base,boundaries,anchors,h,**kw):
        calls.append(h);return real(base,boundaries,anchors,h,**kw)
    monkeypatch.setattr(m,'constrained_quads',record)
    for r in plans:r['trace_base_mesh']=[12,12]
    mesh,rows=m.plan_oblique(p,8,8,[],plans)
    assert mesh is not None and calls==pytest.approx([2/12])
    assert all(r['trace_base_mesh']==[12,12] for r in rows)
    plans[0]['trace_base_mesh']=[8,8]
    with pytest.raises(Exception,match='incompatíveis'):m.plan_oblique(p,8,8,[],plans)


def test_unnamed_beam_does_not_claim_coverage():
    c=make_case();c.beam_actions[0]['name']=''
    cov,_=coverage_by_element([c],{'members':[{'name':'A'}],'beams':[{'start':'A','end':'B'}]})
    assert cov[0]['complete'] and not cov[1]['complete']
