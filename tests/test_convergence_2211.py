import threading
from copy import deepcopy
import pytest
from footingsec7.convergence_audit import (GROUPS,ConvergenceLimits,compare_pair,run_convergence,snapshot,mesh_fingerprint,format_convergence)
from footingsec7.foundation_network import NetworkResult,NetworkCaseResult,NetworkPadResult,NetworkError,NetworkPad,NetworkBeam,NetworkLoad
from footingsec7.calculation_progress import calculation_progress,CalculationCancelled
from footingsec7.network_polygon_mesh import PolygonMeshQualityError


def state(n=4, v=100.):
    groups={g:{'ELU/101/A':(v,'kN','null')} for g in GROUPS}
    return dict(ids=['ELU/101'],statuses={'ELU/101':'VERIFICAR'},loads={'ELU/101':{('A','P','point'):[100.,0.,0.,0.,0.,0.]}},
        contact_methods={'ELU/101':['ENT',10]},physical_plates={'A':dict(elements=n*n,area_m2=4.,max_area_m2=4./n**2,fingerprint=str(n))},groups=groups,missing={g:[] for g in GROUPS},diagnostic={})

@pytest.mark.parametrize('group,delta,stable', [('pressões',2.1,False),('pressões',1.9,True),('assentamentos',2.1,False),('resultantes',1.1,False),('resultantes',.9,True),('vigas',5.1,True),('vigas',5.3,False),('secções físicas',4.9,True),('punçoamento',5.3,False),('armaduras necessárias',4.9,True)])
def test_threshold_by_quantity(group,delta,stable):
    a,b=state(),state(8);b['groups'][group]['ELU/101/A']=(100+delta,'kN','null')
    t=compare_pair(a,b)
    assert (t['groups'][group]['status']=='ESTÁVEL')==stable


def test_missing_or_changed_basis_does_not_pass():
    a,b=state(),state(8);b['groups']['punçoamento']['ELU/101/A']=(100.,'kN','new d')
    b['missing']['secções físicas']=['corte bloqueado']
    t=compare_pair(a,b)
    assert t['groups']['pressões']['status']=='ESTÁVEL'
    assert t['groups']['secções físicas']['status']=='INCOMPLETO'
    assert t['groups']['punçoamento']['status']=='INCOMPLETO'
    assert not t['stable']


def test_same_physical_mesh_and_changed_loads_are_rejected():
    a,b=state(),state(8);b['physical_plates']=deepcopy(a['physical_plates'])
    t=compare_pair(a,b);assert not t['valid_refinement'] and not t['stable']
    b=state(8);b['loads']['ELU/101'][('A','P','point')][0]=101.
    assert not compare_pair(a,b)['valid_refinement']


def test_two_consecutive_transitions_and_early_stop(monkeypatch):
    from footingsec7 import convergence_audit as ca
    calls=[]
    def solve(nx,ny):
        calls.append((nx,ny));return NetworkResult('test',[],mesh_audit={'used':[nx,ny]})
    monkeypatch.setattr(ca,'snapshot',lambda r:state(r.mesh_audit['used'][0]))
    a=run_convergence(solve,((4,4),(8,8),(12,12),(16,16)))
    assert a['recommended_mesh']==[12,12] and len(calls)==3
    assert all(v=='ESTÁVEL NAS DUAS TRANSIÇÕES' for v in a['summary'].values())
    assert '12' in format_convergence(a)


def test_geometric_rejection_not_a_refinement(monkeypatch):
    from footingsec7 import convergence_audit as ca
    monkeypatch.setattr(ca,'snapshot',lambda r:state(r.mesh_audit['used'][0]))
    def solve(nx,ny):
        if nx==4:raise PolygonMeshQualityError('qualidade')
        return NetworkResult('test',[],mesh_audit={'used':[nx,ny]})
    a=run_convergence(solve,((4,4),(8,8),(12,12)))
    assert a['recommended_mesh'] is None and len(a['transitions'])==1
    assert a['attempts'][0]['status']=='REJEITADA GEOMETRICAMENTE'


def test_cancellation_and_no_mesh_substitution():
    stop=threading.Event();stop.set()
    with calculation_progress(None,stop),pytest.raises(CalculationCancelled):
        run_convergence(lambda *_:pytest.fail('not called'))
    with pytest.raises(NetworkError,match='malha efetiva'):
        run_convergence(lambda *_:NetworkResult('test',[],mesh_audit={'used':[8,6]}))


def test_missing_real_data_is_not_zero():
    c=NetworkCaseResult('302','ELS_QP','VERIFICAR','test',pads=[NetworkPadResult('A',1,1,0,350,1,24,0,0,'VERIFICAR')],contact_points=[dict(pad='A',displacement_Z_mm=-27)])
    s=snapshot(NetworkResult('test',[c]));assert s['groups']['assentamentos']['ELS_QP/302/A/wmax'][0]==27
    assert s['missing']['resultantes'] and s['missing']['punçoamento']


def test_actual_opensees_refinement_and_load_balance():
    pytest.importorskip('openseespy.opensees')
    from footingsec7.network_opensees3d import solve_network_opensees,NetworkSpatialAction
    p=[NetworkPad('A',0,0,2,2,15000),NetworkPad('B',5,0,2,2,15000)]
    b=[NetworkBeam('A','B',.4,.5,name='V')]
    loads=[NetworkLoad('A','302','ELS_QP',250),NetworkLoad('B','302','ELS_QP',300)]
    src=[NetworkSpatialAction(n,'302','ELS_QP','P','point',v,x1=x,y1=0,x2=x,y2=0) for n,v,x in [('A',250,0),('B',300,5)]]
    def solve(nx,ny):return solve_network_opensees('test',p,b,loads,nx=nx,ny=ny,self_weight_factor=0.,spatial_actions=src,recover_plate_sections=True,auto_mesh_recovery=False)
    a=run_convergence(solve,((4,4),(6,6),(8,8)))
    assert len(a['transitions'])==2 and all(t['valid_refinement'] for t in a['transitions'])
    assert a['recommended_mesh'] is None # only ELS, no structural coverage
    for t in a['transitions']:
        assert t['groups']['resultantes']['status']=='ESTÁVEL'
        assert t['groups']['pressões']['compared']==4


def test_required_beam_steel_uses_actual_depth():
    from footingsec7.network_beam_search import choose_beam_candidate
    from footingsec7.foundation import concrete_properties
    from footingsec7.data import Geometry,Materials
    from math import sqrt
    mat=Materials();geo=Geometry();m=100.
    a=(0.,0.,20.,0.,m,0.)
    r=choose_beam_candidate([a],[(0.,0.,10.,0.,30.,0.)],[(0.,0.,12.,0.,50.,0.)],.5,.65,.05,geo,mat)
    assert r and r['As_required'] is not None
    cp=concrete_properties(mat);d=r['d_mm'];b=500.
    x=(d-sqrt(d*d-2*m*1e6/(cp['eta']*cp['fcd']*b)))/cp['lambda']
    expected=max(cp['eta']*cp['fcd']*b*cp['lambda']*x/cp['fyd'],max(.26*cp['fctm']/mat.fyk,.0013)*b*d)
    assert r['As_required']==pytest.approx(expected)


def test_rejected_case_invalidates_all_groups_even_when_values_match():
    a,b=state(),state(8);b['statuses']['ELU/101']='NÃO OK'
    assert not compare_pair(a,b)['stable']


def test_actual_mesh_fingerprint_is_numbering_independent():
    from footingsec7.network_opensees3d import _Node
    p=[NetworkPad('A',0,0,1,1,15000)]
    n=[_Node(i+1,x,y,.25,0) for i,(x,y) in enumerate(((0,0),(1,0),(1,1),(0,1)))];q=[(0,1,2,3,4)]
    a=mesh_fingerprint(p,n,q);b=mesh_fingerprint(p,n,[(0,2,3,4,1)])
    assert a==b and a['A']['area_m2']==1

@pytest.mark.parametrize('other',[['ASDimplex',10],['Contact3D',40],[None,None],None])
def test_contact_changes_or_missing_provenance_block_convergence(other):
    a,b=state(),state(8);a['contact_methods']['ELU/101']=['Contact3D',10]
    b['contact_methods']['ELU/101']=other
    r=compare_pair(a,b)
    assert not r['valid_refinement'] and not r['stable']
    assert any('contacto' in n for n in r['notes'])
