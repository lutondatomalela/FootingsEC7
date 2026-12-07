import pytest
from footingsec7.network_opensees3d import _contact_attempts,solve_network_opensees,NetworkFriction3D
from footingsec7.foundation_network import NetworkPad,NetworkLoad,NetworkError
from footingsec7.partition_audit import select_cut_plans

@pytest.mark.parametrize('method',['Contact3D','ASDimplex'])
def test_fixed_contact_schedule(method):
    fc=NetworkFriction3D(.4,8000.,'synthetic')
    assert _contact_attempts(fc,[],method)==[(method,10),(method,40),(method,100)]

@pytest.mark.parametrize('fc,ties,policy',[(None,[],'Contact3D'),(NetworkFriction3D(.4,8000.,'synthetic'),[(1,2)],'Contact3D'),(NetworkFriction3D(.4,8000.,'synthetic'),[],'ENT'),(None,[],'typo')])
def test_incompatible_contact_rejected(fc,ties,policy):
    with pytest.raises(NetworkError):_contact_attempts(fc,ties,policy)

@pytest.mark.parametrize('method',['Contact3D','ASDimplex'])
def test_real_fixed_contact(method):
    pytest.importorskip('openseespy.opensees')
    p=NetworkPad('A',0.,0.,2.,2.,15000.,h=.5)
    r=solve_network_opensees('test',[p],[],[NetworkLoad('A','302','ELS_QP',400.,Hx_kN=10.)],friction_contact=NetworkFriction3D(.4,8000.,'synthetic'),allow_independent=True,self_weight_factor=0,nx=4,ny=4,contact_policy=method)
    c=r.cases[0];assert c.status=='VERIFICAR',c.reason
    assert c.horizontal_audit['contact_method']==method
    assert r.mesh_audit['contact_policy']==method
    assert abs(c.residual_N_kN)<.001

def test_cut_selection_is_explicit():
    a={'member':'A','id':'face'};b={'member':'B','id':'face'}
    assert select_cut_plans([a,b],[b])==[b]
    for selection in ([{'member':'C','id':'face'}],[a,a],[],[{}]):
        with pytest.raises(NetworkError):select_cut_plans([a,b],selection)
    with pytest.raises(NetworkError):select_cut_plans([a,a],[a])
