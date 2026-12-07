import copy
import numpy as np
import pytest
from footingsec7.foundation_network import NetworkError
from footingsec7.network_union_shell import union_mesh, port_loads, solve_union, assess_union_series

PAD=[[-.65,-.65],[.65,-.65],[.65,.65],[-.65,.65]]
BRANCHES=[dict(name='L',start=[0,-.3],end=[-1.3,-.4],width=.4),dict(name='R',start=[0,-.3],end=[1.3,-.15],width=.4),dict(name='T',start=[0,-.3],end=[.3,1.3],width=.4)]

@pytest.fixture(scope='module')
def mesh():return union_mesh(PAD,BRANCHES,.23)

def test_union_exact(mesh):
    a=mesh['audit'];assert a['overlap_removed_m2']>0;assert a['coverage_error_m2']<1e-8;assert abs(a['mesh_overlap_m2'])<1e-8;assert a['min_scaled_jacobian']>=.12;assert not a['design_eligible']
    assert sum(mesh['weights'].values())==pytest.approx(a['area_m2'],abs=1e-8)
    assert all(len(p['nodes'])>=3 for p in mesh['ports'].values())

def test_union_two_overlapping_beams():
    # Identical starts and partly overlapping branches with distinct ends.
    a=union_mesh(PAD,[dict(name='a',start=[0,0],end=[1.4,.4],width=.4),dict(name='b',start=[0,0],end=[.4,1.4],width=.4)],.25)
    assert a['audit']['overlap_removed_m2']>0
    assert a['audit']['coverage_error_m2']<1e-8

@pytest.mark.parametrize('bad',[dict(name='a',start=[2,2],end=[3,3],width=.4),dict(name='a',start=[0,0],end=[.3,0],width=.4),dict(name='a',start=[0,0],end=[1,0],width=0),dict(name='L',start=[0,0],end=[0,2],width=.4),dict(name='a',start=[0,0],end=[0,0],width=.4),dict(name='a',start=[0,0],end=[1,0],width=float('nan'))])
def test_invalid_branches(bad):
    with pytest.raises(NetworkError):union_mesh(PAD,[BRANCHES[0],bad],.2)

@pytest.mark.parametrize('step',[0,-1,1e-8,float('inf'),float('nan')])
def test_invalid_step(step):
    with pytest.raises(NetworkError):union_mesh(PAD,BRANCHES,step)

@pytest.mark.parametrize('name',['L','R','T'])
def test_load_torsors_and_linear_work(mesh,name):
    p=mesh['ports'][name];out=port_loads(mesh,name);R=np.column_stack([np.r_[p['u'],0.],np.r_[p['v'],0.],[0,0,1.]])
    delta=np.array([.3,-.1,.2]);rot=np.array([.2,.1,-.15]);work=np.zeros(6)
    for k,L in out.items():
        r=np.r_[mesh['xy'][k]-p['center'],0.];q=np.r_[delta+np.cross(rot,r),rot];work+=L.T@q
    assert work==pytest.approx(np.r_[R.T@delta,R.T@rot],abs=1e-10)

@pytest.fixture(scope='module')
def result(mesh):
    pytest.importorskip('openseespy.opensees');return solve_union(mesh,fixed_port='L',height=.5,E_MPa=32000)

def test_real_opensees_all_modes(result):
    assert len(result['cases'])==12
    assert max(r['residual'] for r in result['cases'])<1e-7
    assert max(r['nodal_residual'] for r in result['cases'])<1e-7
    assert max(r['work_error'] for r in result['cases'])<1e-7
    C=np.asarray(result['compliance']);assert C.shape==(12,12);assert result['reciprocity_error']<1e-7;assert result['min_normalized_eigenvalue']>0
    assert not result['design_eligible']

@pytest.mark.parametrize('kw',[dict(fixed_port='wrong'),dict(height=-.5),dict(nu=.5),dict(E_MPa=0)])
def test_invalid_solver(mesh,kw):
    args=dict(fixed_port='L',height=.5,E_MPa=32000);args.update(kw)
    with pytest.raises(NetworkError):solve_union(mesh,**args)

@pytest.fixture
def series(result):
    rows=[copy.deepcopy(result) for _ in range(3)]
    for i,r in enumerate(rows):
        r['mesh']['mesh_sha256']=str(i);r['mesh']['max_edge_m']/=2**i;r['mesh']['elements']*=4**i
    return rows

def test_gate(series):
    r=assess_union_series(series);assert r['two_stable_transitions'];assert not r['mesh_recommended'];assert not r['design_eligible']
    series[-1]['compliance']=(np.asarray(series[-1]['compliance'])*1.06).tolist();assert not assess_union_series(series)['two_stable_transitions']

@pytest.mark.parametrize('change',['geometry','duplicate','coarsen','parameters','invalid_matrix'])
def test_gate_rejects_bad_provenance(series,change):
    r=series[-1]
    if change=='geometry':r['mesh']['geometry_sha256']='other'
    elif change=='duplicate':r['mesh']['mesh_sha256']=series[0]['mesh']['mesh_sha256']
    elif change=='coarsen':r['mesh']['max_edge_m']=10
    elif change=='parameters':r['parameters']['height']=.6
    else:r['compliance'][0][0]=float('nan')
    with pytest.raises(NetworkError):assess_union_series(series)
