import numpy as np
import pytest
from footingsec7.foundation_network import NetworkError
from footingsec7.network_interface_patch import rectangle_torsion, six_mode_patch, MODES


def test_torsion_square_and_symmetry():
    assert rectangle_torsion(1.,1.)==pytest.approx(.140577,rel=1e-5)
    assert rectangle_torsion(.4,.1)==pytest.approx(rectangle_torsion(.1,.4))
    assert rectangle_torsion(.8,.2)==pytest.approx(16*rectangle_torsion(.4,.1))

@pytest.mark.parametrize('bad',[dict(nx=3),dict(ny=1),dict(height=0),dict(nu=.5),dict(angle=float('nan')),dict(pad_ratio=.5),dict(beam_type='invalid')])
def test_invalid(bad):
    with pytest.raises(NetworkError):six_mode_patch(**bad)

@pytest.fixture(scope='module')
def patches():
    pytest.importorskip('openseespy.opensees')
    return {name:six_mode_patch(nx=8,ny=4,**params) for name,params in [('uniform',{}),('step',dict(pad_ratio=3.,height=.5)),('rotated',dict(pad_ratio=3.,height=.5,angle=37.)),('euler',dict(pad_ratio=3.,height=.5,beam_type='euler'))]}

@pytest.mark.parametrize('mode',MODES)
def test_six_modes_equilibrium(mode,patches):
    i=MODES.index(mode);f=np.eye(6)[i];r=f.copy();r[3:]+=np.cross([4.,0,0],f[:3]);c=f.copy();c[3:]+=np.cross([2.,0,0],f[:3])
    for p in patches.values():
        assert not p['design_eligible']
        for model in p['models'].values():
            v=model['cases'][mode]
            assert np.asarray(v['root'])==pytest.approx(-r,abs=1e-7)
            assert np.asarray(v['cut'])==pytest.approx(c,abs=1e-7)
            assert v['energy_kNm']==pytest.approx(v['q'][i]/2)
            assert v['energy_kNm']>0
            assert model['reciprocity_error']<1e-7
            assert model['min_normalized_eigenvalue']>0

@pytest.mark.parametrize('model',['shell_free','shell_rigid','hybrid'])
def test_global_rotation_objectivity(model,patches):
    a=np.asarray(patches['step']['models'][model]['compliance']);b=np.asarray(patches['rotated']['models'][model]['compliance'])
    scale=np.sqrt(np.outer(np.diag(a),np.diag(a)))
    assert np.max(abs(a-b)/scale)<1e-7


def test_rigid_constraints_cannot_increase_compliance(patches):
    for p in patches.values():
        a=np.asarray(p['models']['shell_free']['compliance']);b=np.asarray(p['models']['shell_rigid']['compliance'])
        scale=np.sqrt(np.outer(np.diag(a),np.diag(a)))
        assert min(np.linalg.eigvalsh((a-b)/scale))>=-1e-8


def test_timoshenko_transverse_shear_increment(patches):
    # Same shell and tip unit load. Only the free beam half changes.
    a=np.asarray(patches['step']['models']['hybrid']['compliance']);b=np.asarray(patches['euler']['models']['hybrid']['compliance'])
    G=32000e3/(2*1.2);As=5/6*.4*.5
    expected=np.zeros((6,6));expected[1,1]=expected[2,2]=2/(G*As)
    assert a-b==pytest.approx(expected,abs=1e-12)


def test_convergence_gate_and_identity(patches):
    from copy import deepcopy
    from footingsec7.network_interface_patch import assess_patch_series
    r=patches['uniform'];series=[deepcopy(r) for _ in range(3)]
    for i,x in enumerate(series):x['parameters']['nx']*=2**i;x['parameters']['ny']*=2**i
    # Artificial identical full-shell matrices isolate the gate logic.
    for x in series:
        for name in ('shell_rigid','hybrid'):x['models'][name]['compliance']=deepcopy(x['models']['shell_free']['compliance'])
    a=assess_patch_series(series);assert a['patch_agreement'];assert not a['mesh_recommended'];assert not a['design_eligible']
    series[-1]['models']['hybrid']['compliance'][0][1]+=np.sqrt(series[-1]['models']['hybrid']['compliance'][0][0]*series[-1]['models']['hybrid']['compliance'][1][1])*.1
    assert not assess_patch_series(series)['patch_agreement']


def test_convergence_invalid_provenance(patches):
    from copy import deepcopy
    from footingsec7.network_interface_patch import assess_patch_series
    a=deepcopy(patches['uniform']);b=deepcopy(a);c=deepcopy(a)
    with pytest.raises(NetworkError):assess_patch_series([a,b,c])
    b['parameters']['nx']*=2;b['parameters']['ny']*=2
    c['parameters']['nx']*=4;c['parameters']['ny']*=4;c['parameters']['height']*=2
    with pytest.raises(NetworkError):assess_patch_series([a,b,c])

@pytest.mark.parametrize('angle',[0.,37.,-62.])
def test_perpendicular_cut_objectivity(angle):
    from footingsec7.network_interface_patch import audit_center_cut
    from math import radians,cos,sin
    a=radians(angle);R=np.array([[cos(a),-sin(a)],[sin(a),cos(a)]])
    p=np.array([[-1,-1],[1,-1],[1,1],[-1,1]])@R.T+np.array([8.,-3.])
    r=audit_center_cut(p,origin=(8.,-3.),direction=R[:,0],width=.4,length=2.)
    assert r['center_exit_m']==pytest.approx(1.);assert r['partition_possible'];assert not r['design_eligible']

@pytest.mark.parametrize('slope',[-.7,.3,1.])
def test_skew_cut_wedges(slope):
    from footingsec7.network_interface_patch import audit_center_cut
    p=[(-1,-1),(1-slope,-1),(1+slope,1),(-1,1)]
    r=audit_center_cut(p,origin=(0,0),direction=(1,0),width=.4,length=3.)
    assert r['center_exit_m']==pytest.approx(1.)
    assert r['overlap_after_m2']==pytest.approx(abs(slope)*.4**2/8)
    assert r['gap_before_m2']==pytest.approx(abs(slope)*.4**2/8)
    assert not r['partition_possible']


def test_incomplete_cut_rejected():
    from footingsec7.network_interface_patch import audit_center_cut
    with pytest.raises(NetworkError):audit_center_cut([(-1,-1),(1,-1),(1,1),(-1,1)],origin=(0,0),direction=(1,0),width=.4,length=.8)
