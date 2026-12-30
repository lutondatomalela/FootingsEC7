import numpy as np
import pytest
import shapely
from types import SimpleNamespace
from footingsec7.r03c_contact import ContactSystem
from footingsec7.r03c_contact_retry import solve_level
from footingsec7.r03c_project import MeshOptions
from footingsec7.r03c_mesh_peaks import mesh_peaks
from footingsec7.r03c_sections import SectionField


def system():
    return ContactSystem(np.zeros((3,3)),[1.],np.eye(3)[:,None,:],[[0.,0.,0.]],
                         kz=16000,kt=10000,mu=.5)


def test_contact_reference():
    s=system()
    result=s.solve([30.,40.,-160.],[30,40,-160,0,0,0])
    assert result['u']==pytest.approx([.003,.004,-.01])
    assert result['pressure'][0]==pytest.approx(160)
    assert not result['relaxed'] and result['equilibrium_error']<1e-8
    for v,z,q in [(.2,-.01,80.),(.1,.01,0.)]:
        *_,normal,ratio,r=s.contact(np.array([v,0,z]))
        assert (10000*r*ratio)[0]==pytest.approx(q)
        assert normal[0]<=0


@pytest.mark.parametrize('horizontal,vertical',[(0,1),(81,-160)])
def test_impossible_contact(horizontal,vertical):
    with pytest.raises(ValueError,match='impossible'):
        system().solve([horizontal,0,vertical],[horizontal,0,vertical,0,0,0])


def test_nonconvergence_exhausted():
    visited=[]
    def solve(opts):
        visited.append(opts[0].grid_shift)
        raise RuntimeError('Component analysis failed at a: Contact did not converge. Grupo P. QP')
    history=[]
    with pytest.raises(RuntimeError,match='esgotadas'):
        solve_level(solve,[MeshOptions(('P',),.4)],[dict(contact_retry_shifts=[[.1,0]])],'A',history)
    assert len(history)==1 and visited==[(0.,0.),(.1,0)]


def cut(intervals):
    # Vertical cut at x=0. Each crossing length is fixed by the two end ordinates.
    xy=np.array([p for a,b in intervals for p in [(-1,a),(1,a),(0,b)]])
    faces=np.arange(len(xy)).reshape(-1,3)
    stress=np.zeros((1,len(faces),3,8))
    stress[:,:,:,3]=12
    field=SectionField(xy,faces,[.5]*len(faces),stress,origin=[0.,0.],angle_deg=0,nominal_h=.5)
    return field.cut_traces('X',0.,0.,1.,d_region=shapely.Polygon(),elu=[True],outer_depths_mm=[50,50])


def test_gap_and_overlap_cannot_cancel():
    with pytest.raises(ValueError,match='incomplete'):
        cut([(0,.5),(.25,.75)])
    with pytest.raises(ValueError,match='Degenerate'):
        cut([(0,0)])
    assert cut([(0,.5),(.5,1)])[0][1]['moment'][0,1]==pytest.approx(12)


def test_edge_traces_kept_separate():
    xy=np.array([[-1,0],[0,0],[0,1],[1,0]])
    st=np.zeros((1,2,3,8))
    st[0,0,:,3]=7
    st[0,1,:,3]=19
    field=SectionField(xy,[[0,1,2],[1,3,2]],[.5,.5],st,origin=[0.,0.],angle_deg=0,nominal_h=.5)
    pairs=field.cut_traces('X',0.,0.,1.,d_region=shapely.Polygon(),elu=[True],outer_depths_mm=[50,50])
    assert [a for a,b in pairs]==[-1e-6,1e-6]
    assert [b['moment'][0,1] for a,b in pairs]==pytest.approx([7,19])


def test_peak_is_unfiltered_with_sign():
    m=SimpleNamespace(xy=np.array([[0,0],[1,0],[0,1]]),faces=np.array([[0,1,2]]),origin=np.array([1.,2.]))
    st=np.zeros((1,1,3,8))
    st[0,0,:,3]=[1,-100,2]
    data={'m':dict(components=[dict(names=['P'],analysis=dict(mesh=m,stress=st,
        variants=[dict(case='q',kind='ELS_QP',tag='G',relaxed=False)]))])}
    peak=mesh_peaks(data)[0]
    assert peak['signed']==-100 and peak['point']==2 and peak['unit']=='kN·m/m'
    assert peak['center_x_m']==pytest.approx(4/3) and not peak['design_eligible']
    st[0,0,1,3]=np.nan
    with pytest.raises(ValueError):
        mesh_peaks(data)
