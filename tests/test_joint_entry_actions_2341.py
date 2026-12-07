import numpy as np
import pytest
from shapely.geometry import box
from footingsec7.joint_entry_actions import exterior_station,recover_entry_action


def sample(angle=0.,w=10.):
    d=np.array([np.cos(angle),np.sin(angle)]); R=np.array([[d[0],-d[1],0],[d[1],d[0],0],[0,0,1]])
    L=4.; a=np.array([12.,-7.,30.,5.,8.,3.]); n,vy,vz,t,my,mz=a
    b=np.array([-n,-vy,-vz+w*L,-t,-my-vz*L+w*L**2/2,-mz+vy*L]);g=lambda x:np.r_[R@x[:3],R@x[3:]].tolist()
    return dict(name='beam',start='P',end='Q',internal_rib=False,global_A=[0.,0.],global_B=(L*d).tolist(),span_m=L,uniform_weight_kN_m=w,end_A=a.tolist(),end_B=b.tolist(),global_force_A=g(a),global_force_B=g(b))

@pytest.mark.parametrize('angle',[0.,0.2,0.8,-1.7])
@pytest.mark.parametrize('side',['A','B'])
@pytest.mark.parametrize('w',[0.,10.])
def test_balance(angle,side,w):
    r=sample(angle,w); p=r['global_'+side]; out=recover_entry_action(r,side,box(p[0]-.5,p[1]-.5,p[0]+.5,p[1]+.5),.3)
    assert max(map(abs,out['residual_6d']))<1e-10
    assert out['stub_weight_global_6d_at_node'][2]==pytest.approx(-w*out['station_from_node_m'])
    assert out['station_from_A_m']==pytest.approx(out['station_from_node_m'] if side=='A' else 4-out['station_from_node_m'])

def test_oblique_full_width():
    d=np.array([1.,1.])/np.sqrt(2); assert exterior_station(box(-1,-1,1,1),[0,0],d,.3,4.)==pytest.approx(np.sqrt(2))

def test_straight():assert exterior_station(box(-1,-1,1,1),[0,0],[1,0],.3,4.)==pytest.approx(1.)

@pytest.mark.parametrize('key,value',[('global_force_A',[0]*6),('end_B',[0]*6),('internal_rib',True),('uniform_weight_kN_m',-1),('span_m',3.)])
def test_reject(key,value):
    r=sample();r[key]=value
    with pytest.raises(ValueError):recover_entry_action(r,'A',box(-1,-1,1,1),.3)

def test_no_exterior_station():
    with pytest.raises(ValueError):exterior_station(box(-10,-10,10,10),[0,0],[1,0],.3,4.)
