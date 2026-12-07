import numpy as np
import pytest
from copy import deepcopy
from footingsec7.section_trace import recover_local_trace,OK


def example(known=True):
    # Affine global tractions along a straight interface, independent exact integrals.
    s=np.array([-1.,-.3,.2,1.]);q=np.array([[-10+3*y,2+y,4+2*y,3-2*y,6+y,1-y] for y in s]);m=np.zeros((4,4))
    for i,L in enumerate(np.diff(s)):m[i:i+2,i:i+2]+=L/6*np.array([[2,1],[1,2]])
    v=m@q; xy=np.c_[np.zeros(4),s]
    total=np.r_[v[:,:3].sum(0),(v[:,3:]+np.cross(np.c_[xy,np.zeros(4)],v[:,:3])).sum(0)]
    def make(sign):
        data=dict(nodes=[dict(node=i,xy_m=xy[i].tolist(),force_couple_global=[float(x*sign) if known or j in (2,3,4) else None for j,x in enumerate(v[i])]) for i in range(4)],edges=[[0,1],[1,2],[2,3]])
        f=total*sign*np.array([sign,sign,1,sign,sign,1]);return dict(head_nodal_trace=data,head_fixed_6d=[float(x) if known or j in (2,3,4) else None for j,x in enumerate(f)])
    return make(-1),make(1)


def test_affine_trace_exact_force_and_moment():
    a,b=example();r=recover_local_trace(a,b,[0,0],[1,0],.8,1)
    assert r['status']==OK,r
    # Integral of y^2 from -0.4 to 0.4 = 2*0.4^3/3.
    y2=2*.4**3/3
    assert r['local_6d']==pytest.approx([-8,1.6,3.2,2.4+2*y2,4.8,.8-3*y2])
    assert r['width_complete'] and r['N_tension_kN']==pytest.approx(8)
    assert r['nodal_action_reaction_residual']<1e-12


def test_reversal_and_unknown_horizontal():
    a,b=example(False);r=recover_local_trace(a,b,[0,0],[1,0],.8,-1)
    assert r['status']==OK,r
    assert r['local_6d'][0] is None and r['local_6d'][5] is None
    assert r['local_6d'][2]==pytest.approx(-3.2) and r['local_6d'][4]==pytest.approx(4.8)


def test_cancelled_nodal_error_not_hidden_by_full_wrench():
    a,b=example();b['head_nodal_trace']['nodes'][0]['force_couple_global'][4]+=1;b['head_nodal_trace']['nodes'][1]['force_couple_global'][4]-=1
    r=recover_local_trace(a,b,[0,0],[1,0],.8,1);assert r['status']!=OK and 'nodal' in r['reason']


def test_incomplete_width_not_a_full_strip():
    a,b=example();r=recover_local_trace(a,b,[0,0],[1,0],3.,1)
    assert r['status']==OK and not r['width_complete'] and r['width_intersected_m']==pytest.approx(2)


def test_duplicate_edges_rejected():
    a,b=example();b['head_nodal_trace']['edges'].append([1,0]);assert recover_local_trace(a,b,[0,0],[1,0],.8,1)['status']!=OK


def test_real_solver_local_trace():
    pytest.importorskip('openseespy.opensees')
    from test_physical_plate_cuts_2214 import example as pad_example
    from footingsec7.network_opensees3d import solve_network_opensees
    from footingsec7.foundation_network import NetworkLoad
    from footingsec7.partition_audit import complementary_plans,review_partitions
    p,_,src=pad_example(); plan=dict(member='A',id='section',origin_global=[-.8,0.],normal_global=[1.,0.],side=-1,strip_width_m=.4,strip_length_m=.4,location='face')
    r=solve_network_opensees('A',[p],[],[NetworkLoad('A','101','ELU',800.)],spatial_actions=src,self_weight_factor=0,nx=8,ny=8,recover_plate_sections=True,allow_independent=True,discrete_strip_plans=complementary_plans([plan],[p]),conform_local_strips=True)
    rows=review_partitions(r.cases[0].horizontal_audit['discrete_strip_patches']);trace=rows[0]['local_trace'];assert trace['status']==OK,trace
    assert trace['width_complete'] and trace['nodal_action_reaction_residual']<1e-6
    import json; json.dumps(trace,allow_nan=False)
