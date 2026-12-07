import copy
import numpy as np
import pytest
from footingsec7.continuous_physical_cuts import TriangleSectionField,PhysicalCutField,section_flux,_EXTRAP,_GAUSS
from footingsec7.foundation_network import NetworkError


def test_quadrature_order():
    assert _EXTRAP@_GAUSS==pytest.approx(np.eye(3))


def test_signed_flux():
    a=[10,20,3,4,5,6,7,8]
    assert section_flux(a,[1,0])==pytest.approx([10,3,7,-6,4,0]);assert section_flux(a,[0,1])==pytest.approx([3,20,8,-5,6,0])
    assert section_flux(a,[-1,0])==pytest.approx(-section_flux(a,[1,0]))


def test_affine_section_integral():
    xy=np.array([[0,0],[2,0],[0,2]],float);g=_GAUSS@xy;raw=np.zeros((3,8));raw[:,0]=2+3*g[:,1];raw[:,3]=4;raw[:,6]=5+g[:,1]
    t=TriangleSectionField(xy,raw,.5);p=t.integrate([.5,0],[.5,1.5],[1,0],[.5,0],effective=False)
    # integral N=2*1.5+3*1.5^2/2; Mz=-integral y N; Mx=integral y Q
    assert p==pytest.approx([6.375,0,8.625,6.75,6,-5.625])
    q=t.integrate([.5,1.5],[.5,0],[-1,0],[.5,0],effective=False);assert q==pytest.approx(-p)
    e=t.integrate([.5,0],[.5,1.5],[1,0],[.5,0]);assert e[[2,3]]==pytest.approx(p[[2,3]]*t.shear_factor)


def test_rotation_invariance():
    a=.63;R=np.array([[np.cos(a),-np.sin(a)],[np.sin(a),np.cos(a)]]);xy=np.array([[0,0],[2,0],[0,2.]]);raw=np.tile([10,20,3,4,5,6,7,8],(3,1));t=TriangleSectionField(xy,raw,.5);u=TriangleSectionField(xy@R.T+[3,4],raw,.5)
    x=np.array([.5,0]);y=np.array([.5,1.5]);n=np.array([1.,0.]);p=t.integrate(x,y,n,x);q=u.integrate(R@x+[3,4],R@y+[3,4],R@n,R@x+[3,4]);assert q==pytest.approx(np.r_[R@p[:2],p[2],R@p[3:5],p[5]])


def square():
    xy=[[0,0],[1,0],[1,1],[0,1]];es=[]
    for i,ns in enumerate([[1,2,3],[1,3,4]],1):es.append(dict(element=i,nodes=ns,raw_local_section_resultants=np.tile([10*i,10*i,0,0,0,0,0,0],(3,1)).tolist(),global_nodal_forces=np.zeros((3,6)).tolist()))
    return dict(raw_section_components=['p11','p22','p12','m11','m22','m12','q1','q2'],nodes=[dict(node=i+1,xy=p) for i,p in enumerate(xy)],elements=es)


def test_trace_shared_edge_sides():
    f=PhysicalCutField(square(),.5);n=np.array([-1,1])/np.sqrt(2);r=f.trace([0,0],[1,1],n,[0,0]);assert r['coincident_edge_segments']==1;assert r['inside_wrench'][:2]==pytest.approx([-10,10]);assert r['outside_wrench'][:2]==pytest.approx([-20,20]);assert r['jump'][:2]==pytest.approx([-10,10]);assert not r['design_eligible']


def test_trace_crosses_two_elements():
    r=PhysicalCutField(square(),.5).trace([.5,0],[.5,1],[1,0],[.5,.5]);assert len(r['segments'])==2;assert r['inside_wrench'][0]==pytest.approx(15);assert r['outside_wrench']==pytest.approx(r['inside_wrench'])


@pytest.mark.parametrize('bad',['missing','duplicate','clockwise','outside','invalid_normal','nan','gap','overlap'])
def test_reject_invalid_cut(bad):
    f=square();a=[.5,0];b=[.5,1];n=[1,0]
    if bad=='missing':del f['elements'][0]['raw_local_section_resultants']
    elif bad=='duplicate':f['elements'][1]['element']=1
    elif bad=='clockwise':f['elements'][0]['nodes'].reverse()
    elif bad=='outside':a=[.5,-.1]
    elif bad=='invalid_normal':n=[0,1]
    elif bad=='nan':f['elements'][0]['raw_local_section_resultants'][0][0]=float('nan')
    elif bad=='gap':f['elements'].pop()
    elif bad=='overlap':f['elements'][1]['nodes']=f['elements'][0]['nodes']
    with pytest.raises(NetworkError):PhysicalCutField(f,.5).trace(a,b,n,[.5,.5])


@pytest.mark.parametrize('angle',[0.,.71])
@pytest.mark.parametrize('mode',['memx','memy','shear','bendx','bendy','qx','qy'])
def test_real_opensees_patch(mode,angle):
    o=pytest.importorskip('openseespy.opensees');xy=np.array([[0.,0.],[2.,0.],[0.,1.]]);R=np.array([[np.cos(angle),-np.sin(angle)],[np.sin(angle),np.cos(angle)]]);xyg=xy@R.T;h=.5;E=30e6;nu=.2;eps=1e-4
    try:
        o.wipe();o.model('basic','-ndm',3,'-ndf',6)
        for i,(x,y) in enumerate(xyg,1):o.node(i,x,y,0.);o.fix(i,1,1,1,1,1,1)
        o.section('ElasticMembranePlateSection',1,E,nu,h,0.);o.element('ASDShellT3',1,1,2,3,1);o.timeSeries('Linear',1);o.pattern('Plain',1,1)
        for i,(x,y) in enumerate(xy,1):
            v=np.array({'memx':[x,0,0,0,0,0],'memy':[0,y,0,0,0,0],'shear':[y/2,x/2,0,0,0,0],'bendx':[0,0,-x*x/2,0,x,0],'bendy':[0,0,y*y/2,y,0,0],'qx':[0,0,x,0,0,0],'qy':[0,0,y,0,0,0]}[mode])*eps
            v[:2]=R@v[:2];v[3:5]=R@v[3:5]
            for j,w in enumerate(v,1):
                if abs(w)>1e-15:o.remove('sp',i,j);o.sp(i,j,w)
        o.node(4,0,0,0);o.fix(4,0,1,1,1,1,1);o.uniaxialMaterial('Elastic',1,100);o.element('zeroLength',2,1,4,'-mat',1,'-dir',1)
        o.constraints('Transformation');o.numberer('Plain');o.system('BandGeneral');o.test('NormUnbalance',1e-8,20);o.algorithm('Linear');o.integrator('LoadControl',1.);o.analysis('Static');assert o.analyze(1)==0
        raw=np.array(o.eleResponse(1,'stresses')).reshape(3,8);forces=np.array(o.eleForce(1)).reshape(3,6);f=TriangleSectionField(xyg,raw,h);D=E*h**3/(12*(1-nu**2));C=E*h/(1-nu**2);G=E/(2*(1+nu))*h
        expected=np.array({'memx':[C,nu*C,0,0,0,0,0,0],'memy':[nu*C,C,0,0,0,0,0,0],'shear':[0,0,G,0,0,0,0,0],'bendx':[0,0,0,D,nu*D,0,0,0],'bendy':[0,0,0,-nu*D,-D,0,0,0],'qx':[0,0,0,0,0,0,G*5/6*f.shear_factor,0],'qy':[0,0,0,0,0,0,0,G*5/6*f.shear_factor]}[mode])*eps
        assert raw==pytest.approx(np.tile(expected,(3,1)),abs=1e-7);assert f.translation_diagnostic(forces)==pytest.approx((0,0),abs=1e-7)
        if mode.startswith('bend'):
            # Exact nodal moment from constant flux and nodal shape gradients.
            gr=np.vstack([-f.inv.sum(axis=0),f.inv]);M=np.array([[f.raw[0,3],f.raw[0,5]],[f.raw[0,5],f.raw[0,4]]]);v=gr@M;assert forces[:,3:5]==pytest.approx(f.area*np.column_stack([-v[:,1],v[:,0]]),abs=1e-7)
    finally:o.wipe()


def test_cut_equilibrium_gate():
    from footingsec7.continuous_stabilization import cut_equilibrium
    r=dict(physical_external=[0,0,-100,0,20,0],trace_wrench=[0,0,100,0,-20,0]);a=cut_equilibrium(r);assert a['passed'] and not a['design_eligible'];r['trace_wrench'][2]=80;assert not cut_equilibrium(r)['passed']


def test_gate_complete_never_approved():
    from footingsec7.continuous_stabilization import experimental_gate
    a=experimental_gate([('1','ELU')],[('1','ELU')]);assert a['coverage']['complete'];assert a['status']=='BLOQUEADO';assert not a['design_eligible'];assert a['pending']


def test_gate_incomplete():
    from footingsec7.continuous_stabilization import experimental_gate
    a=experimental_gate([('1','ELU'),('2','ELU')],[('1','ELU')]);assert not a['coverage']['complete'];assert a['coverage']['missing']==[['2','ELU']]


def test_datum_transport():
    from footingsec7.continuous_stabilization import contact_datum_diagnostic
    from footingsec7.foundation_network import NetworkPad
    p=NetworkPad('A',0,0,1.2,1.2,15000,h=.5);r=contact_datum_diagnostic([dict(pad='A',soil_Rx_kN=10,soil_Ry_kN=-5,soil_R_kN=100)],[p]);assert r['global_delta_moment_kNm']==pytest.approx([-1.25,-2.5,0]);assert not r['design_eligible']


def test_datum_missing():
    from footingsec7.continuous_stabilization import contact_datum_diagnostic
    from footingsec7.foundation_network import NetworkPad
    with pytest.raises(NetworkError):contact_datum_diagnostic([], [NetworkPad('A',0,0,1.2,1.2,15000,h=.5)])


def test_penalty_comparison():
    from footingsec7.continuous_stabilization import compare_penalty
    from test_continuous_network_2347 import _series
    a=_series()[0];a['mesh'].update(nodes=10,contact_points=10);b=copy.deepcopy(a);b['penalty_factor']=2.;r=compare_penalty(a,b);assert r['passed_count']==14 and not r['design_eligible'];b['metrics']['A']['q_peak_kPa']=130;assert not compare_penalty(a,b)['sample_sensitivity_within_tolerance']


@pytest.mark.parametrize('bad',['mesh','actions','parameters','same_penalty','source'])
def test_penalty_incompatible(bad):
    from footingsec7.continuous_stabilization import compare_penalty
    from test_continuous_network_2347 import _series
    a=_series()[0];a['mesh'].update(nodes=10,contact_points=10);b=copy.deepcopy(a);b['penalty_factor']=2.
    if bad=='mesh':b['mesh']['mesh_sha256']='bad'
    elif bad=='actions':b['applied_wrench'][2]+=1
    elif bad=='parameters':b['properties']['A'][-1]+=1
    elif bad=='same_penalty':b['penalty_factor']=1.
    elif bad=='source':b['sources'][0]['wrench'][0]+=1
    with pytest.raises(NetworkError):compare_penalty(a,b)


def test_runtime_gate_and_timings():
    from test_continuous_network_2347 import P,B,F,L,S
    from footingsec7.network_continuous_solver import solve_network_continuous
    pytest.importorskip('openseespy.opensees');r=solve_network_continuous('test',P,B,L,sources=S,beam_dead_factors={('1','ELU'):1.},friction_contact=F,step=.4)
    assert r.cases[0].status=='VERIFICAR',r.cases[0].reason;assert r.status=='BLOQUEADO';assert r.mesh_audit['qualification_gate']['coverage']['complete'];assert not r.mesh_audit['qualification_gate']['design_eligible'];assert r.mesh_audit['mesh_build_s']>=0;assert len(r.cases[0].nodal_equilibrium['phase_timings_s'])==6;assert all(v>=0 for v in r.cases[0].nodal_equilibrium['phase_timings_s'].values())


def test_independent_solid_physical_cut():
    from footingsec7.continuous_cut_reference import reference_cut_patch
    pytest.importorskip('openseespy.opensees');r=reference_cut_patch(4,2,2);assert len(r['cases'])==6;assert max(x['solid_max_error'] for x in r['cases'])<1e-6;assert all(not x['design_eligible'] for x in r['cases'])
