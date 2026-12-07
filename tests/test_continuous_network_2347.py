import numpy as np
import pytest
from footingsec7.foundation_network import NetworkPad,NetworkBeam,NetworkLoad,NetworkError
from footingsec7.network_opensees3d import NetworkSpatialAction,NetworkFriction3D,solve_network_opensees
from footingsec7.network_continuous_mesh import physical_domains,continuous_mesh
from footingsec7.network_continuous_solver import physical_loads,solve_continuous_case,wrench
from footingsec7.network_union_shell import union_mesh,solve_union
from footingsec7.network_solid_reference import solid_port_loads,solve_solid_union,compare_solid_shell
P=[NetworkPad('A',0,0,1.2,1.2,15000,h=.5),NetworkPad('B',2.4,.2,1.2,1.2,15000,h=.5)]
B=[NetworkBeam('A','B',.4,.5,name='AB')]
F=NetworkFriction3D(.5,10000,'synthetic')
L=[NetworkLoad('A','1','ELU',100,3,4,2,1,1),NetworkLoad('B','1','ELU',100)]
S=[NetworkSpatialAction('A','1','ELU','A','point',100,3,4,Hx_kN=2,Hy_kN=1,Mz_kNm=1),NetworkSpatialAction('B','1','ELU','B','point',100,x1=2.4,y1=.2)]
E={a.pad:[a.N_kN,a.Mx_kNm,a.My_kNm,a.Hx_kN,a.Hy_kN,a.Mz_kNm] for a in L}
@pytest.fixture(scope='module')
def mesh():return continuous_mesh(P,B,.3,embedded_contact=True)

def test_union_area(mesh):
 a=mesh['audit'];assert a['area_m2']>a['soil_area_m2'];assert a['soil_area_m2']==pytest.approx(2*1.2**2);assert a['coverage_error_m2']<1e-8;assert a['unsupported_area_m2']==pytest.approx(sum(mesh['free_weights']));assert not a['design_eligible']

def test_embedded_contact_exact(mesh):
 from shapely.geometry import Point
 for k,i,p,w,N in mesh['contact']:
  assert mesh['plates'][k].covers(Point(p));assert w>0;assert sum(N)==pytest.approx(1.);assert np.asarray(N)@mesh['xy'][list(mesh['faces'][i])]==pytest.approx(p)
 for k,p in enumerate(P):
  rr=[r for r in mesh['contact'] if r[0]==k];assert sum(r[3] for r in rr)==pytest.approx(p.B*p.L);assert sum((np.array(r[2])*r[3] for r in rr),np.zeros(2))==pytest.approx(np.array([p.x,p.y])*p.B*p.L)

def test_degree_two_quadrature(mesh):
 for k,p in enumerate(P):
  rr=[r for r in mesh['contact'] if r[0]==k];assert sum((r[2][0]-p.x)**2*r[3] for r in rr)==pytest.approx(p.L*p.B**3/12)
  assert sum((r[2][1]-p.y)**2*r[3] for r in rr)==pytest.approx(p.B*p.L**3/12)

@pytest.mark.parametrize('bad',[0,-1,float('nan'),1e-8])
def test_invalid_step(bad):
 with pytest.raises(NetworkError):continuous_mesh(P,B,bad,embedded_contact=True)

def test_unequal_height():
 from dataclasses import replace
 with pytest.raises(NetworkError):physical_domains(P,[replace(B[0],h=.6)])

def test_source_transfer(mesh):
 A,a=physical_loads(mesh,P,S,E,1.);assert a['verified_source_count']==2;assert -sum(A[:,2])==pytest.approx(200+a['beam_weight_kN']);assert a['wrench']==pytest.approx(wrench(mesh['xy'],A))

def test_line_and_area(mesh):
 S2=[NetworkSpatialAction('A','1','ELU','line','line',100,3,4,x1=-.5,x2=.5),NetworkSpatialAction('B','1','ELU','area','area',100)]
 E2={'A':[100,3,4,0,0,0],'B':[100,0,0,0,0,0]};A,a=physical_loads(mesh,P,S2,E2,1.);assert a['verified_source_count']==2

def test_missing_source(mesh):
 with pytest.raises(NetworkError):physical_loads(mesh,P,S[:1],E,1.)

def test_outside_source(mesh):
 from dataclasses import replace
 with pytest.raises(NetworkError):physical_loads(mesh,P,[replace(S[0],x1=2),S[1]],{'A':[100,3,204,2,1, -1+2*1+1], 'B':E['B']},1.)

def test_real_contact(mesh):
 pytest.importorskip('openseespy.opensees');A,_=physical_loads(mesh,P,S,E,1.);r=solve_continuous_case(mesh,P,A,F,steps=5);assert r['max_nodal_residual']<1e-4;assert max(abs(np.asarray(r['global_residual'])))<1e-4;assert r['max_embedding_gap_ratio']<.005;assert not r['design_eligible']

def test_legacy_guard():
 with pytest.raises(NetworkError):solve_network_opensees('test',P,B,L,experimental_continuous_shell_step=.3)

def test_integrated_engine():
 pytest.importorskip('openseespy.opensees');r=solve_network_opensees('test',P,B,L,self_weight_factor=0,beam_dead_factors={('1','ELU'):1.},spatial_actions=S,friction_contact=F,experimental_union_weight=True,experimental_continuous_shell_step=.4,experimental_continuous_shell_coplanar=True)
 assert r.status=='BLOQUEADO';assert r.cases[0].status=='VERIFICAR',r.cases[0].reason;assert r.cases[0].contact_points;assert not r.cases[0].beam_actions;assert not r.design_screen

@pytest.fixture(scope='module')
def local_mesh():
 return union_mesh([[-.5,-.5],[.5,-.5],[.5,.5],[-.5,.5]],[dict(name='L',start=[0,0],end=[-1.0,0],width=.4),dict(name='R',start=[0,0],end=[1.0,.2],width=.4)],.35)

@pytest.mark.parametrize('layers',[1,2,4])
def test_solid_port_virtual_work(local_mesh,layers):
 p=local_mesh['ports']['R'];L=solid_port_loads(local_mesh,'R',.5,layers);n=len(local_mesh['xy']);translation=np.array([.3,-.1,.2]);rot=np.array([.1,.2,-.3]);work=np.zeros(6)
 for i,v in L.items():
  k,j=divmod(i,n);r=np.r_[local_mesh['xy'][j]-p['center'],-.25+k*.5/layers];work+=v.T@(translation+np.cross(rot,r))
 R=np.column_stack([np.r_[p['u'],0.],np.r_[p['v'],0.],[0,0,1.]])
 assert work==pytest.approx(np.r_[R.T@translation,R.T@rot],abs=1e-10)

def test_solid_all_modes(local_mesh):
 pytest.importorskip('openseespy.opensees');a=solve_solid_union(local_mesh,fixed_port='L',height=.5,E_MPa=31000,layers=2);b=solve_union(local_mesh,fixed_port='L',height=.5,E_MPa=31000);assert len(a['cases'])==6;assert max(r['residual'] for r in a['cases'])<1e-6;assert a['min_normalized_eigenvalue']>0;assert not compare_solid_shell(b,a)['design_eligible']

@pytest.mark.parametrize('w,area,force,peak',[([1,1,1],.5,.5,1.),([-1,-1,-1],0.,0.,0.),([1,-1,-1],.125,1/24,1.),([0,1,0],.5,1/6,1.)])
def test_exact_pressure_integrals(w,area,force,peak):
 from footingsec7.network_continuous_convergence import pressure_triangle
 r=pressure_triangle(np.column_stack([[[0,0],[1,0],[0,1]],w]),1.);assert r[[0,1,4]]==pytest.approx([area,force,peak])

def test_exact_pressure_first_moments():
 from footingsec7.network_continuous_convergence import pressure_triangle
 r=pressure_triangle([[0,0,0],[1,0,1],[0,1,0]],1.);assert r==pytest.approx([.5,1/6,1/12,1/24,1.])

def test_triangular_patch(local_mesh):
 pytest.importorskip('openseespy.opensees');r=solve_union(local_mesh,fixed_port='L',height=.5,E_MPa=31000,formulation='ASDShellT3');assert r['formulation']=='ASDShellT3';assert len(r['cases'])==6;assert r['mesh']['elements']==2*len(local_mesh['faces']);assert r['reciprocity_error']<1e-7

def test_pressure_reconstruction(mesh):
 from footingsec7.network_continuous_convergence import reconstruct_pressure
 field=dict(nodes=[dict(node=i+1,xy=pt.tolist(),displacements=[0,0,-.01,0,0,0]) for i,pt in enumerate(mesh['xy'])],elements=[dict(nodes=[i+1 for i in q]) for q in mesh['faces']]);r=reconstruct_pressure(field,P)
 for p in P:assert r[p.name]['Rz_kN']==pytest.approx(p.ks_kN_m3*.01*p.B*p.L);assert r[p.name]['q_peak_kPa']==pytest.approx(p.ks_kN_m3*.01);assert r[p.name]['contact_fraction']==pytest.approx(1.)

def test_contact_uplift(mesh):
 pytest.importorskip('openseespy.opensees')
 SS=[NetworkSpatialAction('A','2','ELU','A','point',100,45),NetworkSpatialAction('B','2','ELU','B','point',100,45,x1=2.4,y1=.2)];EE={'A':[100,45,0,0,0,0],'B':[100,45,0,0,0,0]};A,_=physical_loads(mesh,P,SS,EE,1.);r=solve_continuous_case(mesh,P,A,F,steps=10);assert any(z['soil_R_kN']<1e-7 for z in r['rows']);assert all(z['soil_R_kN']>=-1e-7 for z in r['rows']);assert max(abs(np.asarray(r['global_residual'])))<1e-4

def test_bad_ks():
 from dataclasses import replace
 with pytest.raises(NetworkError):physical_domains([replace(P[0],ks_kN_m3=0),P[1]],B)

def test_bad_endpoint():
 from dataclasses import replace
 with pytest.raises(NetworkError):physical_domains(P,[replace(B[0],start_node='1',end_node='2',start_x=1.,start_y=0.,end_x=2.4,end_y=.2)])

def test_bad_step_type():
 with pytest.raises(NetworkError):continuous_mesh(P,B,'0.5',embedded_contact=True)

def test_invalid_case_loads(mesh):
 with pytest.raises(NetworkError):solve_continuous_case(mesh,P,np.zeros((2,6)),F)

def test_constant_pressure_and_penalty(mesh):
 pytest.importorskip('openseespy.opensees')
 SS=[NetworkSpatialAction(p.name,'3','ELS_QP',p.name,'area',100) for p in P];EE={p.name:[100,0,0,0,0,0] for p in P};A,_=physical_loads(mesh,P,SS,EE,0.);rr=[solve_continuous_case(mesh,P,A,F,steps=3,penalty_factor=k) for k in (.5,2.)]
 for r in rr:
  assert all(z['q_effective_kPa']==pytest.approx(100/(1.2**2),rel=.002) for z in r['rows']);assert max(abs(np.asarray(r['global_residual'])))<1e-4
 assert rr[1]['max_embedding_gap_m']<rr[0]['max_embedding_gap_m']

def _series():
 import copy
 base=dict(case='1',kind='ELS_QP',steps=10,penalty_factor=1.,properties={'A':[.5,31000,.2,25,15000,.5,10000]},applied_wrench=[0,0,-100,0,0,0],beam_weight_kN=10,sources=[dict(key=['A',0,'src','point'],wrench=[0,0,-90,0,0,0])],mesh=dict(geometry_sha256='g',mesh_sha256='a',max_edge_m=1.,elements=10),metrics={'A':dict(q_peak_kPa=100,sample_q_max_kPa=98,sample_settlement_max_mm=7,contact_fraction=1.,sample_contact_fraction=1.,Rz_kN=100,Mx_kNm=2.,My_kNm=3.,ground_wrench=[0,0,100,2,3,0],mesh_max_edge_m=1.,contact_triangles=10)})
 result=[copy.deepcopy(base) for _ in range(3)]
 for i,r in enumerate(result):r['mesh'].update(mesh_sha256=str(i),max_edge_m=1/(i+1),elements=10*(i+1));r['metrics']['A'].update(mesh_max_edge_m=1/(i+1),contact_triangles=10*(i+1))
 return result

def test_convergence_gate():
 from footingsec7.network_continuous_convergence import assess_series
 a=_series();r=assess_series(a);assert r['two_stable_transitions'];assert not r['mesh_recommended'];a[-1]['metrics']['A']['q_peak_kPa']=120;assert not assess_series(a)['two_stable_transitions']

def test_convergence_local_refinement():
 from footingsec7.network_continuous_convergence import assess_series
 a=_series();a[-1]['metrics']['A']['mesh_max_edge_m']=1.;r=assess_series(a);assert r['transitions'][-1]['not_refined_pads']==['A'];assert not r['two_stable_transitions']

@pytest.mark.parametrize('bad',['properties','sources','geometry','duplicate','coarsen'])
def test_convergence_provenance(bad):
 from footingsec7.network_continuous_convergence import assess_series
 a=_series()
 if bad=='properties':a[-1]['properties']['A'][-1]=20000
 elif bad=='sources':a[-1]['sources'][0]['wrench'][0]=1.
 elif bad=='geometry':a[-1]['mesh']['geometry_sha256']='bad'
 elif bad=='duplicate':a[-1]['mesh']['mesh_sha256']='0'
 elif bad=='coarsen':a[-1]['mesh']['max_edge_m']=1.
 with pytest.raises(NetworkError):assess_series(a)

def test_coplanar_confirmation():
 with pytest.raises(NetworkError):solve_network_opensees('test',P,B,L,self_weight_factor=0,beam_dead_factors={('1','ELU'):1.},spatial_actions=S,friction_contact=F,experimental_union_weight=True,experimental_continuous_shell_step=.4)
