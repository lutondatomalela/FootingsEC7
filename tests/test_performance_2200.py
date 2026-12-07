import json
from dataclasses import replace
import numpy as np
import pytest
from footingsec7.foundation_network import NetworkPad,NetworkBeam,NetworkLoad,NetworkError,NetworkCaseResult,NetworkResult
from footingsec7.network_opensees3d import NetworkSpatialAction,NetworkFriction3D
from footingsec7.network_continuous_solver import solve_continuous_case,physical_loads,solve_network_continuous
from footingsec7.network_continuous_mesh import continuous_mesh
from footingsec7.network_continuous_convergence import assess_series
from footingsec7.continuous_parallel import independent_cases
from footingsec7.network_export import export_xlsx
P=[NetworkPad('A',0,0,1.2,1.2,15000,h=.5),NetworkPad('B',2.4,.2,1.2,1.2,15000,h=.5)]
B=[NetworkBeam('A','B',.4,.5,name='AB')]
F=NetworkFriction3D(.5,10000,'synthetic')
@pytest.fixture(scope='module')
def mesh():return continuous_mesh(P,B,.3,embedded_contact=True)

def sources(case,kind,M,H):
 return [NetworkSpatialAction(p.name,case,kind,p.name,'point',100,M,0,Hx_kN=H,Hy_kN=H/2,x1=p.x,y1=p.y) for p in P]
def expected(s):return {v.pad:[v.N_kN,v.Mx_kNm,v.My_kNm,v.Hx_kN,v.Hy_kN,v.Mz_kNm] for v in s}
def strip_timings(r):
 r={k:v for k,v in r.items() if k not in ('contact_dofs','phase_timings_s')};return r

@pytest.mark.parametrize('M,H,accepted',[(0,0,True),(3,2,True),(45,0,True),(45,2,False),(25,-15,False),(25,40,False)])
def test_contact_dof_equivalence(mesh,M,H,accepted):
 pytest.importorskip('openseespy.opensees');s=sources('1','ELU',M,H);A,_=physical_loads(mesh,P,s,expected(s),1.)
 if not accepted:
  errors=[]
  for n in (6,3):
   with pytest.raises(NetworkError,match='lei de contacto violada') as e:solve_continuous_case(mesh,P,A,F,steps=10,contact_dofs=n)
   errors.append(str(e.value))
  assert errors[0]==errors[1]
  return
 a,b=(solve_continuous_case(mesh,P,A,F,steps=10,contact_dofs=n) for n in (6,3));assert strip_timings(a)==strip_timings(b);assert not b['design_eligible']
 if M==45:assert any(v['soil_R_kN']<1e-7 for v in b['rows'])

@pytest.mark.parametrize('bad',[True,0,2,4,7,'3'])
def test_contact_dof_invalid(mesh,bad):
 with pytest.raises(NetworkError):solve_continuous_case(mesh,P,np.zeros((len(mesh['xy']),6)),F,contact_dofs=bad)

@pytest.mark.parametrize('bad',[True,0,5,'2'])
def test_workers_invalid(bad):
 with pytest.raises(NetworkError):solve_network_continuous('test',P,B,[],sources=[],beam_dead_factors={},friction_contact=F,step=.3,workers=bad)

def test_process_pool_order_and_fields():
 pytest.importorskip('openseespy.opensees');s=sources('2','ELU',35,5)+sources('1','ELS_QP',0,0)+sources('3','ELU',0,-2);L=[NetworkLoad(v.pad,v.case,v.kind,v.N_kN,v.Mx_kNm,v.My_kNm,v.Hx_kN,v.Hy_kN,v.Mz_kNm) for v in s];fact={(v.case,v.kind):1. for v in s}
 def run(w):return solve_network_continuous('test',P,B,L,sources=s,beam_dead_factors=fact,friction_contact=F,step=.4,workers=w)
 a,b=run(1),run(2);assert a.status==b.status=='BLOQUEADO';assert [c.case for c in b.cases]==['1','2','3'];assert b.mesh_audit['performance']['workers']==2;assert a.mesh_audit['qualification_gate']==b.mesh_audit['qualification_gate']
 for x,y in zip(a.cases,b.cases):
  assert x.status==y.status
  if x.case=='2':
   assert x.status=='BLOQUEADO';assert 'lei de contacto violada' in x.reason
  else:
   assert x.status=='VERIFICAR'
   for v in (x,y):v.nodal_equilibrium.pop('phase_timings_s');v.nodal_equilibrium['load_audit'].pop('physical_loads_s')
  assert x==y

def test_case_error_preserved(mesh):
 r=list(independent_cases(mesh,P,F,1.,3,[(('1','ELU'),None,None,'failure')],1));assert r[0][-2:] == (None,'failure')

def test_streamed_styles_and_overflow(tmp_path):
 from openpyxl import load_workbook
 raw='áΩ'*16000;case=NetworkCaseResult('=1+1','ELU','VERIFICAR','diagnóstico',contact_points=[dict(pad='A',q_effective_kPa=1.25,area_m2=2.,label='=2+2')],nodal_equilibrium={'text':raw});r=NetworkResult('test',[case],status='BLOQUEADO',mesh_audit={'nodes':10});path=tmp_path/'audit.xlsx';export_xlsx(r,path);wb=load_workbook(path,read_only=True);assert 'Conteudo_longo' in wb.sheetnames;rows=list(wb['Contacto'].iter_rows());hdr=[v.value for v in rows[0]];assert rows[0][0].font.bold;assert rows[1][hdr.index('q_effective_kPa')].number_format=='0.000';assert rows[1][hdr.index('label')].data_type=='s';assert rows[1][hdr.index('label')].value=='=2+2';text=''.join(row[2] for row in list(wb['Conteudo_longo'].values)[1:]);assert json.loads(text)=={'text':raw};wb.close()

def test_cancelled_before_parallel_submission(mesh):
 from threading import Event
 from footingsec7.calculation_progress import calculation_progress,CalculationCancelled
 event=Event();event.set()
 with calculation_progress(cancel=event):
  with pytest.raises(CalculationCancelled):list(independent_cases(mesh,P,F,1.,3,[],2))

def test_convergence_native_json():
 from test_continuous_network_2347 import _series
 s=_series();s[-1]['metrics']['A']['q_peak_kPa']=np.float64(110.);out=assess_series(s);json.dumps(out,allow_nan=False);assert not out['two_stable_transitions']

@pytest.mark.parametrize('M,H',[(0,10),(50,0),(10,-10)])
def test_legacy_asd_mixed_dofs(M,H):
 from footingsec7.network_opensees3d import solve_network_opensees
 p=NetworkPad('A',0.,0.,2.,2.,15000.,h=.5);l=[NetworkLoad('A','302','ELS_QP',400.,Mx_kNm=M,Hx_kN=H)]
 kw=dict(friction_contact=F,allow_independent=True,self_weight_factor=0,nx=4,ny=4,contact_policy='ASDimplex',recover_plate_sections=True)
 a,b=(solve_network_opensees('test',[p],[],l,asd_ground_dofs=n,**kw) for n in (6,3));assert a.cases==b.cases;assert b.cases[0].status=='VERIFICAR';assert b.mesh_audit['asd_ground_dofs']==3

def test_continuous_raw_checkpoint(tmp_path):
 s=sources('1','ELU',3,2);l=[NetworkLoad(v.pad,v.case,v.kind,v.N_kN,v.Mx_kNm,v.My_kNm,v.Hx_kN,v.Hy_kN,v.Mz_kNm) for v in s];fact={('1','ELU'):1.}
 def run(loads=l,src=s,penalty=1.):return solve_network_continuous('test',P,B,loads,sources=src,beam_dead_factors=fact,friction_contact=F,step=.4,penalty_factor=penalty,response_checkpoint_dir=tmp_path)
 a=run();assert a.cases[0].status=='VERIFICAR';assert a.mesh_audit['response_checkpoint']['saved']==1,a.mesh_audit['response_checkpoint'];b=run();assert b.mesh_audit['response_checkpoint']['reused']==1;assert a.cases==b.cases;assert b.status=='BLOQUEADO';assert not b.mesh_audit['qualification_gate']['design_eligible']
 changed=run([replace(l[0],N_kN=110),l[1]],[replace(s[0],N_kN=110),s[1]]);assert changed.mesh_audit['response_checkpoint']['reused']==0;assert changed.mesh_audit['response_checkpoint']['saved']==1
 p=run(penalty=2.);assert p.mesh_audit['response_checkpoint']['reused']==0;assert p.mesh_audit['response_checkpoint']['saved']==1
 for f in tmp_path.glob('*.json.gz'):f.write_bytes(b'corrupt')
 q=run();assert q.mesh_audit['response_checkpoint']['invalid'];assert q.mesh_audit['response_checkpoint']['saved']==1
