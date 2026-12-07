"""OpenSeesPy REAL, never mocks; no EC2/GEO qualification."""
import csv
import pytest
from footingsec7.foundation_network import NetworkPad, NetworkBeam, NetworkLoad, NetworkError
from footingsec7.network_opensees3d import solve_network_opensees, export_contact_csv

pytest.importorskip('openseespy.opensees')


def model(positions=((0,0),(6,0)), forces=(200.,300.), **opts):
    pads=[NetworkPad(chr(65+i),x,y,2,2,18000.,h=.65) for i,(x,y) in enumerate(positions)]
    beams=[NetworkBeam(pads[i].name,pads[i+1].name,.40,.75) for i in range(len(pads)-1)]
    loads=[NetworkLoad(p.name,'201','ELS_QP',forces[i]) for i,p in enumerate(pads)]
    res=solve_network_opensees('real',pads,beams,loads,nx=opts.pop('nx',4),ny=opts.pop('ny',4),
                                self_weight_factor=0.,**opts)
    return res.cases[0]


def check_balance(r):
    assert r.status=='VERIFICAR',r.reason
    assert abs(r.residual_N_kN)<.01
    assert abs(r.residual_Mx_kNm)<.01
    assert abs(r.residual_My_kNm)<.01
    assert all(p.R_soil_kN>=0 and p.q_max_kPa>=0 for p in r.pads)
    assert len(r.contact_points)>0
    assert sum(pt['soil_R_kN'] for pt in r.contact_points)==pytest.approx(r.total_up_kN,abs=.0001)
    assert all(pt['q_effective_kPa']>=0 for pt in r.contact_points)


def test_symmetric_full_contact_and_real_beam_forces():
    r=model(forces=(200.,200.))
    check_balance(r)
    assert len(r.beam_actions)==1
    assert len(r.beam_actions[0]['end_A'])==6
    assert all(p.contact_fraction==pytest.approx(1.) for p in r.pads)
    assert r.pads[0].R_soil_kN==pytest.approx(200.,rel=.01)


def test_local_uplift_redistributed_over_two_beams():
    r=model(positions=((0,0),(6,0),(12,0)),forces=(-100.,300.,500.),nx=6)
    check_balance(r)
    assert r.pads[0].N_applied_kN == -100
    assert r.pads[0].contact_fraction==0
    assert r.pads[0].R_soil_kN==pytest.approx(0,abs=.0001)
    assert r.pads[0].R_transfer_kN==pytest.approx(100.,abs=.0001)
    assert len(r.beam_actions)==2


def test_biaxial_network_in_plan_and_reaction_moments():
    r=model(positions=((0,0),(5,0),(5,5)),forces=(200.,250.,150.))
    check_balance(r)


def test_rotated_pads_and_applied_moments():
    pads=[NetworkPad('A',0,0,2,2,18000,h=.65,angle_deg=25),
          NetworkPad('B',6,2,2,2,18000,h=.65,angle_deg=-17)]
    beam=[NetworkBeam('A','B',.4,.75)]
    loads=[NetworkLoad('A','201','ELS_QP',260,Mx_kNm=30.,My_kNm=20.),
           NetworkLoad('B','201','ELS_QP',330,Mx_kNm=-20.,My_kNm=-10.)]
    r=solve_network_opensees('R',pads,beam,loads,self_weight_factor=0.,nx=6,ny=4).cases[0]
    check_balance(r)


def test_all_uplift_has_no_fictitious_tension():
    r=model(forces=(-100.,-200.))
    assert r.status=='NÃO OK'
    assert 'SEM COMPRESSÃO GLOBAL' in r.reason
    assert not r.contact_points


def test_horizontal_load_and_mz_are_blocked():
    pads=[NetworkPad('A',0,0,2,2,10000), NetworkPad('B',5,0,2,2,10000)]
    b=[NetworkBeam('A','B',.4,.7)]
    for kw in ({'Hx_kN':2.},{'Hy_kN':2825.99},{'Mz_kNm':1.5}):
        result=solve_network_opensees('H',pads,b,[NetworkLoad('A','101','ELU',300,**kw),
                                                 NetworkLoad('B','101','ELU',200)],self_weight_factor=0)
        assert result.status=='BLOQUEADO'
        assert result.cases[0].status=='BLOQUEADO'
        assert not result.cases[0].contact_points


def test_missing_load_case_blocked():
    pads=[NetworkPad('A',0,0,2,2,10000), NetworkPad('B',5,0,2,2,10000)]
    b=[NetworkBeam('A','B',.4,.7)]
    r=solve_network_opensees('H',pads,b,[NetworkLoad('A','101','ELU',300)],self_weight_factor=0)
    assert r.cases[0].status=='BLOQUEADO'


def test_mesh_sensitivity_preserves_global_balance():
    coarse=model(positions=((0,0),(6,0),(12,0)),forces=(-100,300,500),nx=4)
    fine=model(positions=((0,0),(6,0),(12,0)),forces=(-100,300,500),nx=8)
    check_balance(coarse);check_balance(fine)
    assert sum(p.R_soil_kN for p in coarse.pads)==pytest.approx(700,abs=.01)
    assert sum(p.R_soil_kN for p in fine.pads)==pytest.approx(700,abs=.01)
    # Compare, do not require identical distribution; elastic shell local pressures depend on mesh.
    assert all(p.contact_fraction==0 for p in (coarse.pads[0],fine.pads[0]))


def test_csv_contact_export(tmp_path):
    r=model(forces=(200.,200.))
    from footingsec7.foundation_network import NetworkResult
    path=tmp_path/'nodal.csv'
    n=export_contact_csv(NetworkResult('R',[r]),str(path))
    with path.open(encoding='utf-8-sig',newline='') as f:
        rows=list(csv.DictReader(f,delimiter=';'))
    assert n==len(rows)==len(r.contact_points)
    assert all(float(x['q_effective_kPa'])>=0 for x in rows)


def test_invalid_mesh_is_rejected():
    pads=[NetworkPad('A',0,0,2,2,10000), NetworkPad('B',5,0,2,2,10000)]
    b=[NetworkBeam('A','B',.4,.7)]
    with pytest.raises(NetworkError,match='pares'):
        solve_network_opensees('R',pads,b,[NetworkLoad('A','101','ELU',100),NetworkLoad('B','101','ELU',100)],nx=5)


def test_registry_import_selects_real_solver_without_mixing_cases():
    from footingsec7.network_catalog import solve_registered_network
    from footingsec7.extended import ExtendedProject,LineCase
    from footingsec7.data import ProjectData,validate_foundation_registry
    project=ProjectData()
    specs=(('A','1','2',100.,0.),('B','3','4',250.,5.))
    entries=[]
    members=[]
    for name,n1,n2,axial,x in specs:
        ext=ExtendedProject(kind='strip',name=name,B=2,L=2,h=.5,D=1,
                            line_cases=[LineCase('101','ELU',axial)])
        entries.append({'name':name,'kind':'strip','nodes':[n1,n2],
                        'extended':ext.to_dict()})
        members.append(dict(name=name,x=x,y=0.,B=2.,L=2.,h=.5,ks_kN_m3=15000.,
                            angle_deg=0.,Ecm_MPa=31000.,nu=.2))
    config=dict(name='REDE',members=members,
                beams=[dict(start='A',end='B',b=.4,h=.75,Ecm_MPa=31000)],
                self_weight_factor=0.,analysis_engine='opensees3d',mesh_nx=4,mesh_ny=4)
    project.foundation_registry=validate_foundation_registry(entries+[{'name':'REDE','kind':'network',
                   'nodes':['1','2','3','4'],'network':config}])
    result=solve_registered_network(config,project.foundation_registry,project)
    assert 'OpenSeesPy' in result.method
    assert len(result.cases)==3
    assert all(c.status=='VERIFICAR' for c in result.cases)
    assert all(c.contact_points for c in result.cases)
