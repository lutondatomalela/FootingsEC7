"""Independent arithmetic cases and systematic catalogue/geometry sweeps."""
import math
import pytest
from footingsec7.data import Materials
from footingsec7.foundation_network import NetworkPad
from footingsec7.network_punching import _support_shape
from footingsec7.punching_reinforcement import propose
from footingsec7.punching_closure import anchorage_geometry,check_hook_detail
from footingsec7.d_region_stm import verify_stm,irregular_demand


def make(d,v,*,inner=None,case='101'):
    u=1.6+2*math.pi*2*d/1000
    rows=[dict(a_m=2*d/1000,u_m=u,vEd_MPa=v,vRd_MPa=.7,ratio=v/.7,clipped=False,contour_kind='equidistante')]
    if inner is not None:rows.insert(0,dict(a_m=d/1000,u_m=1.6+2*math.pi*d/1000,vEd_MPa=inner,vRd_MPa=1.4,ratio=inner/1.4,clipped=False,contour_kind='equidistante'))
    return dict(case=case,d_mm=d,face={'ratio':.7},edge=False,interference=False,reverse=False,perimeters=rows)


@pytest.mark.parametrize('d',[250.,390.,550.,700.])
@pytest.mark.parametrize('v',[.72,.80,.95,1.04,1.06])
def test_catalogue_and_perimeter_envelope(d,v):
    p=NetworkPad('A',0,0,9,9,15000,h=(d+110)/1000)
    r=propose(p,(0,0,.4,.4,'rectangular'),[make(d,v),make(d,v*.99,case='102')],Materials(fck=30),75,_support_shape)
    if v>1.05:assert r['status'].startswith('LIMITE');return
    # Geometry may exclude the catalogue; any returned candidate must pass
    # the explicit 6.52 formula and retain all sampled case rows.
    if 'rings' not in r:assert r['status']=='POR VERIFICAR';return
    assert r['coverage_ok']
    vrd=min(1.05,.75*.7+1.5*r['minimum_ring_Asw_mm2']*min(500/1.15,250+.25*d)/(r['sr_mm']*r['u1_m']*1000))
    assert r['vRd_cs_checked_u1_MPa']==pytest.approx(vrd)
    assert len(r['perimeter_checks'])==4
    assert all(g['resistance_MPa']<=1.05+1e-8 for g in r['perimeter_checks'])
    assert all(x['legs']%2==0 for x in r['rings'])


def test_inner_no_false_reinforced_approval_and_outer():
    p=NetworkPad('A',0,0,6,6,15000,h=.5)
    r=propose(p,(0,0,.4,.4,'rectangular'),[make(390.,.9,inner=1.45)],Materials(fck=30),75,_support_shape)
    assert r['inner_pending']==1
    assert [g for g in r['perimeter_checks'] if g['a_m']==.39][0]['reference']=='6.50'
    assert any(g['contour_kind']=='exterior 6.54' for g in r['perimeter_checks'])


@pytest.mark.parametrize('phi',[8,10,12,16,20,25])
@pytest.mark.parametrize('h',[250,400,600])
def test_hook_geometry_sweep(phi,h):
    g=anchorage_geometry(h,75,phi,180)
    assert g['mandrel_mm']==(4 if phi<=16 else 7)*phi
    assert g['tail_135_mm']==max(5*phi,50)
    assert (g['status']=='PORMENOR POR CONFIRMAR')==(min(h-150-phi,180)>=g['required_envelope_mm'])


@pytest.mark.parametrize('fck',[20,30,40,55,70])
@pytest.mark.parametrize('phi',[10.,12.,16.])
@pytest.mark.parametrize('ab',[30.,80.,150.])
def test_hook_concrete_bend(fck,phi,ab):
    m=Materials(fck=fck,alpha_cc=1,gamma_c=1.5)
    f=math.pi*phi**2/4*300/1000;dm=max(4*phi,1000*f*(1/ab+1/(2*phi))/(min(fck,55)/1.5))
    inp=dict(phi_mm=phi,mandrel_mm=dm,tail_mm=max(5*phi,50.),angle_deg=135.,ab_mm=ab,force_kN=f,inside_bar_mm=phi,cover_mm=75.,required_cover_mm=60.,available_height_mm=1000.,available_chord_mm=1000.)
    r=check_hook_detail(m,**inp);assert r['mandrel_required_mm']==pytest.approx(dm);assert r['status'].startswith('COMPARAÇÕES OK')
    inp['mandrel_mm']=dm*.99;assert check_hook_detail(m,**inp)['status']=='NÃO OK'


def truss(P,a,z,area_t=2000,area_s=100000):
    # symmetric two-strut model, independent solution by joint equilibrium
    nodes={'A':(-a,0,0),'B':(a,0,0),'C':(0,0,z)}
    comp=-P/2*math.hypot(a,z)/z;T=P*a/(2*z)
    ms=[dict(i='A',j='C',N_kN=comp,area_mm2=area_s,face_i_mm2=area_s,face_j_mm2=area_s),dict(i='B',j='C',N_kN=comp,area_mm2=area_s,face_i_mm2=area_s,face_j_mm2=area_s),dict(i='A',j='B',N_kN=T,area_mm2=area_t,phi_mm=16.,lb_i_mm=1500.,lb_j_mm=1500.)]
    loads={'A':(0,0,P/2),'B':(0,0,P/2),'C':(0,0,-P)}
    faces={k:[dict(force_kN=v,area_mm2=area_s)] for k,v in loads.items()}
    return nodes,ms,loads,faces


@pytest.mark.parametrize('P',[100.,300.,600.])
@pytest.mark.parametrize('a',[.2,.4,.8])
@pytest.mark.parametrize('z',[.25,.4,.6])
def test_stm_independent_equilibrium(P,a,z):
    n,ms,loads,faces=truss(P,a,z)
    r=verify_stm(n,ms,loads,Materials(fck=30),loaded_faces=faces)
    assert r['equilibrium_ok'] and r['external_faces_checked']
    assert r['max_residual_kN']<1e-8
    assert r['external_moment_kNm']==pytest.approx([0,0,0])
    tie=next(g for g in r['checks'] if g['check']=='Tirante')
    assert tie['effect']==pytest.approx(P*a/(2*z)*1000/2000)
    ms[-1]['N_kN']*=.99;assert not verify_stm(n,ms,loads,Materials(fck=30))['equilibrium_ok']


def test_stm_capacity_and_missing_face_error():
    n,ms,loads,faces=truss(600,.8,.25,area_t=100,area_s=5000)
    r=verify_stm(n,ms,loads,Materials(fck=30),loaded_faces=faces)
    assert r['equilibrium_ok'] and r['adverse']>0 and r['status']=='NÃO OK'
    with pytest.raises(ValueError):verify_stm(n,ms,loads,Materials(fck=30),loaded_faces={})


def test_region_d_resultant_not_capacity():
    d=dict(governing=dict(a_m=.2,u_m=.3,Vred_kN=100.,Mx_red_kNm=20.,My_red_kNm=30.,Rsoil_kN=50.))
    r=irregular_demand(d);assert r['N_red_kN']==100 and r['Mx_red_kNm']==20 and 'POR DEFINIR' in r['status']


def test_closure_exports(tmp_path):
    from footingsec7.foundation_network import NetworkResult,NetworkCaseResult
    from footingsec7.network_export import export_html,export_xlsx
    from openpyxl import load_workbook
    p=NetworkPad('A',0,0,6,6,15000,h=.5)
    prop=propose(p,(0,0,.4,.4,'rectangular'),[make(390.,.9,inner=1.45)],Materials(fck=30),75,_support_shape)
    prop.update(element='A',node='1',section='Punçoamento — nó 1',local_angle_deg=0.,local_origin_m=(0.,0.),elu_evaluated=1)
    c=NetworkCaseResult('101','ELU','VERIFICAR','Ensaio')
    c.horizontal_audit['punching_reinforced_checks']=[dict(element='A',node='1',**g) for g in prop['perimeter_checks']]
    c.horizontal_audit['punching_d_regions']=[dict(element='A',node='1',**irregular_demand(dict(governing=dict(a_m=.2,u_m=.3,Vred_kN=100.,Mx_red_kNm=20.,My_red_kNm=30.,Rsoil_kN=50.))))]
    r=NetworkResult('Sintético',[c],design_screen=[prop]);x=tmp_path/'a.xlsx';h=tmp_path/'a.html';export_xlsx(r,x);export_html(r,h)
    wb=load_workbook(x,read_only=True)
    for sheet in ('Puncoamento_reforcado','Puncoamento_amarracao','Regioes_D_puncoamento'):
        assert sheet in wb.sheetnames and len(list(wb[sheet].values))>1
    wb.close();assert 'auditoria da disposição' in h.read_text(encoding="utf-8") and 'Regiões D' in h.read_text(encoding="utf-8")


def test_required_ab_from_available_mandrel():
    m=Materials(fck=30,alpha_cc=1,gamma_c=1.5)
    g=anchorage_geometry(500,75,10,220,m)
    assert g['status']=='PORMENOR POR CONFIRMAR'
    f=g['force_full_yield_kN']*1000
    assert f*(1/g['ab_min_mm']+1/20)/20==pytest.approx(g['mandrel_max_mm'])
    assert anchorage_geometry(300,75,16,130,m)['status']=='GEOMETRIA INSUFICIENTE'
