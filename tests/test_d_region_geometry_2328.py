import pytest
from footingsec7.data import Materials
from footingsec7.d_region_geometry import audit_stm_geometry

def fixture():
    n={'A':(-.2,0,0),'B':(.2,0,0),'C':(0,0,.4)}
    from math import hypot
    P=100.;C=-P/2*hypot(.2,.4)/.4;T=P*.2/(2*.4)
    ms=[dict(i='A',j='C',N_kN=C),dict(i='B',j='C',N_kN=C),dict(i='A',j='B',N_kN=T)]
    ld={'A':(0,0,50),'B':(0,0,50),'C':(0,0,-100)}
    def face(p,f):
        x,y,z=p
        return dict(vertices_xyz=[(x-.07,y-.07,z),(x+.07,y-.07,z),(x+.07,y+.07,z),(x-.07,y+.07,z)],force_kN=f,inward_normal=(0,0,1 if f[2]>0 else -1))
    g=dict(footprint=[(-1.5,-1),(1.5,-1),(1.5,1),(-1.5,1)],z_bottom_m=-.2,z_top_m=.6,cover_mm=30,strut_sections=[dict(i='A',j='C',width_m=.15,height_m=.15,transverse_xyz=(0,1,0)),dict(i='B',j='C',width_m=.15,height_m=.15,transverse_xyz=(0,1,0))],tie_bars=[dict(i='A',j='B',bars=[dict(id='T1',phi_mm=16,start_xyz=(-1.3,-.05,0),end_xyz=(1.3,-.05,0)),dict(id='T2',phi_mm=16,start_xyz=(-1.3,.05,0),end_xyz=(1.3,.05,0))])],external_faces={k:[face(n[k],f)] for k,f in ld.items()})
    return n,ms,ld,g

def test_geometry_measures_areas_and_lengths():
    n,ms,ld,g=fixture();r=audit_stm_geometry(n,ms,ld,Materials(fck=30),**g)
    assert not r['blockers'];assert r['measured_members'][0]['area_mm2']==pytest.approx(22500)
    assert r['measured_members'][2]['lb_i_mm']==pytest.approx(1100)
    assert 'POR VALIDAR' in r['status']

def test_reject_strut_outside_concrete_and_eccentric_face():
    n,ms,ld,g=fixture();g['strut_sections'][0]['width_m']=3
    g['external_faces']['C'][0]['vertices_xyz']=[(x+.1,y,z) for x,y,z in g['external_faces']['C'][0]['vertices_xyz']]
    r=audit_stm_geometry(n,ms,ld,Materials(fck=30),**g)
    assert any('Prisma' in x for x in r['blockers']) and any('momento' in x for x in r['blockers'])

def test_reject_insufficient_anchorage_and_shifted_tie_axis():
    n,ms,ld,g=fixture();g['tie_bars'][0]['bars'][0]['start_xyz']=(-.25,-.04,0);g['tie_bars'][0]['bars'][0]['end_xyz']=(1.3,-.04,0)
    r=audit_stm_geometry(n,ms,ld,Materials(fck=30),**g)
    assert any('Amarração' in x for x in r['blockers']) and any('gravidade' in x for x in r['blockers'])

def test_missing_actual_strut_is_not_credited():
    n,ms,ld,g=fixture();g['strut_sections'].pop();r=audit_stm_geometry(n,ms,ld,Materials(fck=30),**g)
    assert any('falta' in x for x in r['blockers'])

def test_spreading_requires_two_directions_and_actual_bars():
    n,ms,ld,g=fixture();g['spreading_zones']=[dict(i='A',j='C',center_xyz=(-.1,0,.2),direction_xyz=(0,1,0),a_mm=40,b_mm=100,H_mm=300,thickness_mm=60,bars=[dict(id='D1',phi_mm=12,start_xyz=(-.1,-.8,.2),end_xyz=(-.1,.8,.2))])]
    r=audit_stm_geometry(n,ms,ld,Materials(fck=30),**g)
    assert r['dispersion_checks'][0]['T_kN']==pytest.approx(-ms[0]['N_kN']*.25*.6)
    assert len(r['dispersion_pending'])==2
    assert not r['blockers']
    g['spreading_zones'][0]['bars'][0]['end_xyz']=(-.1,.09,.2)
    r=audit_stm_geometry(n,ms,ld,Materials(fck=30),**g)
    assert any('Amarração da armadura de dispersão' in x for x in r['blockers'])

def test_control_volume_uses_measured_geometry_and_retains_dispersion_blocker():
    from footingsec7.d_region_stm import verify_control_volume_stm
    n,ms,ld,g=fixture()
    d=dict(volume_wrench_6d_local=[0,0,-100,0,0,0],required_boundary_wrench_6d_local=[0,0,100,0,0,0])
    r=verify_control_volume_stm(d,n,ms,{'C':ld['C']},{'A':ld['A'],'B':ld['B']},Materials(fck=30),physical_geometry=g)
    assert r['stm']['equilibrium_ok'] and r['stm']['adverse']==0
    assert r['status']=='POR VERIFICAR — DISPERSÃO TRANSVERSAL INCOMPLETA'
    assert r['physical_geometry']['measured_members'][0]['area_mm2']==pytest.approx(22500)

def test_zero_spreading_force_does_not_invent_minimum_bond_demand():
    n,ms,ld,g=fixture();g['spreading_zones']=[dict(i='A',j='C',center_xyz=(-.1,0,.2),direction_xyz=(0,1,0),a_mm=100,b_mm=100,H_mm=300,thickness_mm=60,bars=[])]
    r=audit_stm_geometry(n,ms,ld,Materials(fck=30),**g)
    assert r['dispersion_checks'][0]['T_kN']==0 and not r['blockers']
    assert r['dispersion_pending']
