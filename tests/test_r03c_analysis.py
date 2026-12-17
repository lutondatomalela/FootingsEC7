import numpy as np
import pytest
from footingsec7.r03c_analysis import Variant, validate_variants, reference_fill, analyze_component


def project(*, N=300, M=0, H=0):
    g=dict(B=2,L=2,h=.6,column_offset_x=0,column_offset_y=0)
    return dict(foundation_registry=[dict(kind='isolated',name='P',nodes=['1'],geometry=g)],node_coordinates={'1':dict(x=0,y=0)},action_reference_policy='footing_top',reaction_table=dict(rows=[dict(node='1',case='a',active=True,FX=-H,FY=0,FZ=N,MX=0,MY=-M,MZ=0)]))


def run(p,variants=None):
    pytest.importorskip('openseespy.opensees')
    return analyze_component(p,['P'],['a'],variants or [Variant('a','ELU','test',1)],step=.3,soil_kt=10000,soil_mu=.5,concrete_weight=25,fill_pressure=lambda m:np.zeros(len(m.faces)),standalone_properties=dict(Ecm_MPa=33000,nu=.2,ks_kN_m3=16000),single_divisions=8)


def test_explicit_variants_and_reuse():
    v=[Variant('a','ELU','fav',1),Variant('a','ELU','unfav',1.35),Variant('a','ELU','A2',1)]
    o=run(project(),v)
    assert o['unique_solves']==2 and len(o['variants'])==3
    assert np.array_equal(o['u'][0],o['u'][2])
    for r in o['variants']:
        p=r['pads']['P'];assert p['reaction_partition_kN']==pytest.approx(300+60*r['factor'],abs=1e-5)
        assert p['contact_pct']==100
        assert r['equilibrium_error']<1e-5
    assert not o['design_eligible']


@pytest.mark.parametrize('bad',[[],[Variant('a','?','a',1)],[Variant('b','ELU','a',1)],[Variant('a','ELU','a',-1)],[Variant('a','ELU','a',float('nan'))],[Variant('a','ELU','a',1),Variant('a','ELS_C','b',1)],[Variant('a','ELU','a',1)]*2])
def test_reject_bad_variants(bad):
    with pytest.raises(ValueError):validate_variants(bad,['a'])


def test_explicit_fill_law():
    assert reference_fill(np.array([.5,.6,.85]),unit_weight=18,depth=1,thickness_cap=.6)==pytest.approx([9,7.2,7.2])
    with pytest.raises(ValueError):reference_fill(np.array([.5]),unit_weight=18,depth=.4,thickness_cap=.6)


def test_partial_uplift():
    o=run(project(M=180));r=o['variants'][0];p=r['pads']['P']
    assert 0<p['contact_pct']<100
    assert p['reaction_partition_kN']==pytest.approx(360,abs=1e-4)
    assert r['equilibrium_error']<1e-4


def test_impossible_sliding_fails_closed():
    with pytest.raises(RuntimeError,match='Global contact equilibrium impossible'):run(project(H=200))


def test_fresh_displacement_recovery_and_equilibrium():
    p=project(M=180)
    pytest.importorskip('openseespy.opensees')
    v=[Variant('a','ELU','test',1)]
    out=analyze_component(p,['P'],['a'],v,step=.3,soil_kt=10000,soil_mu=.5,concrete_weight=25,fill_pressure=lambda m:np.zeros(len(m.faces)),standalone_properties=dict(Ecm_MPa=33000,nu=.2,ks_kN_m3=16000),single_divisions=8,recovery_cases=[0])
    assert out['stress'].shape==(1,len(out['mesh'].faces),3,8)
    assert np.isfinite(out['stress']).all()
    assert out['force_audit'][0]['max_dof_residual']<out['force_audit'][0]['tolerance']
    assert not out['design_eligible']


def test_reference_project_catalogue_and_run():
    from footingsec7.r03c_project import MeshOptions,reference_variants,analyze_project
    p=project();p['geometry']=dict(gamma_concrete=25,gamma_backfill=18,D=1);p['independent_mef_settings']=dict(kt_kN_m3=10000,mu=.5)
    p['reaction_table'].update(ec7_mode='all_both',fz_compression_sign='positive',invert_transverse_and_moments=True,sls_cases='',sls_frequent_cases='',sls_quasi_permanent_cases='')
    cases,v=reference_variants(p,elu_selection='a');assert cases==['a'] and len(v)==3
    with pytest.raises(ValueError):reference_variants(p,elu_selection='')
    p['reaction_table']['sls_cases']='a'
    with pytest.raises(ValueError):reference_variants(p,elu_selection='a')
    p['reaction_table']['sls_cases']=''
    pytest.importorskip('openseespy.opensees')
    kw=dict(elu_selection='a',fill_thickness_cap_m=.6,standalone_properties=dict(Ecm_MPa=33000,nu=.2,ks_kN_m3=16000))
    with pytest.raises(ValueError):analyze_project(p,[],**kw)
    r=analyze_project(p,[MeshOptions(('P',),.3,single_divisions=8)],**kw)
    assert len(r['components'])==1 and r['components'][0]['analysis']['unique_solves']==2
    assert not r['da1_qualified'] and not r['design_eligible']
