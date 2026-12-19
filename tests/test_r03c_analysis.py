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
    from footingsec7.r03c_project import _analyze_project
    from dataclasses import replace
    cache={}
    def compute(opt):
        return _analyze_project(p,[opt],cache=cache,progress=None,**kw)['components'][0]['analysis']
    opt=MeshOptions(('P',),.3,single_divisions=8,recovery_cases=(0,))
    base=compute(opt)
    assert compute(replace(opt)) is base
    assert compute(replace(opt,single_divisions=9)) is not base
    assert compute(replace(opt,recovery_cases=(1,))) is not base
    with pytest.raises(ValueError):
        compute(replace(opt,recovery_cases=(False,)))
    assert len(cache)==3


def test_recovery_reuses_only_exact_translated_triangles(monkeypatch):
    ops=pytest.importorskip('openseespy.opensees')
    from footingsec7.r03c_recovery import recover
    tri=np.array([[0.,0.],[1.,0.],[0.,1.]])
    xy=np.vstack([tri,tri+2,tri+4,tri*1.0000000001,tri@np.array([[0.,1.],[-1.,0.]])])
    faces=np.arange(15).reshape(5,3)
    h=np.array([.5,.5,.6,.5,.5])
    u=np.random.default_rng(42).normal(size=(3,15,6))*1e-5
    kw=dict(E=33e6,nu=.2,force_cases=(0,2),batch_size=2)
    ref=[recover(xy,[face],[th],u,**kw) for face,th in zip(faces,h)]
    original=ops.element
    shells=[]
    def record(kind,*args):
        if kind=='ASDShellT3':
            shells.append(kind)
        return original(kind,*args)
    monkeypatch.setattr(ops,'element',record)
    actual=recover(xy,faces,h,u,**kw)
    assert len(shells)==4
    for i,arr in enumerate(actual):
        np.testing.assert_array_equal(arr,np.concatenate([r[i] for r in ref],axis=1))


def test_contact_failure_reports_mesh_without_retry(monkeypatch):
    from footingsec7.r03c_contact import ContactSystem
    calls=[]
    def fail(*args):
        calls.append(True)
        raise RuntimeError('Contact did not converge')
    monkeypatch.setattr(ContactSystem,'solve',fail)
    with pytest.raises(RuntimeError,match=r'a/test: Contact did not converge.*Grupo P.*128 triângulos.*176[.]777 mm'):
        run(project())
    assert len(calls)==1


def test_tangent_stick_open_and_slide():
    import scipy.sparse as sp
    from footingsec7.r03c_contact import ContactSystem
    eye=sp.eye(6,format='csr')
    g=[eye[i::3] for i in range(3)]
    system=ContactSystem(eye,[1,2],g,np.zeros((2,3)),kz=10,kt=4,mu=.5)
    for x in (.1,2.):
        u=np.array([x,.1,-1.,.2,.3,1.])
        def r(v):
            return system.residual(v,np.zeros(6))
        fd=np.column_stack([(r(u+d)-r(u-d))/2e-6 for d in np.eye(6)*1e-6])
        np.testing.assert_allclose(system.tangent(u).toarray(),fd,atol=1e-8)


def test_parallel_components_preserve_order_and_results():
    pytest.importorskip('openseespy.opensees')
    from footingsec7.r03c_project import MeshOptions, analyze_project
    p=project()
    p['geometry']=dict(gamma_concrete=25,gamma_backfill=18,D=1)
    p['independent_mef_settings']=dict(kt_kN_m3=10000,mu=.5)
    p['node_coordinates']['2']=dict(x=6,y=0)
    p['foundation_registry'].append(dict(p['foundation_registry'][0],name='Q',nodes=['2']))
    table=p['reaction_table']
    table['rows'].append(dict(table['rows'][0],node='2',FZ=500))
    table.update(ec7_mode='all_both',fz_compression_sign='positive',
                 invert_transverse_and_moments=True,sls_cases='',
                 sls_frequent_cases='',sls_quasi_permanent_cases='')
    opts=[MeshOptions((n,),.3,single_divisions=6,recovery_cases=(0,)) for n in ('Q','P')]
    kw=dict(elu_selection='a',fill_thickness_cap_m=.6,
            standalone_properties=dict(Ecm_MPa=33000,nu=.2,ks_kN_m3=16000))
    for bad in (0,-1,True,1.5):
        with pytest.raises(ValueError,match='workers'):
            analyze_project(p,opts,workers=bad,**kw)
    seq=analyze_project(p,opts,**kw)
    events=[]
    par=analyze_project(p,opts,workers=2,progress=lambda *e:events.append(e),**kw)
    assert sorted(events)==[(('P',),3,3),(('Q',),3,3)]
    for a,b in zip(seq['components'],par['components'],strict=True):
        assert a['names']==b['names']
        for field in ('u','stress','variants','force_audit'):
            np.testing.assert_equal(a['analysis'][field],b['analysis'][field])


def test_boundary_pressure_peak_interpolates_clipped_edge():
    from types import SimpleNamespace
    from shapely.geometry import box
    from footingsec7.r03c_geometry import Transfer
    from footingsec7.r03c_analysis import _boundary_samples,_max_compression
    xy=np.array([[0.,0.],[1.,0.],[1.,1.],[0.,1.]])
    whole=box(0,0,1,1)
    t=Transfer(SimpleNamespace(xy=xy,faces=np.array([[0,1,2],[0,2,3]]),polygons={'P':whole}))
    z=-.01*xy[:,0]
    half=_boundary_samples(t,box(0,0,.5,1))
    assert _max_compression(z,xy[:,0]<=.5,half)==pytest.approx(.005)
    assert _max_compression(-z,xy[:,0]<=.5,half)==0.
    full=_boundary_samples(t,whole)
    assert len(full[0])==0
    assert _max_compression(z,np.ones(4,bool),full)==pytest.approx(.01)
