import pytest
from footingsec7.r03c_config import proposed_values,build_settings
from test_r03c_study import synthetic_study

def fields():
    p,s=synthetic_study();p['foundation_registry'][0]['geometry'].update(bx=.4,ly=.4)
    v=proposed_values(p);v.update(s['standalone_properties']);v.update(s['material']);v.update(s['limits']);v.update(s['ground_limits']);v.update(fck=30,fyk=500,elu_selection='a',step=.3,single_divisions=8,fill_thickness_cap_m=.6,grade_above_top_m=.4,cover_mm=50,diameters='16',spacings='125')
    return p,v

def test_configuration_generation_and_confirmation():
    p,v=fields();a=build_settings(p,v);assert a['load_patches_wkt']=={} and a['design']['P']['uniform_catalogue']['diameters']==[16]
    b=build_settings(p,v,generate_patches=True);assert 'P' in b['load_patches_wkt']
    from shapely import from_wkt
    assert from_wkt(b['load_patches_wkt']['P'][0]).area==pytest.approx(.16)
    v['pressure_ELU_kPa']=''
    with pytest.raises(ValueError):build_settings(p,v)

def test_generated_configuration_real_engine():
    pytest.importorskip('openseespy.opensees')
    from footingsec7.r03c_study import run_study
    p,v=fields();r=run_study(p,build_settings(p,v,generate_patches=True));assert r['regions']['P']['status']=='screening_only'
    assert r['design_eligible'] is False


def test_mixed_support_patches_require_explicit_axes_and_preserve_wall():
    from types import SimpleNamespace
    from shapely import from_wkt
    from footingsec7.r03c_config import proposed_patches
    support=dict(confirmed_independent=True,node='N',xyz=[6,7,0],shape='rectangular',bx=.4,ly=.25)
    wall=dict(x1=0,y1=0,x2=1,y2=0,thickness=.2)
    entry=dict(kind='strip',extended=dict(walls=[wall]),confirmed_point_supports=[support])
    plan=SimpleNamespace(entries={'A':entry},pads={'A':dict(x=6,y=7,angle_deg=90)})
    assert proposed_patches(plan)=={}
    w,c=map(from_wkt,proposed_patches(plan,point_axes_global=True)['A'])
    assert w.bounds==pytest.approx((5.9,7,6.1,8))
    assert c.bounds==pytest.approx((5.8,6.875,6.2,7.125))
    wall['thickness']=0
    assert proposed_patches(plan,point_axes_global=True)=={}
    wall['thickness']=.2
    for bad in [dict(confirmed_independent=False),dict(bx=-1),dict(xyz=[float('nan'),0]),dict(shape='unknown')]:
        entry['confirmed_point_supports']=[dict(support,**bad)]
        with pytest.raises(ValueError):
            proposed_patches(plan,point_axes_global=True)


def test_missing_patch_warning_before_solving():
    from footingsec7.r03c_study import run_study
    pytest.importorskip('openseespy.opensees')
    p,v=fields()
    messages=[]
    result=run_study(p,build_settings(p,v),status=messages.append)
    assert 'Áreas de carga em falta em P' in messages[0]
    assert messages[0] in result['pending']
    assert result['regions']['P']['status']=='not_assessed_missing_physical_load_patches'
