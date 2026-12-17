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
