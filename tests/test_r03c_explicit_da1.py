import pytest
from footingsec7.r03c_project import reference_variants
from test_r03c_study import synthetic_study


def explicit():
    p,s=synthetic_study()
    t=p['reaction_table'];t['rows'].append(dict(t['rows'][0],case='b',FZ=450))
    t.update(ec7_mode='explicit_da1',c1_cases='a',c2_cases='b',da1_generation_reference='Synthetic distinct input sets')
    s['elu_selection']='a b'
    return p,s


def test_separated_variants_and_replay_policy():
    p,s=explicit();cases,v=reference_variants(p,elu_selection=s['elu_selection'])
    assert [(x.case,x.tag,x.factor) for x in v if x.kind=='ELU']==[('a','C1 G_fav',1.),('a','C1 G_unf',1.35),('b','C2 G_A2',1.)]
    p,s=synthetic_study();_,v=reference_variants(p,elu_selection='a')
    assert [x.tag for x in v if x.kind=='ELU']==['C1 G_fav','C1 G_unf','C2 G_A2']


@pytest.mark.parametrize('bad',[dict(c1_cases='a b'),dict(c2_cases='a'),dict(c2_cases=''),dict(c2_cases='c'),dict(da1_generation_reference='')])
def test_invalid_provenance_or_coverage(bad):
    p,s=explicit();p['reaction_table'].update(bad)
    with pytest.raises(ValueError):reference_variants(p,elu_selection=s['elu_selection'])


def test_separate_source_loads_in_real_engine():
    pytest.importorskip('openseespy.opensees')
    from footingsec7.r03c_study import run_study
    p,s=explicit();d=run_study(p,s)
    assert d['action_basis']['policy']=='R03C_EXPLICIT_IMPORTED_C1_C2'
    assert d['action_basis']['independent_da1_verified'] is False
    assert d['summary']['pads']['P']['pressure_ELU_kPa']['case']=='b'
    assert d['design_eligible'] is False and d['da1_qualified'] is False
