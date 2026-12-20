import pytest
from test_r03c_beam_nm import project,MAT,screen_beams


def run(mz,vy=0,divisions=4):
    p=project([(0,50)])
    end=p['components'][0]['analysis']['variants'][0]['beams']['V']
    end[1],end[7]=-vy,vy
    end[5],end[11]=-mz,mz-4*vy
    cfg=dict(cover_mm=40,stirrup_mm=10,aggregate_mm=20,biaxial_divisions=divisions)
    return screen_beams({'a':p},{'V':{'auto':cfg}},MAT,25,fyk=500,fck=30)['V']['biaxial']


def test_uniaxial_equilibrium():
    r=run(0)
    assert r['checked']==5 and r['distinct_solves']==3
    assert r['status']=='sampled_equilibrium' and not r['design_eligible']
    assert r['evidence']['recovered']==pytest.approx([0,-62,0],abs=1e-5)


def test_reflection_and_lateral_bars():
    a,b=run(13,2),run(-13,-2)
    assert a['unresolved']==b['unresolved']==0
    assert a['reserved_per_side_mm2']>0
    assert len(a['evidence']['steel_strains'])>6
    first,second=a['evidence']['strain_plane'],b['evidence']['strain_plane']
    assert first==pytest.approx([second[0],-second[1],second[2]],abs=1e-9)
    assert a['trace']['actions']['Mz']==pytest.approx(13-2*a['trace']['x_m'])


def test_unresolved_and_missing_cage():
    assert run(5000,divisions=1)['status']=='not_demonstrated'
    assert run(0,2000)['status']=='not_assessed'
    with pytest.raises(ValueError):
        run(0,divisions=0)
