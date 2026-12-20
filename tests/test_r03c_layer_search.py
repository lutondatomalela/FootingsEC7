import pytest
from test_r03c_beam_nm import automatic, MAT, project
from footingsec7.r03c_beam_nm import screen_beams
from footingsec7.r03c_study import beam_layer_table


def test_stacked_catalogue_and_report():
    assert not automatic(250,diameters=[16])['least_area_nm']
    v=automatic(250,diameters=[16],double_layer=True)
    label=v['least_area_nm']
    assert label=='Sup. 3Ø16 + 3Ø16 / Inf. 3Ø16 + 3Ø16'
    table=beam_layer_table({'V':v})
    assert len(table)==5
    for row in table[2::2]:
        assert row[6]==158 and row[8]==100 and row[10]==108
    assert not v['design_eligible']
    with pytest.raises(ValueError):
        automatic(10,double_layer='false')


def test_small_depth_no_overlapping_inner_rows():
    p=project([(0,110)])
    p['components'][0]['analysis']['beam_geometry'][0]['h']=.4
    ends=p['components'][0]['analysis']['variants'][0]['beams']['V']
    ends[2]=ends[8]=8  # 4 kN/m over a 4 m span
    cfg=dict(cover_mm=50,aggregate_mm=20,stirrup_mm=10,diameters=[16],double_layer=True)
    beam=screen_beams({'a':p},{'V':{'auto':cfg}},MAT,25,fyk=500)['V']
    assert beam['least_area_nm']=='Sup. 2Ø16 / Inf. 3Ø16 + 3Ø16'
    for candidate in beam['candidates'].values():
        assert not all('layers' in candidate[k] for k in ('top','bottom'))


def test_side_bar_clashes_with_inner_end_bars():
    from footingsec7.r03c_beam_cage import screen_cage
    from footingsec7.r03c_beam_vt import screen_vt
    cfg=dict(cover_mm=50,aggregate_mm=20,stirrup_mm=10,inner_tie=True)
    outer=dict(axis_mm=70,count=3,diameter_mm=20,pitch_mm=130)
    for count in (1,3):
        inner=dict(outer,count=count,axis_mm=170)
        top=dict(outer,layers=[outer,inner],axis_mm=70+100*count/(3+count))
        args=([dict(actions=dict(Vy=5,Vz=10,T=1))],(4,.4,.4),
              dict(top=top,bottom=outer),cfg,MAT,30,500)
        c=screen_cage(*args,screen_vt(*args))
        assert bool(c['side'])==(count==1)
        if count==1:
            assert c['side']['start_axis_mm']==70
