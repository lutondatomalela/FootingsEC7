from test_r03c_beam_nm import search_beam,automatic
from footingsec7.r03c_beam_summary import overview
from footingsec7.r03c_beam_nm import _auto
from test_r03c_beam_nm import MAT


def test_minimum_vertical_pitch_for_single_rows():
    cfg=dict(cover_mm=50,aggregate_mm=20,stirrup_mm=10,diameters=[16])
    rows=[dict(actions=dict(N=0,My=1,Vz=0,T=0),span_moments=dict(positive=1,negative=0))]
    assert _auto(rows,(4,.4,.2),cfg,MAT,500)['status']=='no_feasible_layout'
    assert _auto(rows,(4,.4,.236),cfg,MAT,500)['least_area_nm']


def test_overview_never_selects_failed_or_partial_candidates():
    b=search_beam(1)
    assert b['status']=='combined_not_demonstrated' and b['assessment']=='rejected'
    cases={'A':b,'B':search_beam(2),'C':automatic(10),'D':search_beam(10)}
    rows=overview(dict(beams=dict.fromkeys('ABCDE'),beam_nm=cases))
    assert all(r[2] is None for r in rows[1:4])
    assert rows[1][4]=='Limite excedido' and 'Limite de tentativas' in rows[2][-1]
    assert rows[4][2] and rows[4][5]=='Inativa'
    assert rows[5][1]=='Sem triagem pedida'
