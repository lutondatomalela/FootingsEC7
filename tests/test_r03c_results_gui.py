import json
import pytest
import tkinter as tk
from footingsec7.r03c_results_gui import ResultsWindow,load_result,map_color,map_max
from test_r03c_study import synthetic_study


def test_color_and_invalid_result(tmp_path):
    assert map_color(0,10)!=map_color(10,10)
    with pytest.raises(ValueError):map_color(-1,10)
    p=tmp_path/'invalid.json';p.write_text(json.dumps({'design_eligible':True}),encoding='utf-8')
    with pytest.raises(ValueError):load_result(p)


def test_result_browser_live_export(tmp_path):
    pytest.importorskip('openseespy.opensees')
    from footingsec7.r03c_study import run_study,write_outputs
    project,settings=synthetic_study();d=run_study(project,settings);write_outputs(d,tmp_path/'out')
    result=load_result(tmp_path/'out'/'R03C_resultados.json')
    assert map_max(result['visuals'],'pressure_CAR_kPa')>0
    root=tk.Tk();root.withdraw()
    try:
        w=ResultsWindow(root,result);w.root.update();w.field.set('Pressão ELS-CAR');w.redraw()
        assert len(w.canvas.find_all())>10
        assert 'kPa' in w.legend.cget('text')
        assert len(w.check_tree.get_children())==20
        w._refresh_checks()
        assert len(w.check_tree.get_children())==20
        w.root.destroy()
    finally:root.destroy()


def test_governing_rows_match_export_and_handle_legacy():
    pytest.importorskip('openseespy.opensees')
    from footingsec7.r03c_results_gui import governing_rows
    from footingsec7.r03c_study import run_study,tables
    data=run_study(*synthetic_study())
    rows=governing_rows(data,'P')
    exported=sorted(tables(data)['Verificações'][1:],key=lambda v:v[6],reverse=True)
    assert len(rows)==len(exported)==20
    for row,v in zip(rows,exported):
        assert row[:3]==(v[1],v[2],f'{100*v[6]:.2f} %')
        assert row[3:]==tuple(v[i] for i in (7,9,10,11,13,14,19,20,21,22,15,16,17,18,4,5,3))
    for face in data['regions']['P']['governing_by_mesh']['m']['detail']['faces'].values():
        for q in face['checks'].values():
            q.pop('M_shift')
    assert all(row[10] is None for row in governing_rows(data,'P'))
    assert governing_rows(dict(data,variant_catalogue=[]),'P')==[]
    data['regions']['P']['selected']=None
    assert governing_rows(data,'P')==[]
