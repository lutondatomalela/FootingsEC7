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
        w.root.destroy()
    finally:root.destroy()
