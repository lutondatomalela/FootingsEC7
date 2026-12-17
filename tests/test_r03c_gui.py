import json,time
import pytest
import tkinter as tk
from footingsec7.r03c_gui import StudyWindow
from test_r03c_study import synthetic_study


def test_study_window_real_process(tmp_path,monkeypatch):
    pytest.importorskip('openseespy.opensees')
    root=tk.Tk();root.withdraw();app=StudyWindow(root)
    def error(*args,**kwargs):raise AssertionError(str(args))
    monkeypatch.setattr('footingsec7.r03c_gui.messagebox.showerror',error)
    project,settings=synthetic_study();p=tmp_path/'projeto ç.json';s=tmp_path/'configuração.json';o=tmp_path/'resultados estudo'
    p.write_text(json.dumps(project),encoding='utf-8');s.write_text(json.dumps(settings),encoding='utf-8')
    try:
        for k,v in [('project',p),('settings',s),('output',o)]:app.values[k].set(str(v))
        app.start();deadline=time.monotonic()+90
        while app.process is not None and time.monotonic()<deadline:
            root.update();time.sleep(.02)
        root.update()
        assert app.finished==o.resolve(),app.log.get('1.0','end')
        assert all(str(b.cget('state'))=='normal' for b in app.file_buttons)
        assert (o/'R03C_memoria_estudo.pdf').read_bytes().startswith(b'%PDF')
    finally:
        if app.process is not None:app.process.terminate()
        root.destroy()
