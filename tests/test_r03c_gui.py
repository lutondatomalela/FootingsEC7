import json,time,os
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


def test_cancel_solver_tree(tmp_path):
    import os,subprocess,sys
    from footingsec7.r03c_gui import _stop_tree
    ready=tmp_path/'ready'
    child="import pathlib,sys,time; pathlib.Path(sys.argv[1]).touch(); time.sleep(20)"
    parent="import subprocess,sys,time; subprocess.Popen([sys.executable,'-c',sys.argv[1],sys.argv[2]]); time.sleep(20)"
    proc=subprocess.Popen([sys.executable,'-c',parent,child,str(ready)],
                          stdout=subprocess.PIPE,start_new_session=os.name!='nt')
    try:
        deadline=time.monotonic()+8
        while not ready.exists() and time.monotonic()<deadline:
            time.sleep(.02)
        assert ready.exists()
        _stop_tree(proc)
        # Both processes hold the pipe. A surviving child would block EOF.
        proc.communicate(timeout=5)
        assert proc.returncode!=0
    finally:
        if proc.poll() is None:
            proc.kill()
            proc.wait()


@pytest.mark.parametrize('native',[False,True] if os.environ.get('FOOTINGSEC7_TEST_EXE')=='1' else [False])
def test_parallel_study_and_grid_review_cli(tmp_path,native):
    import subprocess,sys
    from pathlib import Path
    pytest.importorskip('openseespy.opensees')
    project,settings=synthetic_study()
    project['node_coordinates']['2']=dict(x=6,y=0)
    project['foundation_registry'].append(dict(project['foundation_registry'][0],name='Q',nodes=['2']))
    rows=project['reaction_table']['rows']
    rows.extend([dict(row,node='2') for row in rows])
    opts=settings['mesh_sets']['m']
    opts.append(dict(opts[0],names=['Q']))
    paths=[tmp_path/'projeto ç.json',tmp_path/'config.json']
    for path,obj in zip(paths,[project,settings]):
        path.write_text(json.dumps(obj),encoding='utf-8')
    args=[sys.executable,str(Path(__file__).resolve().parents[1]/'FootingsEC7.py'),
          '--r03c-study',*map(str,paths)]
    if native:
        exe=Path(__file__).resolve().parents[1]/'FootingsEC7.exe'
        assert os.name=='nt' and exe.is_file()
        args=[str(exe),*args[2:]]
    def invoke(*extra):
        r=subprocess.run([*args,*extra],capture_output=True,timeout=90)
        assert r.returncode==0,(r.stdout,r.stderr)
        return r.stdout
    review=invoke('--review-grid')
    if not native:assert review.count(b'Malha m |')==2
    assert len(list(tmp_path.iterdir()))==2
    dest=tmp_path/'resultado'
    log=invoke(str(dest),'--workers','2','--progress')
    # The Windows GUI launcher does not relay its child process's stdout.
    if not native:
        assert b'processos por malha | 2' in log and b'Dimensionamento EC2' in log
        assert b'Tempo total do estudo' in log and b'Triagem EC2' in log
        assert b'Componente P' in log and b'Componente Q' in log
    data=json.loads((dest/'R03C_resultados.json').read_text(encoding='utf-8'))
    assert set(data['summary']['pads'])=={'P','Q'}
    assert data['design_eligible'] is False
    assert (dest/'R03C_memoria_estudo.pdf').read_bytes().startswith(b'%PDF')
    assert (dest/'R03C_resultados.xlsx').read_bytes().startswith(b'PK')
    assert (dest/'R03C_sintese.html').stat().st_size>0
    before=(dest/'R03C_resultados.json').read_bytes()
    refused=subprocess.run([*args,str(dest),'--workers','2'],capture_output=True,timeout=90)
    assert refused.returncode==2
    assert (dest/'R03C_resultados.json').read_bytes()==before
    assert len(list(dest.iterdir()))==4
    assert json.loads(paths[1].read_text(encoding='utf-8'))==settings
