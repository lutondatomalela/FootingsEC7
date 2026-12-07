"""Progress/cancellation regression; never mock numerical acceptance."""
import os
import threading
import time
import pytest
from footingsec7.calculation_progress import calculation_progress, CalculationCancelled, report, checkpoint
from footingsec7.foundation_network import NetworkPad, NetworkBeam, NetworkLoad
from footingsec7.network_opensees3d import solve_network_opensees


def simple_network():
    p=[NetworkPad('A',0,0,2,2,18000,h=.65),NetworkPad('B',6,0,2,2,18000,h=.65)]
    b=[NetworkBeam('A','B',.4,.75)]
    l=[NetworkLoad(n.name,case,kind,200+i*50) for i,n in enumerate(p) for case,kind in [('101','ELU'),('302','ELS_QP')]]
    return p,b,l


def test_progress_does_not_change_results():
    pytest.importorskip('openseespy.opensees')
    args=simple_network();before=solve_network_opensees('test',*args,nx=4,ny=4)
    events=[]
    with calculation_progress(lambda *a:events.append(a)):
        after=solve_network_opensees('test',*args,nx=4,ny=4)
    from dataclasses import replace
    assert before==replace(after,calculated_at=before.calculated_at)
    assert any(v[0]=='Discretização' for v in events)
    assert any(v[0]=='Análise MEF' and v[1]==0 and 'incremento' in v[3] for v in events)
    assert any(v[0]=='Análise MEF' and v[1]==1 and '302' in v[3] for v in events)
    assert events[-1][:3]==('Análise MEF',2,2)


def test_cancel_mid_increment_and_reuse_solver():
    ops=pytest.importorskip('openseespy.opensees')
    stop=threading.Event();events=[]
    def monitor(*a):
        events.append(a)
        if 'incremento 2/' in a[3]:stop.set()
    args=simple_network()
    with pytest.raises(CalculationCancelled),calculation_progress(monitor,stop):
        solve_network_opensees('cancel',*args,nx=4,ny=4)
    assert not ops.getNodeTags() # wipe in finally
    assert not any('302' in a[3] for a in events)
    assert all(c.status=='VERIFICAR' for c in solve_network_opensees('retry',*args,nx=4,ny=4).cases)


def test_cancelled_job_not_published(monkeypatch):
    from footingsec7 import project_calculation as pc,project_export
    stop=threading.Event();calls=[];events=[]
    monkeypatch.setattr(project_export,'foundation_input_fingerprint',lambda *a:'sig')
    def run(p,e):
        calls.append(e['name'])
        if e['name']=='B':stop.set();checkpoint()
        return e['name']
    monkeypatch.setattr(pc,'calculate_job',run)
    jobs=[dict(entry={'name':n},members=[n],error='') for n in 'ABC']
    result=list(pc.calculate_jobs(None,jobs,cancel=stop,stage_progress=lambda *a:events.append(a)))
    assert calls==['A','B'] and [r['result'] for r in result]==['A']
    assert len(events)==2


def test_context_reset_after_cancel():
    stop=threading.Event();stop.set()
    with pytest.raises(CalculationCancelled),calculation_progress(None,stop):report('x')
    report('outside')


@pytest.mark.skipif(os.name != 'nt' and not os.getenv('DISPLAY'),reason='Tk requires display')
def test_tk_monitor_progress_clock_and_cancel():
    import tkinter as tk
    from tkinter import ttk
    from footingsec7.gui import FootingsEC7GUI
    root=tk.Tk();root.withdraw();stop=threading.Event()
    try:
        ui=FootingsEC7GUI(root)
        frame=ttk.Frame(root);frame.pack()
        m=ui._build_calculation_monitor(frame,stop)
        ui._update_calculation_monitor(m,('Análise MEF',3,116,'101 C2'))
        assert '3/116' in m['label'].get() and float(m['bar']['value'])==3
        assert m['detail'].get()=='101 C2'
        m['start']-=65
        ui._update_calculation_monitor(m)
        assert '00:01:' in m['clock'].get()
        m['request_cancel']();ui._update_calculation_monitor(m,('Análise MEF',4,116,'next'))
        assert stop.is_set() and m['label'].get()=='Cancelamento solicitado'
        m['bar'].stop()
    finally:root.destroy()
