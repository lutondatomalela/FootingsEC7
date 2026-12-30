import tkinter as tk
from tkinter import ttk
from footingsec7.r03c_results_gui import ResultsWindow


def test_beam_filter_and_diagnostic_history():
    root=tk.Tk()
    root.withdraw()
    try:
        book=ttk.Notebook(root)
        view=ResultsWindow.__new__(ResultsWindow)
        cfg=dict(least_area_nm='A',constraints=dict(biaxial_divisions=2),
                 cage_vt=dict(links=dict(vertical=2)),service=dict(status='screening_only'),
                 biaxial=dict(status='sampled_equilibrium',checked=5))
        checks={}
        for face in ('top','bottom'):
            for key in ('sigma_c_C','sigma_c_QP','sigma_s_C','wk_QP'):
                kind='ELS_QP' if key.endswith('_QP') else 'ELS_C'
                trace=dict(case='Q' if kind=='ELS_QP' else 'C',kind=kind,x_m=1.,mesh='m')
                checks[face+'_'+key]=dict(face=face,check=key,value=.1,limit=.4,ratio=.25,trace=trace)
        complete=dict(cfg,status='screening_only',candidates={'A':dict(within_nm=True)},
                      service=dict(status='screening_only',checks=checks),
                      biaxial=dict(cfg['biaxial'],stations=5,unresolved=0))
        bad=dict(cfg,search=dict(status='limit_reached',selected=None,
                 attempts=[dict(label='B',failures=['ELS'],details=['Betão QP'])]))
        view.data=dict(summary=dict(beams={'V1':{},'V2':{},'V3':{},'V4':{}},beam_nm={'V1':complete,'V2':bad,'V4':cfg}))
        view._beams(book)
        root.update()
        assert len(view.beam_tree.get_children())==4
        view.beam_filter.invoke()
        root.update()
        assert view.beam_tree.get_children()==('1','2','3')
        assert view.beam_tree.set('3',1)=='Triagem incompleta'
        assert view.beam_tree.set('3',2)==''
        assert view.beam_tree.set('1',2)==''
        assert view.attempt_tree.set(view.attempt_tree.get_children()[0],2)=='ELS'
        view.beam_tree.selection_set('2')
        root.update()
        assert not view.attempt_tree.get_children()
        view.beam_filter.invoke()
        assert len(view.beam_tree.get_children())==4
    finally:
        root.destroy()
