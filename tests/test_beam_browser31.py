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
        bad=dict(cfg,search=dict(status='limit_reached',selected=None,
                 attempts=[dict(label='B',failures=['ELS'],details=['Betão QP'])]))
        view.data=dict(summary=dict(beams={'V1':{},'V2':{},'V3':{}},beam_nm={'V1':cfg,'V2':bad}))
        view._beams(book)
        root.update()
        assert len(view.beam_tree.get_children())==3
        view.beam_filter.invoke()
        root.update()
        assert len(view.beam_tree.get_children())==2
        assert view.beam_tree.set('1',2)==''
        assert view.attempt_tree.set(view.attempt_tree.get_children()[0],2)=='ELS'
        view.beam_tree.selection_set('2')
        root.update()
        assert not view.attempt_tree.get_children()
        view.beam_filter.invoke()
        assert len(view.beam_tree.get_children())==3
    finally:
        root.destroy()
