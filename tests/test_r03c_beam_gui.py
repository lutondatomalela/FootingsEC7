import tkinter as tk
import pytest
from footingsec7.r03c_beam_gui import BeamDialog,parse_options,FIELDS


@pytest.mark.parametrize('key,bad',[('diameters','16 40'),('min_pitch_mm','99'),('search_limit','1.2'),
    ('biaxial_divisions','41'),('stirrup_mm','14'),('cover_mm','nan'),('aggregate_mm','0')])
def test_bad_options(key,bad):
    values={k:v for k,_,v in FIELDS}
    values.update(cover_mm='40',aggregate_mm='20')
    values[key]=bad
    with pytest.raises(ValueError):
        parse_options(values)


def test_edit_selected_beams(monkeypatch):
    root=tk.Tk()
    try:
        data={'beam_nm':{'V3':{'manual':{}}}}
        calls=[]
        def dialog():
            d=BeamDialog(root,['V1','V2','V3'],data,lambda:calls.append(1))
            root.update()
            return d
        d=dialog()
        d.listbox.selection_set(0,1)
        for k,v in dict(cover_mm='40,5',aggregate_mm='20',search_limit='12',biaxial_divisions='4').items():
            d.fields[k].set(v)
        d.double_layer.set(True)
        d.inner_tie.set(True)
        d.apply()
        opts=data['beam_nm']
        assert opts['V3']=={'manual':{}}
        assert opts['V1']==opts['V2'] and opts['V1']['auto'] is not opts['V2']['auto']
        assert opts['V1']['auto']['cover_mm']==40.5
        d=dialog()
        d.listbox.selection_set(0)
        d.load()
        assert d.double_layer.get() and opts['V1']['auto']['double_layer']
        assert d.inner_tie.get() and opts['V1']['auto']['inner_tie']
        assert d.fields['search_limit'].get()=='12'
        assert d.fields['biaxial_divisions'].get()=='4'
        monkeypatch.setattr('footingsec7.r03c_beam_gui.messagebox.askyesno',lambda *a,**kw:False)
        d.apply(True)
        assert data['beam_nm']==opts and calls==[1]
        monkeypatch.setattr('footingsec7.r03c_beam_gui.messagebox.askyesno',lambda *a,**kw:True)
        d.listbox.selection_set(0,'end')
        d.apply(True)
        assert 'beam_nm' not in data and calls==[1,1]
    finally:
        root.destroy()
