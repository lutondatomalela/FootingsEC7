from dataclasses import asdict
import pytest
from footingsec7.data import ProjectData,Geometry,ReactionRow,ReactionTableConfig,Soil
from footingsec7.project_export import record_calculation
from footingsec7.session_results import cache_job,prune_results
from footingsec7.report_language import table_for_reading,value,label


def project():
    g=Geometry(B=2.,L=2.,h=.5,D=1.)
    p=ProjectData(geometry=g,foundation_name='S1',node_coordinates={'1':dict(x=0.,y=0.,z=0.),'2':dict(x=5.,y=0.,z=0.)},
        reaction_table=ReactionTableConfig(rows=[ReactionRow(n,c,FZ=-f) for n in ('1','2') for c,f in [('101',300.),('302',220.)]], selected_node='1',sls_quasi_permanent_cases='302',sls_cases=''),
        foundation_registry=[dict(name='S'+n,kind='isolated',nodes=[n],geometry=asdict(g)) for n in ('1','2')],node_foundation_names={'1':'S1','2':'S2'},layers=[],soil=Soil(geotechnical_input_mode='limit',sigma_adm_kpa=400.))
    return p


def test_scope_and_global_invalidation():
    p=project();a,b=p.foundation_registry
    for e in (a,b):record_calculation(p,e,'VERIFICAR','individual')
    cache={e['name']:cache_job(p,e,object()) for e in (a,b)}
    assert prune_results(p,cache)==cache
    a['geometry']['B']=2.2
    kept=prune_results(p,cache,affected=['S1'])
    assert set(kept)=={'S2'} and kept['S2'] is cache['S2']
    assert 'calculation' not in a and 'calculation' in b
    p.materials.fck=35
    assert prune_results(p,kept)=={} and 'calculation' not in b


def test_report_human_labels_and_signed_vectors():
    headers,rows=table_for_reading(['member','local_6d','width_complete'],[['S1',[1,-2,3,-4,5,6],True]])
    assert headers==['Fundação de origem','Resultantes locais (kN / kNm)','Largura completa']
    assert 'Fy: -2' in rows[0][1] and 'Mx: -4' in rows[0][1] and rows[0][2]=='Sim'
    assert '[' not in rows[0][1] and '_' not in headers[0]
    assert value({'variant_identity_ok':True,'missing':['101','102']})=='Identidade das variantes confirmada: Sim\nEm falta: 101 · 102'
    assert 'Resistência característica' in label('fck')


def test_gui_two_individual_results_then_edit(monkeypatch):
    import tkinter as tk
    from footingsec7.gui import FootingsEC7GUI, messagebox
    root=tk.Tk();root.withdraw();errors=[]
    monkeypatch.setattr(messagebox,'showerror',lambda *a,**kw:errors.append(str(a[1])))
    monkeypatch.setattr(messagebox,'showwarning',lambda *a,**kw:errors.append(str(a[1])))
    monkeypatch.setattr(messagebox,'showinfo',lambda *a,**kw:None)
    try:
        ui=FootingsEC7GUI(root);ui.load_project_to_gui(project())
        for name in ('S1','S2'):
            ui._site_load_registered(entry=next(e for e in ui.foundation_registry if e['name']==name))
            ui.calculate()
        assert not errors,errors
        assert set(ui._whole_results)=={'S1','S2'}
        old=ui._whole_results['S2']['result']
        ui._site_load_registered(entry=next(e for e in ui.foundation_registry if e['name']=='S1'))
        assert ui.confirm_geometry_materials_gui() is True
        assert set(ui._whole_results)=={'S1','S2'},errors
        ui.vars['geo.B'].set('2.20')
        assert ui.confirm_geometry_materials_gui() is True
        assert set(ui._whole_results)=={'S2'} and ui._whole_results['S2']['result'] is old
        assert 'calculation' in next(e for e in ui.foundation_registry if e['name']=='S2')
        assert len(ui.project_results_tree.get_children())==1
        ui.vars['mat.fck'].set('35')
        assert ui.confirm_geometry_materials_gui() is True and not ui._whole_results
        assert not any(e.get('calculation') for e in ui.foundation_registry)
        assert ui.run_button.cget('text')=='Calcular seleção' and ui.run_project_button.cget('text')=='Calcular projeto'
        assert not errors,errors
    finally:root.destroy()


def test_plan_layer_order():
    import tkinter as tk
    from footingsec7.site_plan_geometry import order_plan_layers
    root=tk.Tk();root.withdraw()
    try:
        c=tk.Canvas(root);ids={t:c.create_rectangle(1,1,30,30,tags=(t,)) for t in ('column-footprint','wall-footprint','foundation-outline','network-beam-footprint','network-beam-axis')}
        order_plan_layers(c);order=list(c.find_all())
        assert order.index(ids['network-beam-footprint'])<order.index(ids['foundation-outline'])<order.index(ids['wall-footprint'])<order.index(ids['column-footprint'])
        assert order.index(ids['network-beam-axis'])<order.index(ids['foundation-outline'])
    finally:root.destroy()
