from pathlib import Path
from threading import Event
from dataclasses import asdict
import pytest
from footingsec7.ui_workflow import visible_rows,row_counts,atomic_export,ExportCancelled
from footingsec7.foundation_network import NetworkResult,NetworkCaseResult,NetworkPadResult,NetworkPad
from footingsec7.report_network_presentation import coverage_rows,summary_tables,plan_drawing


def records():
    return [(f'id{i}','Conjunto B',dict(name=n,type='Sapata',state=s,q=q,w=None,M=None,V=None,T=None,detail='Pressão ELS')) for i,(n,s,q) in enumerate([('S10','VERIFICAR',20.),('S2','NÃO OK',100.),('S1','BLOQUEADO',None),('S3','OK',5.)])]


def test_filter_accent_and_scope():
    r=records();assert len(visible_rows(r,'pressao conjunto b'))==4
    assert [x[2]['name'] for x in visible_rows(r,state='NÃO OK')]==['S2']
    assert row_counts(r)=={'NÃO OK':1,'BLOQUEADO':1,'VERIFICAR':1,'OK':1}
    assert len(r)==4

@pytest.mark.parametrize('column,descending,expected',[('name',False,['S1','S2','S3','S10']),('q',False,['S3','S10','S2','S1']),('q',True,['S2','S10','S3','S1'])])
def test_sort_numeric_natural_missing(column,descending,expected):
    assert [x[2]['name'] for x in visible_rows(records(),column=column,descending=descending)]==expected


def test_atomic_failure_and_cancel_preserve_old(tmp_path):
    target=tmp_path/'report.pdf';target.write_bytes(b'old')
    def fail(data,path):Path(path).write_bytes(b'partial');raise RuntimeError('failure')
    with pytest.raises(RuntimeError):atomic_export(fail,None,target)
    assert target.read_bytes()==b'old' and list(tmp_path.iterdir())==[target]
    event=Event()
    def cancel(data,path):Path(path).write_bytes(b'new');event.set()
    with pytest.raises(ExportCancelled):atomic_export(cancel,None,target,event)
    assert target.read_bytes()==b'old' and list(tmp_path.iterdir())==[target]
    with pytest.raises(ExportCancelled):atomic_export(lambda *_:pytest.fail('called'),None,target,event)
    atomic_export(lambda data,path:Path(path).write_bytes(data),b'new',target)
    assert target.read_bytes()==b'new' and list(tmp_path.iterdir())==[target]


def test_atomic_empty_rejected(tmp_path):
    target=tmp_path/'empty.html'
    with pytest.raises(IOError):atomic_export(lambda *_:None,None,target)
    assert not list(tmp_path.iterdir())


def sample():
    pad=NetworkPadResult('S1',100,100,0,410.,1.,-10.,0.,0.,'VERIFICAR')
    return NetworkResult('Demonstração',[
        NetworkCaseResult('302','ELS_QP','VERIFICAR','Equilíbrio numérico',pads=[pad],horizontal_audit={'els_pressure':{'S1':dict(basis='gross',q_kPa=410.,limit_kPa=400.,ratio=1.025,status='NÃO OK')}}),
        NetworkCaseResult('101','ELU','BLOQUEADO','Sem evidência'),
        NetworkCaseResult('102','ELU','NÃO OK','Rejeitado'),
        NetworkCaseResult('103','ELU','VERIFICAR','Sem resposta')],status='BLOQUEADO',warnings=['Não aprovar sem qualificação.'],mesh_audit={})


def test_summary_keeps_blocked_and_service_failure():
    r=sample();assert coverage_rows(r)==[['ELS_QP',1,1,0,0,0],['ELU',3,0,1,1,1]]
    tables={title:rows for title,_,rows in summary_tables(r)}
    assert tables['Pressões ELS — comparação σadm'][0][-1]=='NÃO OK'
    assert len(tables['Combinações — estado e diagnóstico'])==4
    assert 'não certificado' in tables['Nota normativa'][0][0]


def test_reports(tmp_path):
    from footingsec7.network_export import export_html,export_pdf,export_xlsx
    from openpyxl import load_workbook
    r=sample();config={'members':[asdict(NetworkPad('S1',0.,0.,1.3,1.3,15000)),asdict(NetworkPad('S2',3.,.5,1.3,1.3,15000,angle_deg=15))]}
    export_html(r,tmp_path/'full.html',config);text=(tmp_path/'full.html').read_text(encoding="utf-8")
    assert 'id="auditoria"' in text and '<svg' in text and 'Sem evidência' in text and 'Referências normativas' in text
    for profile in ('integral','sintese'):
        f=tmp_path/(profile+'.pdf');export_pdf(r,f,config,profile=profile);assert f.read_bytes().startswith(b'%PDF')
    with pytest.raises(ValueError):export_pdf(r,tmp_path/'x.pdf',profile='unknown')
    export_xlsx(r,tmp_path/'full.xlsx',config);wb=load_workbook(tmp_path/'full.xlsx')
    assert 'Referencias' in wb.sheetnames and 'Cobertura_visivel' in wb.sheetnames
    assert wb['Cobertura_visivel'].auto_filter.ref=='A1:F3'
    assert wb['Cobertura_visivel'].freeze_panes=='A2';wb.close()
    assert plan_drawing(None) is None and plan_drawing({'members':[{}]}) is None


def test_gui_filter_selection_and_export(tmp_path,monkeypatch):
    import tkinter as tk
    import time
    from footingsec7.gui import FootingsEC7GUI,messagebox
    root=tk.Tk();root.withdraw();errors=[]
    monkeypatch.setattr(messagebox,'showerror',lambda *a,**kw:errors.append(str(a[1])))
    try:
        ui=FootingsEC7GUI(root)
        ui._whole_results={'blocked':dict(entry=None,members=['S2','S10'],result=None,error='Sem resposta')}
        ui._refresh_project_result_rows();tree=ui.project_results_tree
        assert [tree.item(i,'values')[0] for i in tree.get_children()]==['S2','S10']
        tree.selection_set(tree.get_children()[0]);ui._sort_project_results('name');assert tree.item(tree.selection()[0],'values')[0]=='S2'
        ui.project_search.set('S10');assert len(tree.get_children())==1
        ui.project_state_filter.set('OK');assert not tree.get_children()
        ui._reset_project_filters();assert len(tree.get_children())==2
        ui._show_network_result(sample());ui.network_case_search.set('102');assert ui.network_case_tree.get_children()==('2',)
        target=tmp_path/'out.html';ui._start_single_report_export(lambda data,path:Path(path).write_text(data),'valid',target)
        deadline=time.monotonic()+5
        while ui._export_worker is not None and time.monotonic()<deadline:root.update();time.sleep(.02)
        assert ui._export_worker is None and target.read_text(encoding="utf-8")=='valid' and not errors
    finally:root.destroy()


def test_project_export_session_only_and_skip_html(tmp_path,monkeypatch):
    from test_session_gui_2329 import project
    from footingsec7.project_calculation import calculate_job
    from footingsec7.project_export import export_scope,export_calculated_project_zip,record_calculation,foundation_input_fingerprint
    from footingsec7 import project_export
    from zipfile import ZipFile
    p=project();a,b=p.foundation_registry
    r=calculate_job(p,a)
    record_calculation(p,a,r.overall_status,'individual');record_calculation(p,b,'VERIFICAR','individual')
    cache={a['name']:(foundation_input_fingerprint(p,a),r)}
    scope=export_scope(p,cache,session_only=True)
    assert scope[0]['reuse'] and scope[1]['eligibility'].startswith('OMITIDA')
    def not_called(*a,**k):pytest.fail('Recalculation or unselected HTML called')
    monkeypatch.setattr(project_export,'calculate_project',not_called)
    monkeypatch.setattr(project_export,'result_to_html',not_called)
    path=tmp_path/'project.zip'
    rows=export_calculated_project_zip(p,path,cached_results=cache,session_only=True,include_pdf=False,include_html=False,include_xlsx=False)
    assert len(rows)==2 and rows[0]['report'] and not rows[1]['report']
    with ZipFile(path) as z:
        names=z.namelist();assert sum(n.endswith('Dados_Internos.json.gz') for n in names)==1
        assert not any(n.startswith('Fundacoes/') and n.endswith('.html') for n in names)
        assert 'Só resultados atuais da sessão' in z.read('00_RESUMO_PROJETO.html').decode()
    stale={a['name']:('wrong',r)}
    assert not any(x['reuse'] for x in export_scope(p,stale,session_only=True))
    from footingsec7.data import CalculationError
    with pytest.raises(CalculationError):export_calculated_project_zip(p,path,cached_results=stale,session_only=True)


def test_gui_unified_blocked_filter(monkeypatch):
    import tkinter as tk
    from footingsec7.gui import FootingsEC7GUI
    root=tk.Tk();root.withdraw()
    try:
        ui=FootingsEC7GUI(root);ui._set_unified_results(sample(),'network')
        rows=[ui.unified_tree.item(i,'values') for i in ui.unified_tree.get_children()]
        assert any(row[0]=='BLOQUEADO' for row in rows)
        ui.unified_filter.set('BLOQUEADO');ui._refresh_unified_tree()
        assert len(ui.unified_tree.get_children())==1
        ui.unified_search.set('evidencia');assert len(ui.unified_tree.get_children())==1
        ui.unified_search.set('inexistente');assert not ui.unified_tree.get_children()
    finally:root.destroy()


def test_beam_sketch_uses_recovered_endpoints_only():
    from reportlab.graphics.shapes import Polygon,String
    r=sample();cfg={'members':[asdict(NetworkPad('S1',0,0,1.3,1.3,15000)),asdict(NetworkPad('S2',3,.5,1.3,1.3,15000))],'beams':[{'name':'AB','b':.4,'start':'S1','end':'S2'}]}
    assert sum(isinstance(x,Polygon) for x in plan_drawing(cfg,r).contents)==2
    r.cases[0].beam_actions=[{'name':'AB','global_A':[.1,.2],'global_B':[3.1,.6]}]
    assert sum(isinstance(x,Polygon) for x in plan_drawing(cfg,r).contents)==3
    r.cases[-1].beam_actions=[{'name':'AB','global_A':[.2,.2],'global_B':[3.1,.6]}]
    assert sum(isinstance(x,Polygon) for x in plan_drawing(cfg,r).contents)==2
