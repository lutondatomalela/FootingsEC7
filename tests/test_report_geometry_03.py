from types import SimpleNamespace
from footingsec7.foundation_network import NetworkResult
from footingsec7.report_network_presentation import display_name,report_config,reinforcement_rows,plan_drawing,condensed_pdf_tables
from reportlab.graphics.shapes import Polygon,Circle

def test_catalogue_token_not_title():
    assert display_name('Conjunto A (3 sapatas) [abcdef1234]')==('Conjunto A (3 sapatas)','abcdef1234')
    assert display_name('Rede A')==('Rede A','')

def test_registered_column_not_inferred_from_load():
    cfg={'members':[dict(name='S1',x=0,y=0,B=1.3,L=1.3,h=.5)],'beams':[]}
    project=SimpleNamespace(node_coordinates={'1':dict(x=0.1,y=.2)},foundation_registry=[dict(name='S1',kind='isolated',nodes=['1'],geometry=dict(bx=.3,ly=.3,column_shape='circular'))])
    c=report_config(cfg,project)
    assert len(c['report_supports']['pillars'])==1 and 'report_supports' not in cfg
    assert any(isinstance(v,Circle) for v in plan_drawing(c).contents)

def test_candidate_not_adopted():
    r=NetworkResult('Rede',[],design_screen=[dict(element='S1',section='x — ambas as faces',bars='Ø16//150 mm',As_required=1000,As_provided=1340,status='POR VERIFICAR',complete=False)])
    rows=reinforcement_rows(r,{'members':[{'name':'S1'},{'name':'S2'}]})
    assert rows[0][-1]=='Não adotada' and 'cobertura incompleta' in rows[0][-2]
    assert rows[1][-1]=='Não definida'
