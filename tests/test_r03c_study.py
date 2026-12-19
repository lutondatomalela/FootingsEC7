import json
from pathlib import Path
import pytest
from openpyxl import load_workbook
from footingsec7.r03c_study import write_outputs,run_study,SCOPE


def test_summary_exports(tmp_path):
    p={'pressure_CAR_kPa':{'value':350},'pressure_ELU_kPa':{'value':500},'settlement_QP_mm':{'value':15}}
    q=dict(excavation_m3=4,blinding_m3=.2,concrete_m3=3,formwork_m2=6)
    data=dict(project_name='Synthetic <test>',author='LT',scope=SCOPE,design_eligible=False,summary=dict(pads={'A':p},beams={}),regions={'A':dict(parent='A',h_m=.6,area_m2=4,status='not_assessed_missing_cage')},quantities={k:q for k in ('pad','beam','total')},local={},pending=['regiões D'])
    dest=tmp_path/'out';write_outputs(data,dest)
    assert json.loads((dest/'R03C_resultados.json').read_text(encoding='utf-8'))['design_eligible'] is False
    h=(dest/'R03C_sintese.html').read_text(encoding='utf-8');assert 'Synthetic &lt;test&gt;' in h and 'github.com/lutondatomalela/FootingsEC7"' in h and '-Internal' not in h
    wb=load_workbook(dest/'R03C_resultados.xlsx',read_only=True);assert 'Quantidades' in wb.sheetnames;assert list(wb['Fundações'].values)[1]==('A',350,500,15);wb.close()
    with pytest.raises(FileExistsError):write_outputs(data,dest)


def synthetic_study():
    g=dict(B=2,L=2,h=.6,column_offset_x=0,column_offset_y=0);rows=[dict(node='1',case=c,active=True,FX=0,FY=0,FZ=N,MX=0,MY=0,MZ=0) for c,N in [('a',300),('c',200),('q',150)]]
    p=dict(project_name='Synthetic R03C',author='LT',foundation_registry=[dict(kind='isolated',name='P',nodes=['1'],geometry=g)],node_coordinates={'1':dict(x=0,y=0)},action_reference_policy='footing_top',reaction_table=dict(rows=rows,ec7_mode='all_both',fz_compression_sign='positive',invert_transverse_and_moments=True,sls_cases='c',sls_frequent_cases='',sls_quasi_permanent_cases='q'),geometry=dict(gamma_concrete=25,gamma_backfill=18,D=1),independent_mef_settings=dict(kt_kN_m3=10000,mu=.5))
    settings=dict(standalone_properties=dict(Ecm_MPa=33000,nu=.2,ks_kN_m3=16000),mesh_sets={'m':[dict(names=['P'],step=.3,single_divisions=8)]},elu_selection='a',fill_thickness_cap_m=.6,material=dict(fcd=20,fyd=500/1.15,E=33000,Es=200000,fct=2.9),fck=30,fyk=500,limits=dict(sigma_c_C=18,sigma_c_QP=13.5,sigma_s_C=400,wk_QP=.4),ground_limits=dict(pressure_CAR_kPa=400,pressure_ELU_kPa=600,settlement_QP_mm=25),grade_above_top_m=.4,design={'P':dict(uniform_catalogue=dict(cover_mm=50,diameters=[16],spacings=[125]),asw_by_direction={'X':0,'Y':0})},load_patches_wkt={'P':['POLYGON ((-0.2 -0.2,0.2 -0.2,0.2 0.2,-0.2 0.2,-0.2 -0.2))']})
    return p,settings


def test_study_real_engine(tmp_path):
    pytest.importorskip('openseespy.opensees')
    p,s=synthetic_study();data=run_study(p,s)
    assert not data['design_eligible'] and not data['da1_qualified'];assert data['quantities']['total']['concrete_m3']==pytest.approx(2.4)
    assert data['summary']['pads']['P']['pressure_CAR_kPa']['value']>0 and data['regions']['P']['status']=='screening_only'
    write_outputs(data,tmp_path/'results')
    pdf=tmp_path/'results'/'R03C_memoria_estudo.pdf'
    assert pdf.read_bytes().startswith(b'%PDF') and pdf.stat().st_size>10000
    assert data['visuals']['mesh_label']=='m'
    assert 'Desvio (µm)' in (tmp_path/'results'/'R03C_sintese.html').read_text(encoding='utf-8')
    wb=load_workbook(tmp_path/'results'/'R03C_resultados.xlsx',read_only=True)
    rows=list(wb['Verificações'].values)[1:]
    wb.close()
    assert len(rows)==20
    for row in rows:
        assert row[14]==pytest.approx(row[19]+row[20])
        assert row[18]==pytest.approx(row[12]*1e6)
        assert row[16]<row[17]
    assert len(data['regions']['P']['governing_by_mesh']['m']['detail']['two_sided_cuts'])==20
    assert not data['regions']['P']['governing_by_mesh']['m']['detail']['rejected_cuts']


def test_map_values_and_missing_class():
    import numpy as np
    from types import SimpleNamespace
    from shapely.geometry import box
    from footingsec7.r03c_memo import prepare_visuals
    plan=SimpleNamespace(pads={'A':dict(x=0,y=0,B=2,L=2,h=.6,angle_deg=0,ks_kN_m3=16000)},beams=[])
    u=np.zeros((3,4,6));u[0,:,2]=[-.001,-.002,0,.001];u[1,:,2]=-.003;u[2,:,2]=-.004
    mesh=SimpleNamespace(xy=np.array([[-1,-1],[1,-1],[1,1],[-1,1]]),origin=np.array([0,0]),faces=np.array([[0,1,2],[0,2,3]]))
    comp=dict(names=['A'],analysis=dict(mesh=mesh,variants=[dict(kind=k) for k in ('ELS_C','ELU','ELS_QP')],u=u,contact_parameters=dict(kz=16000)))
    analyses={'m':dict(components=[comp])};reg={'A':SimpleNamespace(polygon=box(-1,-1,1,1))}
    v=prepare_visuals(plan,analyses,reg,{})
    assert v['parts'][0]['fields']['pressure_CAR_kPa']==pytest.approx([32,16])
    assert v['parts'][0]['fields']['pressure_ELU_kPa']==pytest.approx([48,48])
    assert v['parts'][0]['fields']['settlement_QP_mm']==pytest.approx([4,4])
    comp['analysis']['variants'][2]['kind']='ELS_F'
    with pytest.raises(ValueError,match='Missing map load class'):
        prepare_visuals(plan,analyses,reg,{})


def test_export_styles_and_literal_strings(tmp_path):
    from footingsec7.r03c_study import _write_xlsx,_write_html
    ts={'A & B':[['Nome','Valor'],['=1+2',1.25],['<teste>',3]]}
    _write_xlsx(ts,tmp_path)
    _write_html(dict(project_name='A',author='B',scope='C'),ts,tmp_path)
    text=(tmp_path/'R03C_sintese.html').read_text(encoding='utf-8')
    assert 'A &amp; B' in text and '&lt;teste&gt;' in text and '1.250' in text
    wb=load_workbook(tmp_path/'R03C_resultados.xlsx')
    ws=wb.active
    assert ws.freeze_panes=='A2' and ws.auto_filter.ref=='A1:B3'
    assert ws['A1'].font.bold and not ws['A2'].font.bold
    assert ws['A2'].data_type=='s' and ws['A2'].value=='=1+2'
    assert ws['B2'].number_format=='0.000' and ws['B3'].number_format=='General'
    wb.close()


def test_shared_nodes_keep_map_vertex_order():
    from footingsec7.r03c_memo import _drawing
    from reportlab.graphics.shapes import Polygon
    wkt='POLYGON ((0 0, 2 0, 2 1, 0 1, 0 0))'
    part=dict(xy=[[0,0],[2,0],[2,1],[0,1]],faces=[[0,1,2],[0,2,3]],fields={'q':[1,2]})
    vis=dict(pads={'A':dict(polygon_wkt=wkt)},beams={},regions={},patches={},parts=[part])
    drawing=_drawing(vis,key='q',width=246,height=165)
    shapes=[s for s in drawing.contents if isinstance(s,Polygon)]
    assert shapes[0].points==[23,38,223,38,223,138]
    assert shapes[1].points==[23,38,223,138,23,138]
    assert shapes[0].fillColor!=shapes[1].fillColor
