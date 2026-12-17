"""Local views of a coupled result. No solve, no fabricated local qualification."""
from html import escape
from pathlib import Path
from math import isfinite
from .beam_span_actions import beam_action_points
from .network_summary import maximum_downward_by_pad
from .cut_evidence import checked_rows
from .report_geometry import footer_html,pdf_footer

NOTE=('Resultados extraídos da análise conjunta, sem recálculo. As comparações locais '
      'não constituem aprovação independente; permanecem válidas as limitações, '
      'cobertura e verificações globais do modelo. Armaduras candidatas não são adotadas.')

def _names(result,config):
    names=[m['name'] for m in config.get('members',[])]+[b['name'] for b in config.get('beams',[]) if b.get('name')]+[u['name'] for u in result.union_audit]
    if len(set(names))!=len(names):raise ValueError('Nomes de elementos ambíguos; diferencie sapatas, vigas e uniões antes de exportar.')
    return names

def element_names(result,config):return _names(result,config)

def physical_cut_tables(result,name):
    """Signed extrema, with real case IDs; never imply local section resistance.

    Original members in a monolithic union may report their own cut planes,
    not independent reactions or capacities. Rejected cases remain in the
    combination table. Missing/non-evaluable cuts are not converted to zero.
    """
    from collections import defaultdict, Counter
    candidates={};unavailable=defaultdict(set)
    expected=Counter(c.kind for c in result.cases)
    full=result.mesh_audit.get('coverage',{}).get('expected_variant_ids',[])
    if full and all(isinstance(item,(tuple,list)) and len(item)==2 for item in full):expected=Counter(item[1] for item in full)
    manifest=result.mesh_audit.get('physical_cut_manifest')
    for c in result.cases:
        if c.status!='VERIFICAR':continue
        for v in checked_rows(c.horizontal_audit.get('physical_plate_cuts',[]),manifest):
            if name not in (v.get('member'),v.get('physical_element')):continue
            identity=(v.get('member'),v.get('physical_element'),v.get('id'),c.kind)
            if v.get('status')!='RESULTANTE — POR VERIFICAR' or not v.get('sides'):
                unavailable[(*identity,v.get('status','NÃO AVALIÁVEL'),(v.get('reason') or 'Sem resultantes disponíveis.')+(' '+v['cut_next_action'] if v.get('cut_next_action') else ''))].add(c.case);continue
            for side in v['sides']:
                k=(*identity,side.get('side'))
                values=(side.get('M_bottom_signed_kNm'),side.get('V_signed_kN'))
                if not all(isinstance(x,(int,float)) and not isinstance(x,bool) and isfinite(x) for x in values):
                    unavailable[(*identity,'NÃO AVALIÁVEL','Resultante não finita/ausente.')].add(c.case);continue
                entry=candidates.setdefault(k,{'cases':set(),'min':[None,None],'max':[None,None]})
                entry['cases'].add(c.case)
                for j,val in enumerate(values):
                    pair=(val,c.case)
                    if entry['min'][j] is None or val<entry['min'][j][0]:entry['min'][j]=pair
                    if entry['max'][j] is None or val>entry['max'][j][0]:entry['max'][j]=pair
    if manifest is not None:
        unresolved=[v for v in manifest.get('unresolved',[]) if name in (v.get('member'),v.get('physical_element'))]
        if unresolved:yield 'Cortes — definição pendente',['Origem','Placa física','Motivo','Ação necessária'],[[v.get('member'),v.get('physical_element'),v.get('cut_reason_title'),v.get('cut_next_action')] for v in unresolved]
    if candidates or unavailable:
        yield 'Âmbito dos cortes integrais',['Observação'],[['Resultantes integrais da placa física, não esforços de uma secção local. Extremos assinados por efeito, não concomitantes. Não constituem verificação EC2. A cobertura numérica não qualifica a resistência. O denominador corresponde às variantes previstas quando disponíveis, ou às tentadas no modelo.']]
    if candidates:
        rows=[]
        for (member,physical,cut,kind,side),entry in candidates.items():
            for i,(effect,unit) in enumerate((('M inferior assinado','kNm'),('V assinado','kN'))):
                mn,mc=entry['min'][i];mx,xc=entry['max'][i]
                rows.append([member,physical,cut,kind,side,effect+' ('+unit+')',mn,mc,mx,xc,f"{len(entry['cases'])}/{expected[kind]}"])
        yield 'Cortes integrais — extremos por plano e partição',['Origem','Placa física','Corte','Tipo','Partição','Efeito','Mínimo','Caso mín.','Máximo','Caso máx.','Casos avaliados / previstos'],rows
    if unavailable:
        yield 'Cortes integrais — não avaliáveis',['Origem','Placa física','Corte','Tipo','Estado','Motivo','Casos'],[[*key,', '.join(sorted(cases))] for key,cases in unavailable.items()]


def tables(result,config,name):
    if name not in _names(result,config):raise ValueError('Elemento não pertence ao modelo calculado: '+name)
    merged=next((u for u in result.union_audit if name in u.get('members',[]) and u['name']!=name),None)
    geometry=next((m for m in config.get('members',[]) if m['name']==name),None)
    beam=next((b for b in config.get('beams',[]) if b.get('name')==name),None)
    relevant=name if merged is None else None
    yield 'Estado e âmbito', ['Parâmetro','Valor'],[['Projeto',config.get('report_project_name') or '—'],['Elemento',name],['Modelo de origem',result.name],['Estado global',result.status],['Método',result.method],['Data do cálculo',result.calculated_at],['Limitação',NOTE],['União física',f"{merged['name']}: consultar relatório da união; não se repartem resistências nem reações." if merged else '—']]
    if config.get('report_materials'):
        m=config['report_materials'];yield 'Materiais',['Parâmetro','Valor'],[[label,m.get(k)] for k,label in [('fck','Resistência característica do betão (MPa)'),('fyk','Tensão característica de cedência do aço (MPa)'),('gamma_c','Coeficiente parcial do betão'),('gamma_s','Coeficiente parcial do aço'),('alpha_cc','Coeficiente αcc')]]
    if config.get('report_soil'):
        m=config['report_soil'];yield 'Terreno — dados do projetista',['Parâmetro','Valor'],[[label,m.get(k)] for k,label in [('sigma_adm_kpa','Pressão admissível (kPa)'),('sigma_adm_type','Base de pressão'),('q_rd_kpa','Resistência de cálculo declarada (kPa)'),('settlement_limit_mm','Limite de assentamento (mm)')]]
    if geometry:
        yield 'Geometria da sapata',['Parâmetro','Valor'],[[label,geometry.get(k)] for k,label in [('B','B (m)'),('L','L (m)'),('h','h (m)'),('x','X (m)'),('y','Y (m)'),('angle_deg','Rotação (°)'),('ks_kN_m3','Módulo de reação (kN/m³)')]]
    if beam:
        yield 'Geometria da viga',['Parâmetro','Valor'],[[label,beam.get(k)] for k,label in [('start','Fundação inicial'),('end','Fundação final'),('b','Largura (m)'),('h','Altura (m)')]]
    if result.mesh_audit.get('coverage'):
        cov=result.mesh_audit['coverage'];yield 'Cobertura global',['Parâmetro','Valor'],[[label,('Sim' if cov[k] else 'Não') if isinstance(cov[k],bool) else cov[k]] for k,label in [('expected_variants','Variantes previstas'),('attempted_variants','Variantes tentadas'),('accepted_variants','Variantes aceites numericamente'),('subset','Amostra de combinações'),('variant_identity_ok','Identidade das variantes válida')] if k in cov]
    if result.mesh_audit.get('concrete_overlap'):
        from .model_overlap import overlap_rows,OVERLAP_HEADERS
        audit=result.mesh_audit['concrete_overlap']
        rows=list(overlap_rows(audit,merged['name'] if merged else name))
        if rows:
            yield 'Sobreposição nominal de betão — ligações relevantes',OVERLAP_HEADERS,rows
            yield 'Âmbito da sobreposição',['Observação'],[[audit.get('scope','')],[audit.get('volume_reason','')]]
    if result.mesh_audit.get('qualification_gate'):
        yield 'Qualificação global',['Parâmetro','Valor'],list(result.mesh_audit['qualification_gate'].items())
    yield 'Combinações do modelo (inclui rejeições)',['Caso','Tipo','Estado','Motivo'],[[c.case,c.kind,c.status,c.reason] for c in result.cases]
    from .variant_coverage import INVENTORY_HEADERS,result_inventory
    inventory=result_inventory(result)
    yield 'Inventário de variantes — cobertura numérica',INVENTORY_HEADERS,inventory['rows']
    valid=not inventory['invalid']
    accepted=[c for c in result.cases if c.status=='VERIFICAR'] if valid and relevant else []
    if not valid:yield 'Bloqueio',['Observação'],[['Identidade de variantes inválida. Sem extração de resultados locais.']]
    if valid:
        yield from physical_cut_tables(result,name)
        # The nominal element retains its individual design even when physical
        # contact/reactions are available only for the monolithic union.
        from .individual_reports import summary_tables
        for title,headers,rows in summary_tables(result):
            if title.startswith(('Placas —','Reforços localizados','Vigas —')):
                own=[row for row in rows if row[0]==name]
                if own:yield title,headers,own
            elif title.startswith('Zonas comuns'):
                own=[row for row in rows if name in row[1].split(', ')]
                if own:yield title,headers,own
            elif title.startswith('Cobertura das zonas'):
                own=[row for row in rows if row[0]==name]
                if own:yield title,headers,own
    if not relevant:
        yield 'Advertências do conjunto',['Observação'],[[w] for w in result.warnings]
        return
    pad_rows=[];loads=[];checks=[];beam_rows=[];transfer=[];punch=[];cuts=[];interaction=[]
    for c in accepted:
        down=maximum_downward_by_pad(c)
        for p in c.pads:
            if p.name==name:pad_rows.append([c.case,c.kind,p.N_applied_kN,p.R_soil_kN,p.R_transfer_kN,p.q_max_kPa,p.settlement_mm,down.get(name),100*p.contact_fraction,p.status])
        for v in c.applied_loads:
            if v.get('pad')==name:loads.append([c.case,c.kind,v.get('source'),v.get('N_kN'),v.get('Mx_kNm'),v.get('My_kNm'),v.get('Hx_kN'),v.get('Hy_kN'),v.get('Mz_kNm')])
        for b in c.beam_actions:
            if b.get('name')==name:
                for actions,section in beam_action_points(b):beam_rows.append([c.case,c.kind,section,*actions])
            elif name in (b.get('start'),b.get('end')):
                # Local beam END resisting actions; never reinterpret as global pad force.
                end='A' if name==b.get('start') else 'B';a=b.get('end_'+end,[])
                if len(a)==6:transfer.append([c.case,c.kind,b.get('name'),end,*a])
        if c.kind=='ELU':
            for v in c.plate_sections:
                if v.get('pad')==name:cuts.append([c.case,v.get('id'),v.get('width_intersected_m'),v.get('Mnn_kNm'),v.get('Mnt_kNm'),v.get('Vn_kN'),v.get('Nnn_kN'),v.get('ec2_design_eligibility',v.get('status'))])
            for v in c.horizontal_audit.get('punching_details',[]):
                if v.get('element')!=name and v.get('physical_element')!=name:continue
                for k,desc in [('face','Face'),('governing','Perímetro condicionante')]:
                    q=v.get(k) or {}
                    if q and not q.get('mechanism_pending'):punch.append([c.case,v.get('node'),desc,q.get('a_m'),q.get('Vred_kN'),q.get('beta'),q.get('vEd_MPa'),q.get('vRd_MPa'),q.get('ratio'),q.get('vEd_general_MPa'),('POR VERIFICAR' if q.get('eligible') else 'NÃO QUALIFICADO')])
            for v in c.horizontal_audit.get('beam_interaction_reserve',[]):
                if v.get('element')==name:interaction.append([c.case,v.get('section'),v.get('concrete_screen'),v.get('stirrup_ratio'),v.get('max_shortage_mm2'),v.get('status')])
        v=c.horizontal_audit.get('els_pressure',{}).get(name)
        if v:checks.append([c.case,'Pressão ELS ('+str(v.get('basis'))+')',v.get('q_kPa'),v.get('limit_kPa'),'kPa',v.get('status'),v.get('source')])
        for key in ('geo_checks','ec2_candidate_checks'):
            for v in c.horizontal_audit.get(key,[]):
                if v.get('element')==name or name in str(v.get('element','')).split(' / '):
                    checks.append([c.case,str(v.get('check'))+(' [conjunto]' if v.get('element')!=name else ''),v.get('effect'),v.get('limit'),v.get('unit'),v.get('status'),v.get('reference')])
    if pad_rows:yield 'Resposta local — ações e contacto (kN, kPa, mm)',['Caso','Tipo','N aplicada','R solo','R transferida','q efetiva máx.','w ref.','w máx. desc.','Contacto %','Estado'],pad_rows
    if loads:yield 'Ações físicas aplicadas (kN, kNm)',['Caso','Tipo','Origem','N','Mx','My','Hx','Hy','Mz'],loads
    if beam_rows:yield 'Esforços concomitantes da viga (eixos locais, kN, kNm)',['Caso','Tipo','Secção','N','Vy','Vz','T','My','Mz'],beam_rows
    if transfer:yield 'Extremos das vigas ligadas — esforços resistentes locais (kN, kNm)',['Caso','Tipo','Viga','Extremo','N','Vy','Vz','T','My','Mz'],transfer
    if cuts:yield 'Cortes da placa — triagem numérica (não qualificados)',['Caso','Corte','Largura (m)','Mnn (kNm)','Mnt (kNm)','Vn (kN)','Nnn (kN)','Estado'],cuts
    if punch:yield 'Punçoamento — comparações parciais EC2 §6.4',['Caso','Nó','Perímetro','a (m)','Vred (kN)','β','vEd (MPa)','vRd (MPa)','Utilização','vEd geral (MPa)','Estado'],punch
    if interaction:yield 'Interação e reserva de aço — triagem da viga',['Caso','Secção','Triagem betão','Util. estribos','Défice máx. (mm²)','Estado'],interaction
    yield 'Verificações registadas (locais e de grupo identificadas)',['Caso','Verificação','Atuante','Limite','Unidade','Estado','Referência / origem'],checks or [['—','Sem evidência específica',None,None,'—','POR VERIFICAR','Consultar conjunto']]
    from .report_network_presentation import reinforcement_rows,REBAR_HEADERS
    rows=[row for row in reinforcement_rows(result,config) if row[0]==name] if valid else []
    yield 'Armaduras — propostas, não adotadas',REBAR_HEADERS,rows
    if valid:
        from .review_overview import CANDIDATE_HEADERS,candidate_search_rows
        search=[v for v in candidate_search_rows(result) if v[0]==name]
        if search:yield 'Pesquisa de armaduras — estado por secção',CANDIDATE_HEADERS,search
        design=[v for v in result.design_screen if v.get('element')==name and v.get('MEd') is not None]
        if design:yield 'Flexão e fendilhação — candidatos',['Zona','Caso ELU','MEd (kNm ou kNm/m)','Caso ELS QP','wk (mm)','Limite (mm)','Util. triagem','Estado'],[[v.get('section'),v.get('MEd_case'),v.get('MEd'),v.get('QP_case'),v.get('wk_mm'),v.get('wk_limit_mm'),v.get('screen_utilization'),v.get('status')] for v in design]
        diagnostic=[v for v in design if v.get('rebar_search_code')]
        if diagnostic:yield 'Pesquisa de armaduras — limites da triagem de flexão',['Zona','MEd (kNm/m)','MRd máx. triagem (kNm/m)','Pares sem momento','Pares ELU X exterior','Pares ELU Y exterior (diagnóstico)','Motivo / âmbito'],[[v.get('section'),v.get('MEd'),v.get('rebar_screen_MRd_max_kNm_m'),v.get('rebar_screen_geometric_pairs'),v.get('rebar_screen_flexural_pairs'),v.get('rebar_screen_reverse_order_pairs'),v.get('reason','')+' '+v.get('rebar_screen_scope','')] for v in diagnostic]
        peaks=[v for v in diagnostic if v.get('rebar_peak_P99_kNm_m') is not None]
        if peaks:yield 'Concentração de momentos — diagnóstico sem redução',['Zona','Caso','Máx. (kNm/m)','P95 (kNm/m)','P99 (kNm/m)','Área elemento máx. (m²)','Área acima do limite da triagem (%)','Âmbito'],[[v.get('section'),v.get('MEd_case'),v.get('rebar_peak_max_kNm_m'),v.get('rebar_peak_P95_kNm_m'),v.get('rebar_peak_P99_kNm_m'),v.get('rebar_peak_area_m2'),100*v['rebar_peak_fraction_above_screen'] if v.get('rebar_peak_fraction_above_screen') is not None else None,v.get('rebar_peak_scope')] for v in peaks]
        from .peak_mechanics import tables as peak_tables
        yield from peak_tables(result,name)
        from .peak_joint_evidence import tables as joint_tables
        yield from joint_tables(result,name)
    yield 'Advertências do conjunto',['Observação'],[[w] for w in result.warnings]

def _str(v):
    if v is None:return '—'
    if isinstance(v,float):return f'{v:.5g}' if isfinite(v) else '—'
    return str(v)

def export_element(result,path,config,name,fmt):
    content=list(tables(result,config,name));path=Path(path)
    title='Memória de cálculo — '+name
    from .report_network_presentation import plan_drawing
    if fmt=='html':
        html=['<!doctype html><html lang="pt"><meta charset="utf-8"><style>body{font:14px Arial;margin:32px;color:#24374a}table{border-collapse:collapse;width:100%;margin-bottom:20px}td,th{border:1px solid #d5dce2;padding:6px;text-align:left}th{background:#e5edf2}h2{font-size:17px}</style><h1>'+escape(title)+'</h1>']
        drawing=plan_drawing(config,result,highlight=name)
        if drawing:
            from reportlab.graphics import renderSVG
            svg=renderSVG.drawToString(drawing);html.append('<p>Implantação do conjunto de origem</p>'+svg[svg.index('<svg'):])
        for label,headers,rows in content:
            html.append('<h2>'+escape(label)+'</h2><table><tr>'+''.join('<th>'+escape(h)+'</th>' for h in headers)+'</tr>')
            for row in rows:html.append('<tr>'+''.join('<td>'+escape(_str(v))+'</td>' for v in row)+'</tr>')
            html.append('</table>')
        path.write_text(''.join(html)+footer_html(result)+'</html>',encoding='utf-8')
    elif fmt=='xlsx':
        from openpyxl import Workbook
        from openpyxl.cell import WriteOnlyCell
        from openpyxl.styles import Font, PatternFill
        wb=Workbook(write_only=True)
        for i,(label,headers,rows) in enumerate(content,1):
            ws=wb.create_sheet(f'{i:02d} {label}'[:31].replace('/','-').replace('[','(').replace(']',')').replace(':','-'));ws.freeze_panes='A2'
            cells=[]
            for h in headers:
                c=WriteOnlyCell(ws,value=h);c.font=Font(bold=True);c.fill=PatternFill('solid',fgColor='E5EDF2');cells.append(c)
            ws.append(cells)
            for row in rows:
                cells=[]
                for v in row:
                    val=v if isinstance(v,(int,float)) and not isinstance(v,bool) and isfinite(v) else _str(v)
                    c=WriteOnlyCell(ws,value=val)
                    if isinstance(val,str):c.data_type='s'
                    cells.append(c)
                ws.append(cells)
        wb.save(path)
    elif fmt=='pdf':
        from reportlab.lib import colors
        from reportlab.lib.pagesizes import A4,landscape
        from reportlab.lib.styles import getSampleStyleSheet,ParagraphStyle
        from reportlab.platypus import SimpleDocTemplate,Paragraph,Spacer,LongTable,TableStyle
        styles=getSampleStyleSheet();normal=ParagraphStyle('Cell',fontName='Courier',fontSize=8,leading=10,wordWrap='CJK');head=ParagraphStyle('Head',parent=normal,fontName='Courier-Bold')
        doc=SimpleDocTemplate(str(path),pagesize=landscape(A4),leftMargin=32,rightMargin=32,topMargin=30,bottomMargin=34,title=title)
        story=[Paragraph(escape(title),styles['Title'])];drawing=plan_drawing(config,result,highlight=name)
        if drawing:story.extend([Paragraph('Implantação do conjunto de origem',styles['Heading2']),drawing])
        for label,headers,rows in content:
            story.append(Paragraph(escape(label),styles['Heading2']))
            if not rows:story.append(Paragraph('Sem dados.',normal));continue
            data=[[Paragraph(escape(_str(v)),head) for v in headers]]+[[Paragraph(escape(_str(v)),normal) for v in row] for row in rows]
            widths=[doc.width/len(headers)]*len(headers)
            if len(headers)==2:widths=[doc.width*.26,doc.width*.74]
            elif len(headers)==4:widths=[doc.width*.12,doc.width*.12,doc.width*.15,doc.width*.61]
            t=LongTable(data,colWidths=widths,repeatRows=1,splitByRow=1,splitInRow=1);t.setStyle(TableStyle([('BACKGROUND',(0,0),(-1,0),colors.HexColor('#e5edf2')),('GRID',(0,0),(-1,-1),.25,colors.lightgrey),('VALIGN',(0,0),(-1,-1),'TOP')]))
            story.extend([t,Spacer(1,8)])
        def footer(canvas,doc):pdf_footer(canvas,result,32,doc.pagesize[0]-32,16)
        doc.build(story,onFirstPage=footer,onLaterPages=footer)
    else:raise ValueError('Formato desconhecido: '+fmt)
