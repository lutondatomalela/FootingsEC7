"""Exportação integral de fundações já calculadas num projeto FootingsEC7.

O cadastro persiste geometrias e o estado histórico do cálculo, mas não todo o
resultado numérico. Assim, esta operação REEXECUTA explicitamente o motor com os
inputs atuais (sem redimensionar). Nunca representa resultados antigos como
inalterados. Fundações apenas definidas ou com fingerprint divergente são excluídas.
"""
from __future__ import annotations

from dataclasses import asdict
import numpy as np
from datetime import datetime
from pathlib import Path
import csv
import gzip
import hashlib
import html
import io
import json
import os
import re
import tempfile
import threading
import zipfile
from typing import Any, Callable, Dict, List, Optional

from .data import APP_NAME, VERSION, CalculationError, Geometry, ProjectData, validate_foundation_registry
from .batch import node_project_from_batch, _batch_fast_node_xlsx
from .calc import calculate_project
from .reports import fmt, _json_ready, result_to_html, export_pdf
from . import extended
from .strap import StrapModel, calculate_strap, strap_result_to_html


def _excel_safe(value: Any) -> Any:
    """Evita executar fórmulas inseridas em identificadores introduzidos pelo utilizador."""
    if isinstance(value,str) and value.lstrip().startswith(('=', '+', '-', '@')):
        return "'"+value
    return value


def _json_fallback(value: Any) -> Any:
    if isinstance(value,np.ndarray):return value.tolist()
    if isinstance(value,np.generic):return value.item()
    if isinstance(value,Path):return str(value)
    if hasattr(value,'__dataclass_fields__'):return asdict(value)
    raise TypeError(f'Não é possível serializar: {type(value).__name__}')


def _safe_name(name: str) -> str:
    return (re.sub(r'[^A-Za-z0-9_-]+', '_', str(name)).strip('_')[:55] or 'Fundacao')


class _FingerprintContext:
    """Índices read-only: evita serializar o projeto inteiro por fundação.

    A construção tem custo linear no arquivo importado; cada assinatura só
    consulta os nós da fundação e as suas fontes físicas associadas.
    O contexto pertence a UMA avaliação: não fica em cache entre revisões.
    """

    def __init__(self, project: ProjectData):
        self.reactions: dict[str, list[dict]] = {}
        for row in project.reaction_table.rows:
            self.reactions.setdefault(str(row.node), []).append(asdict(row))
        self.linear: dict[str, list[dict]] = {}
        for row in (project.linear_actions.get('rows', []) or []):
            if isinstance(row, dict):
                self.linear.setdefault(str(row.get('node', '')), []).append(row)


def foundation_input_fingerprint(project: ProjectData, entry: Dict[str, Any],
                                 *, _context: _FingerprintContext | None = None) -> str:
    """Assinatura dos dados de cálculo, incluindo ações e paredes físicas.

    Os registos históricos/nomes não interferem. Não é um certificado de
    conformidade normativa: apenas deteta se os inputs mudaram.
    """
    ctx = _context if _context is not None else _FingerprintContext(project)
    kind = entry['kind']
    nodes = {str(n) for n in entry['nodes']}
    referenced_members = []
    if kind == 'network':
        nodes.update(str(r['node']) for r in entry.get('network', {}).get('supplemental_nodal_loads', []) if r.get('node'))
        for beam in entry.get('network', {}).get('beams', []):
            for field_name in ('start_node', 'end_node'):
                value = beam.get(field_name)
                if value and str(value).upper() != 'CENTRO' and not str(value).upper().startswith('XY('):
                    nodes.add(str(value))
        for member in entry.get('network', {}).get('members', []):
            match = next((e for e in project.foundation_registry
                          if e['name'] == member.get('name')), None)
            if match is not None:
                nodes.update(str(n) for n in match.get('nodes', ()))
                nodes.update(str(r['node']) for r in match.get('confirmed_point_supports',[]))
                referenced_members.append({
                    'confirmed_point_supports': match.get('confirmed_point_supports',[]),
                    'name': match['name'], 'kind': match['kind'],
                    'nodes': match.get('nodes', []),
                    'geometry': match.get('geometry'), 'extended': match.get('extended'),
                    'linear_paths': match.get('linear_paths'),
                    'wall_axis_eccentricity': match.get('wall_axis_eccentricity'),
                    'placement': match.get('placement'),
                })
    nodes.update(str(r['node']) for r in entry.get('confirmed_point_supports',[]))
    # A ordem de registos é imaterial para o cálculo; os nós ordenados e as
    # linhas ordenadas conservam a assinatura entre carregamentos equivalentes.
    # Não se eliminam duplicados: duas reações iguais não são uma só ação.
    table = {k: v for k, v in vars(project.reaction_table).items() if k != 'rows'}
    table['rows'] = [row for node in sorted(nodes)
                     for row in ctx.reactions.get(node, ())]
    table.pop('selected_node', None)
    payload = {
        'calculation_model_revision': VERSION,
        'kind': kind, 'nodes': list(entry['nodes']),
        'confirmed_point_supports':entry.get('confirmed_point_supports',[]),
        'geometry': entry.get('geometry') if kind == 'isolated' else None,
        'node_override': project.node_geometries.get(str(entry['nodes'][0]), {})
                         if kind == 'isolated' else None,
        'extended': entry.get('extended') if kind in ('combined', 'strip', 'core') else None,
        'strap': entry.get('strap') if kind == 'strap' else None,
        'network': entry.get('network') if kind == 'network' else None,
        'network_members': referenced_members if kind == 'network' else None,
        'soil': asdict(project.soil), 'materials': asdict(project.materials),
        'layers': [asdict(v) for v in project.layers],
        'table': table,
        'actions': [asdict(project.actions_c1), asdict(project.actions_c2),
                    asdict(project.actions_sls)],
        'coordinates': {n: project.node_coordinates.get(n) for n in sorted(nodes)},
    }
    if kind in ('isolated','combined','strip','core') and project.independent_mef_settings.get('enabled') is True:
        payload['independent_mef_settings']=project.independent_mef_settings
    if kind in ('strip', 'core', 'network'):
        # Campos não abrangidos pelo algoritmo anterior. Sem eles, um desvio
        # físico confirmado ou a atualização de uma carga kN/m era invisível.
        payload['physical_wall_axis'] = entry.get('wall_axis_eccentricity')
        payload['linear_paths'] = entry.get('linear_paths')
        payload['placement'] = entry.get('placement')
        payload['linear_elu_cases'] = project.linear_elu_cases
        payload['linear_foundation_paths'] = [row for row in project.linear_foundation_paths
                                              if any(str(n) in nodes for n in row.get('nodes', ()))]
        catalog = project.linear_actions or {}
        payload['linear_actions'] = {
            'source': catalog.get('source'),
            'all_cases': catalog.get('all_cases'),
            'skipped': {n: catalog.get('skipped', {}).get(n) for n in sorted(nodes)
                        if n in (catalog.get('skipped') or {})},
            'rows': [row for n in sorted(nodes) for row in ctx.linear.get(n, ())],
        }
    if getattr(project,'action_reference_policy','registered')!='registered':payload['action_reference_policy']=project.action_reference_policy
    if kind=='network' or (kind in ('isolated','combined','strip','core') and project.independent_mef_settings.get('enabled') is True):
        if project.network_punching_beta_mode!='general':payload['network_punching_beta_mode']=project.network_punching_beta_mode
        if project.network_geometry_lock:payload['network_geometry_lock']=project.network_geometry_lock
    encoded = json.dumps(payload, sort_keys=True, ensure_ascii=False,
                         separators=(',', ':'), allow_nan=False).encode('utf-8')
    return hashlib.sha256(encoded).hexdigest()


def record_calculation(project: ProjectData, entry: Dict[str, Any], status: str,
                       source: str) -> None:
    entry['calculation'] = {
        'status': str(status), 'source': str(source),
        'timestamp': datetime.now().isoformat(timespec='seconds'),
        'scope': entry['kind'],
        'fingerprint': foundation_input_fingerprint(project, entry),
        'software_version': VERSION,
        'note': 'Estado histórico; exportação integral implica recálculo dos dados atuais.',
    }


def list_exportable(project: ProjectData) -> List[Dict[str, Any]]:
    """Lista todas as fundações; não toma 'calculada' como sinónimo de aprovada."""
    rows = []
    registry=validate_foundation_registry(project.foundation_registry)
    from .network_dependencies import associated_assemblies,network_source_issues
    from .connected_workflow import archive_equivalent_models, connected_sources, role, current_component
    from copy import deepcopy
    registry=archive_equivalent_models(deepcopy(registry))
    fingerprint_context = _FingerprintContext(project)
    for entry in registry:
        c = entry.get('calculation') or {}
        if not c.get('status'):
            reason = 'SEM CÁLCULO'
        elif c.get('fingerprint') and c['fingerprint'] != foundation_input_fingerprint(project, entry, _context=fingerprint_context):
            reason = 'DADOS ALTERADOS'
        else:
            reason = 'ELEGÍVEL' if c.get('fingerprint') else 'ELEGÍVEL — HISTÓRICO SEM ASSINATURA'
        context=''
        if entry['kind'] in ('isolated','combined','strip','core'):
            linked=associated_assemblies(registry,entry['name'])
            if linked:
                context=('RESULTADO ISOLADO ALTERNATIVO; não é a verificação da sapata '
                         'no conjunto '+', '.join(x['name'] for x in linked))
            if reason.startswith('ELEGÍVEL') and project.independent_mef_settings.get('enabled') is True and c.get('source')!='cálculo integral MEF 3D':
                reason='RECALCULAR — MOTOR MEF INDEPENDENTE'
            if connected_sources(registry,entry):
                reason='INCLUÍDA NO CONJUNTO'
        elif entry['kind']=='network':
            issues=network_source_issues(entry.get('network',{}),registry,
                                         project.node_coordinates)
            if issues:
                reason='GEOMETRIA POR CONFIRMAR'
                context='; '.join(issues)
            else:
                context='Conjunto OpenSeesPy: sem aprovação GEO/STR/ELS integral.'
            if role(entry)=='alternative':
                reason='ALTERNATIVA — fora da exportação principal'
            elif role(entry)=='source' and len(connected_sources(registry,entry))>1:
                reason='INCLUÍDA NO CONJUNTO'
            elif role(entry)=='automatic' and not issues:
                try:
                    current=current_component(registry,project.node_coordinates,entry)
                    if current is None or current['network']!=entry['network']:
                        reason='RECALCULAR CONJUNTO'
                except ValueError as exc:
                    reason='RECALCULAR CONJUNTO';context=str(exc)
        elif entry['kind']=='strap':
            reason='FORMATO ANTERIOR — converter para 3D'
            context=('CONJUNTO: ambas as sapatas + viga; pré-análise longitudinal '
                     'não constitui aprovação EC2/EC7 integral.')
        rows.append({'name': entry['name'], 'kind': entry['kind'],
                     'nodes': ', '.join(entry['nodes']), 'last_status': c.get('status', ''),
                     'eligibility': reason, 'context': context, 'entry': entry})
    return rows


def _strap_xlsx(result: Any, path: str) -> None:
    """Memória tabular da viga, com todas as combinações e verificações disponíveis."""
    from openpyxl import Workbook
    from openpyxl.styles import Font, PatternFill, Alignment
    wb = Workbook(write_only=False)
    ws = wb.active; ws.title = 'Resumo'
    for row in [('Programa / versão', f'FootingsEC7 {VERSION}'), ('Fundação', result.model.name), ('Tipologia', 'Viga de equilíbrio'),
                ('Estado global', result.status), ('Nó de bordo', result.model.node_edge),
                ('Nó interior', result.model.node_inner),
                ('Natureza', 'PRÉ-ANÁLISE, EC2/EC7 FINAL PENDENTE'),
                ('Modelo viga', 'Sem apoio direto do terreno no vão')]:
        ws.append([_excel_safe(v) for v in row])
    params = wb.create_sheet('Geometria')
    params.append(['Parâmetro', 'Valor'])
    for key, value in asdict(result.model).items():
        params.append([key, _excel_safe(json.dumps(value, ensure_ascii=False) if isinstance(value, (dict,list)) else value)])
    cases = wb.create_sheet('Combinações')
    cases.append(['Caso', 'Tipo', 'Combinação', 'R bordo kN', 'R interior kN',
                  'q bordo kPa', 'q interior kPa', 'M viga kNm', 'V viga kN',
                  'As inf mm²', 'As sup mm²', 'ΣN residual kN', 'ΣM residual kNm'])
    checks = wb.create_sheet('Verificações')
    checks.append(['Caso', 'Tipo', 'Grupo', 'Verificação', 'Atuante', 'Limite', 'Utilização', 'Estado', 'Unidade', 'Referência', 'Nota'])
    gate = result.release_audit
    audit = wb.create_sheet('Prontidão')
    audit.append(['Área', 'Combinação', 'Estado', 'Evidência', 'Ação necessária'])
    audit.append(['GLOBAL', '—', gate.status, gate.scope,
                  'Não utilizar como dimensionamento EC2/EC7 final.'])
    for evidence in gate.evidence:
        audit.append([_excel_safe(v) for v in (evidence.area,evidence.case,
                      evidence.status,evidence.evidence,evidence.next_step)])
    beams = wb.create_sheet('EC2_Viga')
    beams.append(['Caso', 'M+ kNm', 'M− kNm', 'VEd kN', 'As inf req mm²', 'As inf prov mm²',
                  'As sup req mm²', 'As sup prov mm²', 'Estribos', 'VRdmax kN'])
    for c in result.cases:
        cases.append([_excel_safe(c.case),_excel_safe(c.kind),_excel_safe(c.combination),c.R_edge,c.R_inner,
                      c.q_edge_kpa,c.q_inner_kpa,c.M_beam_kNm,c.V_beam_kN,
                      c.As_beam_bottom_mm2,c.As_beam_top_mm2,c.closure_N_kN,c.closure_M_kNm])
        for ck in c.checks:
            checks.append([_excel_safe(c.case),_excel_safe(c.kind),_excel_safe(ck.group),_excel_safe(ck.name),ck.value,ck.limit,
                           ck.utilization,ck.status,ck.unit,_excel_safe(ck.reference),_excel_safe(ck.note)])
        if c.beam_design and str(c.kind).upper()=='ELU':
            b=c.beam_design; s=b.shear
            beams.append([_excel_safe(c.case),b.span.m_max,b.span.m_min,s.ved_kN,b.bottom.as_required_mm2,
                          b.bottom.as_provided_mm2,b.top.as_required_mm2,b.top.as_provided_mm2,
                          f'{s.legs}Ø{s.diameter_mm}/{s.spacing_mm}',s.vrdmax_kN])
    for title, collection in [('Advertências', result.warnings),('Referências', result.references)]:
        sh=wb.create_sheet(title);sh.append([title])
        for x in collection:sh.append([_excel_safe(str(x))])
    for sh in wb.worksheets:
        sh.freeze_panes = 'A2'
        sh.auto_filter.ref = sh.dimensions if sh.max_row > 1 and sh.max_column > 1 else 'A1:A1'
        for cell in sh[1]:
            cell.font=Font(name='Courier New',size=10,bold=True,color='FFFFFF')
            cell.fill=PatternFill('solid', fgColor='233B50')
            cell.alignment=Alignment(wrap_text=True)
        sh.row_dimensions[1].height=30
        for col in sh.columns:
            letter=col[0].column_letter
            sh.column_dimensions[letter].width=min(42,max(13,max(len(str(c.value or '')) for c in list(col)[:80])+2))
    # Auditoria: cabeçalhos/células longas legíveis e tipografia consistente.
    for cells in audit.iter_rows(min_row=2):
        audit.row_dimensions[cells[0].row].height=58
        for cell in cells:
            cell.alignment=Alignment(vertical='top',wrap_text=True)
    for col,width in {'A':25,'B':17,'C':24,'D':62,'E':62}.items():
        audit.column_dimensions[col].width=width
    for sh in wb.worksheets:
        for row in sh.iter_rows(min_row=2):
            for cell in row:
                cell.font=Font(name='Courier New',size=10)
    wb.save(path)


def _strap_pdf(result: Any, path: str) -> None:
    """Síntese PDF; a memória integral está no HTML, XLSX e JSON.gz."""
    from reportlab.lib.pagesizes import A4
    from reportlab.platypus import SimpleDocTemplate, Paragraph, Spacer, Table, TableStyle
    from reportlab.lib import colors
    from reportlab.lib.styles import getSampleStyleSheet
    sty=getSampleStyleSheet(); normal=sty['Normal']; title=sty['Heading1']
    doc=SimpleDocTemplate(path,pagesize=A4,leftMargin=40,rightMargin=40)
    gate=result.release_audit
    story=[Paragraph(f'FootingsEC7 {VERSION} — {html.escape(result.model.name)}',title),
           Paragraph('Viga de equilíbrio | pré-análise — dimensionamento EC2/EC7 final pendente',normal),
           Paragraph('Auditoria de prontidão: '+html.escape(gate.status)+
                     f' ({gate.blockers} pendências, {gate.verified_numeric} controlos numéricos consistentes).',normal),
           Spacer(1,12)]
    rows=[['Comb.','R bordo','R int.','q bordo','q int.','M viga','V viga']]
    for c in result.cases:
        rows.append([str(c.case),f'{c.R_edge:.1f}',f'{c.R_inner:.1f}',f'{fmt(c.q_edge_kpa,1)}',
                     f'{fmt(c.q_inner_kpa,1)}',f'{fmt(c.M_beam_kNm,1)}',f'{fmt(c.V_beam_kN,1)}'])
    for start in range(1,len(rows),28):
        data=[rows[0]] + rows[start:start+28]
        table=Table(data,colWidths=[62,68,68,68,68,77,65],repeatRows=1)
        table.setStyle(TableStyle([('BACKGROUND',(0,0),(-1,0),colors.HexColor('#233B50')),
                                   ('TEXTCOLOR',(0,0),(-1,0),colors.white),
                                   ('FONTNAME',(0,0),(-1,-1),'Courier'),
                                   ('FONTSIZE',(0,0),(-1,-1),8),
                                   ('GRID',(0,0),(-1,-1),.25,colors.HexColor('#D0D7DF'))]))
        story.append(table);story.append(Spacer(1,10))
    story.append(Paragraph(f'Estado: {result.status}. As verificações condicionantes e limitações constam da memória HTML/XLSX.',normal))
    story.append(Spacer(1,8))
    story.append(Paragraph('Principais condições de aceitação em falta:',normal))
    for evidence in (x for x in gate.evidence if x.status!='CONSISTENTE'):
        story.append(Paragraph('['+html.escape(evidence.status)+'] '+html.escape(evidence.area+' '+evidence.case+': '+evidence.next_step),normal))
        if len(story)>100:break
    for w in result.warnings[:15]:story.append(Paragraph('• '+html.escape(str(w)),normal))
    from .report_geometry import pdf_footer
    def footer(canvas,doc):pdf_footer(canvas,result,40,A4[0]-40,25)
    doc.build(story,onFirstPage=footer,onLaterPages=footer)


def _matching_cached_result(project, entry, cached_results, context=None):
    """Return only a result of the expected typology with identical input signature."""
    from .data import CalculationResult
    from .foundation_network import NetworkResult
    cached=cached_results.get(entry['name'])
    if not cached or cached[0]!=foundation_input_fingerprint(project,entry,_context=context):return None
    if entry['kind']=='network' or (entry['kind'] in ('isolated','combined','strip','core') and project.independent_mef_settings.get('enabled') is True):
        expected=NetworkResult
    elif entry['kind']=='isolated':expected=CalculationResult
    elif entry['kind'] in ('combined','strip','core'):expected=extended.ExtendedResult
    else:return None
    return cached[1] if isinstance(cached[1],expected) else None


def export_scope(project, cached_results=None, *, session_only=False):
    """Preview the same eligibility rules used by the ZIP exporter."""
    rows=list_exportable(project);cache=cached_results or {};ctx=_FingerprintContext(project)
    for row in rows:
        row['reuse']=False
        if row['eligibility'].startswith('ELEGÍVEL'):
            row['reuse']=_matching_cached_result(project,row['entry'],cache,ctx) is not None
            if session_only and not row['reuse']:row['eligibility']='OMITIDA — SEM RESULTADO ATUAL NA SESSÃO'
    return rows


def export_calculated_project_zip(
        project: ProjectData, destination: str,
        progress_callback: Optional[Callable[[int,int,str,str], None]]=None,
        cancel_event: Optional[threading.Event]=None,
        include_pdf: bool=True, include_html: bool=True, include_xlsx: bool=True,
        cached_results: Optional[dict]=None,
        session_only: bool=False,
        include_elements: bool=True,
        ) -> List[Dict[str, Any]]:
    """Exporta só fundações anteriormente assinaladas como calculadas.

    É executado um recálculo determinístico *sem modificar geometrias*, para
    produzir memórias a partir dos dados atuais; diferenças surgem no índice.
    Erros por fundação não abortam os restantes. O ZIP é escrito atomicamente.
    """
    cached_results=cached_results or {}
    candidates = export_scope(project,cached_results,session_only=session_only)
    fingerprint_context=_FingerprintContext(project)
    eligible = [x for x in candidates if x['eligibility'].startswith('ELEGÍVEL')]
    if not eligible:
        raise CalculationError('Não existem resultados atuais na sessão para exportar.' if session_only else 'Não existem fundações previamente calculadas para exportar. Calcule e guarde as fundações no projeto.')
    target=Path(destination);target.parent.mkdir(parents=True,exist_ok=True)
    partial=target.with_name(target.name+'.incompleto')
    if partial.exists():partial.unlink()
    n=len(eligible);index_rows=[];element_summary=[]
    try:
        with tempfile.TemporaryDirectory(prefix='FootingsEC7_Projeto_') as tmp:
            with zipfile.ZipFile(partial,'w',allowZip64=True) as archive:
                for idx,item in enumerate(candidates,1):
                    record={key:item[key] for key in ('name','kind','nodes','last_status','eligibility','context')}
                    record.update({'recalculated_status':'', 'report':'', 'error':''})
                    if not item['eligibility'].startswith('ELEGÍVEL'):
                        index_rows.append(record); continue
                    if cancel_event is not None and cancel_event.is_set():
                        raise CalculationError('Exportação do projeto cancelada.')
                    entry=item['entry']
                    if progress_callback:
                        progress_callback(len([r for r in index_rows if r['eligibility'].startswith('ELEGÍVEL')])+1,n,
                                          item['name'],'A exportar resultado atual' if item['reuse'] else 'A recalcular e exportar')
                    label=f"Fundacoes/{len(index_rows)+1:03d}_{_safe_name(item['name'])}_{item['kind']}"
                    try:
                        cached=_matching_cached_result(project,entry,cached_results,fingerprint_context)
                        reuse=cached is not None
                        if session_only and not reuse:raise CalculationError('Resultado da sessão indisponível; recálculo não autorizado.')
                        if entry['kind'] in ('isolated','combined','strip','core') and project.independent_mef_settings.get('enabled') is True:
                            from .independent_mef import configured_independent
                            from .foundation_network import NetworkResult
                            from .network_catalog import solve_registered_network
                            from . import network_export
                            cfg=configured_independent(entry,project)
                            result=cached if reuse else solve_registered_network(cfg,project.foundation_registry,project)
                            from .report_network_presentation import report_config
                            cfg=report_config(cfg,project)
                            status=result.status
                            doc=Path(tmp)/'temporary.html'
                            if include_html:network_export.export_html(result,str(doc),cfg);html_doc=doc.read_text(encoding='utf-8')
                            exporters={'pdf':lambda x:network_export.export_pdf(result,str(x),cfg),
                                       'xlsx':lambda x:network_export.export_xlsx(result,str(x),cfg)}
                            data={'model':'independent_mef','result':result,'configuration':cfg,'scope':'TRIAGEM - EC2/EC7 não verificados'}
                        elif entry['kind']=='isolated':
                            node=entry['nodes'][0]
                            p=node_project_from_batch(project,node)
                            p.geometry=Geometry(**entry['geometry'])
                            p.foundation_name=entry['name']
                            result=cached if reuse else calculate_project(p)
                            status=result.overall_status
                            if include_html:html_doc=result_to_html(result)
                            exporters={'pdf':lambda p:export_pdf(result,str(p)),
                                       'xlsx':lambda p:_batch_fast_node_xlsx(result,str(p))}
                            data={'model':'isolated','result':result}
                        elif entry['kind'] in ('combined','strip','core'):
                            p=extended.ExtendedProject.from_dict(entry['extended'])
                            p.name=entry['name']
                            from . import calc as calculation_engine
                            result=cached if reuse else extended.calculate_extended(p,project,calculation_engine)
                            status=result.status
                            doc=Path(tmp)/'temporary.html'
                            if include_html:extended.extended_export_html(result,str(doc));html_doc=doc.read_text(encoding='utf-8')
                            exporters={'pdf':lambda x:extended.extended_export_pdf(result,str(x)),
                                       'xlsx':lambda x:extended.extended_export_xlsx(result,str(x))}
                            data={'model':entry['kind'],'result':result}
                        elif entry['kind']=='network':
                            from .network_catalog import solve_registered_network
                            from . import network_export
                            result=cached if reuse else solve_registered_network(entry['network'],project.foundation_registry,project)
                            from .report_network_presentation import report_config
                            report_cfg=report_config(entry['network'],project)
                            status=result.status
                            doc=Path(tmp)/'temporary.html'
                            if include_html:
                                network_export.export_html(result,str(doc),report_cfg)
                                html_doc=doc.read_text(encoding='utf-8')
                            exporters={'pdf':lambda x:network_export.export_pdf(result,str(x),report_cfg),
                                       'xlsx':lambda x:network_export.export_xlsx(result,str(x),report_cfg)}
                            data={'model':'network','result':result,'configuration':entry['network'],'scope':'TRIAGEM - EC2/EC7 não verificados'}
                        else:
                            m=StrapModel.from_dict(entry['strap']);m.name=entry['name']
                            result=calculate_strap(m,project)
                            status=result.status
                            from .report_professional import professionally_format_strap_report
                            if include_html:html_doc=professionally_format_strap_report(strap_result_to_html(result),result)
                            exporters={'pdf':lambda x:_strap_pdf(result,str(x)),
                                       'xlsx':lambda x:_strap_xlsx(result,str(x))}
                            data={'model':'strap','result':result,
                                  'validation_audit':result.release_audit.to_dict()}
                        if entry['kind']=='network' and not include_xlsx and any(c.applied_loads for c in result.cases):
                            # CSV auditável disponível mesmo quando PDF/XLSX não são pedidos.
                            fields=('case','kind','pad','source','shape','node','x_m','y_m',
                                    'N_kN','Mx_kNm','My_kNm','Hx_kN','Hy_kN','Mz_kNm')
                            buffer=io.StringIO()
                            writer=csv.DictWriter(buffer,fieldnames=fields,delimiter=';')
                            writer.writeheader()
                            for combination in result.cases:
                                if combination.status!='VERIFICAR':continue
                                for load in combination.applied_loads:
                                    writer.writerow({'case':combination.case,'kind':combination.kind,
                                                     **{k:load[k] for k in fields if k in load}})
                            archive.writestr(label+'/Auditoria_Cargas_Espaciais.csv',
                                             ('\ufeff'+buffer.getvalue()).encode('utf-8'),
                                             compress_type=zipfile.ZIP_DEFLATED)
                        if include_html:
                            archive.writestr(label+'/Relatorio.html',html_doc.encode('utf-8'),
                                             compress_type=zipfile.ZIP_DEFLATED,compresslevel=3)
                        for fmt,enabled in [('pdf',include_pdf),('xlsx',include_xlsx)]:
                            if not enabled or fmt not in exporters:continue
                            out=Path(tmp)/f'export_{fmt}.{fmt}'
                            exporters[fmt](out)
                            archive.write(out,label+'/Memoria.'+fmt,compress_type=zipfile.ZIP_STORED)
                            out.unlink()
                        element_paths={};element_errors=[]
                        if include_elements and entry['kind']=='network':
                            from .element_report import element_names,export_element
                            try: local_names=element_names(result,report_cfg)
                            except ValueError as exc:
                                local_names=[];element_errors.append(f"Identificação dos elementos: {exc}")
                            for number,element in enumerate(local_names,1):
                                prefix=f'{label}/Elementos/{number:03d}_{_safe_name(element)}'
                                for fmt,enabled in [('pdf',include_pdf),('xlsx',include_xlsx),('html',include_html)]:
                                    if not enabled:continue
                                    if cancel_event is not None and cancel_event.is_set():raise CalculationError('Exportação cancelada.')
                                    out=Path(tmp)/('element.'+fmt)
                                    try:
                                        export_element(result,out,report_cfg,element,fmt)
                                        archive.write(out,prefix+'/Memoria.'+fmt,compress_type=zipfile.ZIP_DEFLATED if fmt=='html' else zipfile.ZIP_STORED)
                                        element_paths[element]=prefix
                                    except Exception as exc:
                                        element_errors.append(f'{element} / {fmt}: {type(exc).__name__}: {exc}')
                                    finally:out.unlink(missing_ok=True)
                        raw=Path(tmp)/'dados.json.gz'
                        with gzip.open(raw,'wt',encoding='utf-8',compresslevel=3) as stream:
                            json.dump(_json_ready(data),stream,ensure_ascii=False,
                                      allow_nan=False,separators=(',',':'),default=_json_fallback)
                        archive.write(raw,label+'/Dados_Internos.json.gz',compress_type=zipfile.ZIP_STORED)
                        raw.unlink()
                        if entry['kind']!='strap':
                            from .project_calculation import element_rows
                            members=[m['name'] for m in entry['network']['members']] if entry['kind']=='network' else [entry['name']]
                            element_summary.extend(dict(v,model=entry['name'],report=element_paths.get(v['name'],label)) for v in element_rows(dict(entry=entry,members=members,result=result,error='')))
                        record.update(recalculated_status=status,report=label,
                                      error='; '.join((['DIFERENTE DO ÚLTIMO CÁLCULO'] if status!=item['last_status'] else [])+element_errors))
                    except Exception as exc:
                        record['error']=f'{type(exc).__name__}: {exc}'
                    index_rows.append(record)
                    if progress_callback:
                        progress_callback(sum(x['eligibility'].startswith('ELEGÍVEL') for x in index_rows),n,
                                          item['name'],'Concluído' if record['report'] else 'Erro')
                columns=('name','kind','nodes','last_status','eligibility','context','recalculated_status','report','error')
                output=io.StringIO();w=csv.DictWriter(output,fieldnames=columns,delimiter=';')
                w.writeheader();w.writerows({k:_excel_safe(r.get(k,'')) for k in columns} for r in index_rows)
                archive.writestr('00_RESUMO_PROJETO.csv','\ufeff'+output.getvalue())
                cols=('name','type','state','q','w','M','V','T','detail','model','report')
                output=io.StringIO();w=csv.DictWriter(output,fieldnames=cols,delimiter=';');w.writeheader()
                w.writerows({k:_excel_safe(r.get(k,'')) for k in cols} for r in element_summary)
                archive.writestr('00_ELEMENTOS.csv','\ufeff'+output.getvalue())
                trs=''.join('<tr>'+''.join('<td>'+html.escape(str(row.get(c,'')))+'</td>' for c in columns)+'</tr>' for row in index_rows)
                summary=f'''<!doctype html><html lang="pt"><head><meta charset="utf-8"><title>FootingsEC7 - Relatório global</title>
                <style>body{{font:14px Segoe UI,Arial;margin:32px;color:#233B50}}table{{border-collapse:collapse;width:100%}}
                td,th{{padding:8px;border-bottom:1px solid #cbd5df;text-align:left}}th{{background:#233B50;color:white}}
                .note{{background:#f4f6f8;padding:12px;margin:16px 0}}</style></head><body>
                <h1>{html.escape(project.project_name or 'Projeto sem designação')} — Relatório global</h1>
                <p>FootingsEC7 {VERSION} | {datetime.now():%Y-%m-%d %H:%M}</p>
                <div class="note"><b>Modo:</b> {'Só resultados atuais da sessão; sem recálculo.' if session_only else 'Reutilização com recálculo autorizado quando necessário.'}</div>
                <div class="note"><b>Revalidação:</b> memórias geradas a partir de resultados atuais da sessão (assinatura verificada) ou por recálculo das fundações
                anteriormente assinaladas como calculadas. Não são cópias históricas. Apenas definir uma sapata não
                equivale a calculá-la. Relatórios 'VERIFICAR' não constituem aprovação técnica.</div>
                <table><tr>{''.join('<th>'+c+'</th>' for c in columns)}</tr>{trs}</table></body></html>'''
                archive.writestr('00_RESUMO_PROJETO.html',summary.encode('utf-8'))
                readme=(f'FootingsEC7 {VERSION} — EXPORTAÇÃO INTEGRAL DO PROJETO\n\n'+
                        ('Modo: só resultados atuais da sessão; sem recálculo.\n' if session_only else 'Modo: reutilização com recálculo autorizado.\n')+
                        'Cada modelo exportado utiliza o resultado atual em memória, quando assinado, ou é recalculado se autorizado.\n'
                        'sem redimensionamento automático. Os resultados podem diferir dos históricos.\n'
                        '00_RESUMO_PROJETO.csv/html: inclui todas as fundações, erros, omissões e divergências.\n'
                        '00_ELEMENTOS.csv: síntese por elemento; q efetiva ELS (kPa), w máximo nodal descendente nas redes (mm), M/T (kNm), V (kN).\n'
                        'Fundacoes/*: PDF, XLSX, HTML, JSON.gz integral (conforme disponibilidade).\n'
                        'No modo viga de equilíbrio, a análise permanece preliminar — NÃO é EC2/EC7 final.\n'
                        'Uma fundação com dados alterados após o último cálculo é excluída quando existe\n'
                        'assinatura dos inputs. Fundações antigas sem assinatura só são recalculadas se autorizado.\n'
                        'É necessária revisão técnica independente.\n')
                archive.writestr('LEIA_ME.txt',readme.encode('utf-8'))
        if cancel_event is not None and cancel_event.is_set():
            raise CalculationError('Exportação do projeto cancelada.')
        os.replace(partial,target)
    finally:
        if partial.exists():partial.unlink()
    return index_rows
