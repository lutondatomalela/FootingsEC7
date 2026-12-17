"""FootingsEC7: módulo reports."""
from __future__ import annotations
import argparse
import csv
import html
import io
import json
import copy
import math
import os
import re
import sys
import tempfile
import zipfile
import traceback
import webbrowser
import threading
import queue
from functools import lru_cache
from dataclasses import asdict, dataclass, field
from datetime import datetime
from pathlib import Path
from typing import Any, Callable, Dict, Iterable, List, Optional, Sequence, Tuple
from types import SimpleNamespace
import numpy as np
from .soil_limit import is_sls_limit, is_uls_limit, limit_description, is_estimated_elu, estimated_elu_note
from .data import tk, ttk, filedialog, messagebox, simpledialog

from .data import APP_NAME, CalculationError, CalculationResult, Check, ReactionRow, VERSION
from .foundation import column_edge_distances, position_constraint_label
from .inputs import parse_case_spec

def _unique_result_key(base: str, existing: Dict[str, Any]) -> str:
    if base not in existing:
        return base
    i = 2
    while f"{base} [{i}]" in existing:
        i += 1
    return f"{base} [{i}]"






# -----------------------------------------------------------------------------
# Relatórios
# -----------------------------------------------------------------------------


def fmt(value: float, digits: int = 2) -> str:
    if value is None:
        return "-"
    if not math.isfinite(value):
        return "∞"
    return f"{value:.{digits}f}"


def _governing_transverse_reinforcement(result: CalculationResult) -> Dict[str, Any]:
    key=result.structural.get("governing_punching")
    punching=result.structural.get("punching",{})
    if not key or key not in punching:
        return {}
    data=dict(punching[key].get("transverse_reinforcement",{}) or {})
    data["uout_eff_required_m"]=punching[key].get("uout_eff_required_m",0.0)
    data["outer_no_reinforcement_perimeter"]=punching[key].get("outer_no_reinforcement_perimeter")
    return data


def summarized_technical_warnings(warnings: Sequence[str], max_entries: int = 18) -> List[str]:
    """Resumo de relatório: mantém avisos críticos; agrupa ocorrências repetitivas.

    A listagem original completa mantém-se na memória XLSX para auditoria.
    """
    if not warnings:return ["Não foram identificadas advertências técnicas."]
    categorized:Dict[str,List[str]]={}
    other:List[str]=[]
    for warning in warnings:
        low=warning.casefold()
        if "perímetro de controlo" in low and "recortad" in low:
            key="Perímetros de punçoamento recortados pelos bordos"
        elif "contacto parcial" in low:
            key="Contacto parcial da sapata"
        elif "não convergiu" in low and "momento" in low:
            key="Não convergência de momentos por faixas (CRÍTICO)"
        elif "grande excentricidade" in low:
            key="Excentricidade elevada da resultante"
        else:
            other.append(warning)
            continue
        categorized.setdefault(key,[]).append(warning)
    critical_groups=[(name,group) for name,group in categorized.items() if "CRÍTICO" in name]
    other_groups=[(name,group) for name,group in categorized.items() if "CRÍTICO" not in name]
    critical_warnings=[w for w in other if w.startswith("CRÍTICO:")]
    ordinary_warnings=[w for w in other if not w.startswith("CRÍTICO:")]
    output=[]
    for name,group in critical_groups:
        output.append(f"{name}: {len(group)} ocorrência(s); exemplo: {group[0]}")
    output.extend(critical_warnings[:max_entries-len(output)])
    for name,group in sorted(other_groups,key=lambda item:-len(item[1])):
        if len(output)>=max_entries:break
        output.append(f"{name}: {len(group)} ocorrência(s); exemplo: {group[0]}")
    for warning in ordinary_warnings:
        if len(output)>=max_entries:break
        output.append(warning)
    # A memória Excel mantém todas as ocorrências para auditoria, sem truncar.
    if len(warnings)>len(output):
        output.append(f"A lista integral das {len(warnings)} advertências encontra-se na memória XLSX.")
    return output


def _simplified_report_checks(result: CalculationResult) -> List[Check]:
    """Seleciona apenas verificações condicionantes para os relatórios síntese.

    A memória XLSX conserva a listagem integral de todas as combinações e resultados.
    """
    selected: Dict[str,Check]={}
    severity={"NÃO OK":3,"VERIFICAR":2,"OK":1,"INFORMATIVO":0}

    def category(c: Check) -> str:
        n=c.name.lower(); g=c.group.lower()
        cond="undrained" if "undrained" in n else "drained" if "drained" in n else ""
        if "upl" in g:return "upl"
        if "geotecnia por σadm" in g:return "sls:qmax"
        if "geo — referência elu" in g:return "bearing:indicative"
        if "geo — por caracterizar" in g:return "soil:slide" if "deslizamento" in n else "soil:bearing"
        if "ec7 - els" in g and "assentamentos" in n:return "sls:settlement"
        if "geo" in g and "capacidade" in n:return f"bearing:{cond}"
        if "geo" in g and "deslizamento" in n:return f"sliding:{cond}"
        if "els" in g and "pressão máxima" in n:return "sls:qmax"
        if "els" in g and "área em contacto" in n:return "sls:contact"
        if "els" in g and "assentamento máximo" in n:return "sls:settlement"
        if "els" in g and "assentamento diferencial" in n:return "sls:differential"
        if "els" in g and "distorção angular" in n:return "sls:rotation"
        if "ec2 - els" in g:
            base="wk" if "fendas" in n else "steel" if "aço" in n else "concrete" if "betão" in n else n
            direc="x" if re.search(r"\bx\b", n) else "y" if re.search(r"\by\b", n) else ""
            face="top" if "superior" in n else "bottom" if "inferior" in n else ""
            return f"ec2els:{base}:{direc}:{face}"
        return f"single:{c.group}:{c.name.split(' (')[0]}"

    for c in result.checks:
        k=category(c)
        old=selected.get(k)
        if old is None:
            selected[k]=c; continue
        # Para contacto informativo interessa a menor percentagem; nos restantes, a maior severidade/utilização.
        if k=="sls:contact" and c.status==old.status=="INFORMATIVO":
            if c.value<old.value:selected[k]=c
            continue
        rank=(severity.get(c.status,0), c.utilization if math.isfinite(c.utilization) else 1e99)
        oldrank=(severity.get(old.status,0), old.utilization if math.isfinite(old.utilization) else 1e99)
        if rank>oldrank:selected[k]=c
    return list(selected.values())


def result_to_html(result: CalculationResult) -> str:
    """Gera o relatório síntese em HTML, com linguagem técnica e apresentação profissional."""
    p, g, m, s = result.project, result.project.geometry, result.project.materials, result.project.soil
    if is_sls_limit(s):
        soil_summary_html=(f"<b>Modo:</b> Tensão limite — σadm (ELS)<br>σadm = {s.sigma_adm_kpa:.2f} kPa<br>"
            f"Tipo = {html.escape(s.sigma_adm_type)}<br>Fonte: {html.escape(s.sigma_adm_source or 'Não indicada')}<br>" +
            (html.escape(estimated_elu_note(s)) if is_estimated_elu(s) else "ELU GEO não demonstrado; sem conversão automática."))
    elif is_uls_limit(s):
        soil_summary_html=(f"<b>Modo:</b> Tensão limite — qRd (ELU)<br>qRd = {s.q_rd_kpa:.2f} kPa<br>"
            f"Âmbito = {html.escape(s.q_rd_scope or 'Não indicado')}<br>"
            f"Fonte: {html.escape(s.q_rd_source or 'Não indicada')}<br>"
            "ELS geotécnico não demonstrado; sem conversão automática.")
    else:
        soil_summary_html=(f"φ'k = {s.phi_k_deg:.1f}°<br>c'k = {s.c_k:.1f} kPa<br>"
            f"cu,k = {s.cu_k:.1f} kPa<br>Nível freático = {s.water_table_depth:.2f} m")

    rows = "".join(
        f"<tr><td>{html.escape(c.group)}</td><td>{html.escape(c.name)}</td><td>{fmt(c.value)} {html.escape(c.unit)}</td>"
        f"<td>{fmt(c.limit)} {html.escape(c.unit)}</td><td>{fmt(c.utilization,3)}</td><td class='{c.status.replace(' ', '').lower()}'>{html.escape(c.status)}</td>"
        f"<td>{html.escape(c.reference)}</td><td>{html.escape(c.note)}</td></tr>" for c in _simplified_report_checks(result)
    )
    # A memória completa conserva todos os contactos; o HTML mostra apenas os envelopes.
    contact_items = []
    for prefix in ("ELU", "ELS"):
        group = [(key, c) for key,c in result.contacts.items() if key.startswith(prefix)]
        if group:contact_items.append(max(group,key=lambda it:it[1].q_max))
    if not contact_items:
        contact_items = [(key, c) for key,c in result.contacts.items() if key in ("C1","C2","SLS")]
    contact_rows = "".join(
        f"<tr><td>{html.escape(key)}</td><td>{fmt(c.V)} kN</td><td>{fmt(c.Mx)} kN.m</td><td>{fmt(c.My)} kN.m</td>"
        f"<td>{fmt(c.q_min)} kPa</td><td>{fmt(c.V/c.contact_area if c.contact_area>0 else float('nan'))} kPa</td>"
        f"<td>{fmt(c.q_max)} kPa</td><td>{fmt(c.centroid_x_m,3)} / {fmt(c.centroid_y_m,3)} m</td>"
        f"<td>{fmt(c.contact_ratio*100)}%</td></tr>"
        for key, c in contact_items
    )
    warnings = "".join(f"<li>{html.escape(w)}</li>" for w in summarized_technical_warnings(result.warnings))
    assumptions = "".join(f"<li>{html.escape(w)}</li>" for w in result.assumptions)
    reinforcement_rows = []
    for key, label in (("x", "Inferior - direção x"), ("y", "Inferior - direção y"), ("x_top", "Superior - direção x"), ("y_top", "Superior - direção y")):
        if key not in result.reinforcement:
            continue
        r = result.reinforcement[key]
        reinforcement_rows.append(
            f"<tr><td>{label}</td><td>{fmt(r.MEd_kNm_per_m)} kN.m/m</td><td>{fmt(r.As_required_mm2_per_m)} mm²/m</td>"
            f"<td>{fmt(r.As_min_mm2_per_m)} mm²/m</td><td>Ø{r.diameter_mm} // {r.spacing_mm} mm</td>"
            f"<td>{fmt(r.As_provided_mm2_per_m)} mm²/m</td></tr>"
        )
    transverse=_governing_transverse_reinforcement(result)
    if transverse.get("required") and transverse.get("standard_solution_available"):
        transverse_html=(
            "<h2>Armadura transversal de punçoamento</h2><table><tr><th>Diâmetro</th><th>Espaçamento tangencial nominal</th>"
            "<th>Ramos/perímetro</th><th>Espaçamento radial</th><th>N.º mínimo de perímetros</th><th>Asw,prov</th></tr>"
            f"<tr><td>Ø{transverse['diameter_mm']}</td><td>{transverse['tangential_spacing_mm']/10:g} cm</td>"
            f"<td>{transverse['bars_per_perimeter']}</td><td>{transverse['radial_spacing_mm']/10:g} cm</td>"
            f"<td>{transverse['number_of_perimeters']}</td><td>{transverse['Asw_provided_mm2_per_perimeter']:.0f} mm²/perímetro</td></tr></table>"
            f"<p><small>uout,ef requerido ≈ {transverse.get('uout_eff_required_m',0):.3f} m. A disposição proposta deve ser confirmada geometricamente no desenho final.</small></p>"
        )
    elif transverse.get("required"):
        transverse_html=("<h2>Armadura transversal de punçoamento</h2><p class='notice'>"+
                         html.escape(str(transverse.get("reason","Sem solução no catálogo adotado.")))+"</p>")
    else:
        transverse_html=""
    settlement = result.settlement
    settlement_text = f"{fmt(settlement.get('maximum_mm', 0))} mm" if settlement.get("computed") else html.escape(settlement.get("reason", "Não calculado"))
    from .report_geometry import geometry_svg, footer_html
    document = f"""<!doctype html>
<html lang='pt'><head><meta charset='utf-8'><title>{html.escape(p.project_name)} - FootingsEC7</title>
<style>
body{{font-family:'Courier New',Courier,monospace;margin:28px;color:#1b1f23;font-size:11px;line-height:1.5}}
h1{{font-size:22px;margin-bottom:6px}}h2{{font-size:15px;margin-top:24px;border-bottom:1px solid #8c959f;padding-bottom:4px}}
table{{border-collapse:collapse;width:100%;margin:8px 0}}th,td{{border:1px solid #9aa4ad;padding:5px;vertical-align:top}}
th{{background:#e8edf2;text-align:left}}.ok{{font-weight:bold;color:#116329}}.nãook{{font-weight:bold;color:#b42318}}.verificar{{font-weight:bold;color:#9a6700}}.informativo{{font-weight:bold;color:#475569}}
.meta{{display:grid;grid-template-columns:1fr 1fr;gap:6px}}small{{color:#4b5563}}.notice{{border-left:4px solid #64748b;padding:8px 10px;background:#f8fafc}}
</style></head><body>
<h1>FootingsEC7 - Relatório síntese de verificação</h1>
<div class='meta'><div><b>Projeto:</b> {html.escape(p.project_name)}</div><div><b>Fundação:</b> {html.escape(p.foundation_name or "Não designada")}</div><div><b>Autor:</b> {html.escape(p.author)}</div><div><b>Data de cálculo:</b> {html.escape(result.calculated_at)}</div><div><b>Resultado global:</b> {result.overall_status}</div><div><b>Versão do programa:</b> {VERSION}</div><div><b>Referencial:</b> NP EN 1997-1 e NP EN 1992-1-1</div></div>
<h2>Dados de dimensionamento</h2>{geometry_svg(g)}<table><tr><th>Geometria</th><th>Materiais</th><th>Parâmetros geotécnicos</th></tr><tr><td>B × L × h = {g.B:.3f} × {g.L:.3f} × {g.h:.3f} m<br>Pilar = {g.bx:.3f} × {g.ly:.3f} m<br>Centro do pilar: X = {g.column_offset_x:+.3f} m; Y = {g.column_offset_y:+.3f} m (origem no centro da sapata)<br>Implantação para redimensionamento: {html.escape(position_constraint_label(g))}<br>Distância aos bordos [esq./dir./inf./sup.] = {column_edge_distances(g)['left']:.3f} / {column_edge_distances(g)['right']:.3f} / {column_edge_distances(g)['bottom']:.3f} / {column_edge_distances(g)['top']:.3f} m<br>Profundidade D = {g.D:.3f} m<br>c<sub>nom</sub> = {g.c_nom*1000:.0f} mm</td><td>fck = {m.fck:.1f} MPa<br>fyk = {m.fyk:.1f} MPa<br>γc = {m.gamma_c:.2f}<br>γs = {m.gamma_s:.2f}</td><td>{soil_summary_html}</td></tr></table>
<h2>Pressões de contacto</h2><table><tr><th>Combinação</th><th>V</th><th>Mx</th><th>My</th><th>qmin</th><th>q média comprimida = V/Acont</th><th>qmax</th><th>ex / ey</th><th>Área em contacto</th></tr>{contact_rows}</table>
<p><small>Controlo dimensional independente V2: qmax ≥ V/Acont; ex=My/V; ey=Mx/V. A auditoria não substitui as verificações EC7/EC2.</small></p>
<h2>Armaduras longitudinais</h2><table><tr><th>Zona e direção</th><th>MEd</th><th>As,req</th><th>As,min</th><th>Armadura adotada</th><th>As,prov</th></tr>{''.join(reinforcement_rows)}</table>
{transverse_html}
<p><b>Assentamento máximo calculado:</b> {settlement_text}</p>
<h2>Verificações regulamentares</h2><table><tr><th>Grupo</th><th>Verificação</th><th>Valor atuante</th><th>Resistência/limite</th><th>Utilização</th><th>Resultado</th><th>Referência</th><th>Observação</th></tr>{rows}</table>
<h2>Advertências técnicas</h2><ul>{warnings}</ul><h2>Hipóteses de cálculo e âmbito de aplicação</h2><ul>{assumptions}</ul>
<p class='notice'><small>Este relatório constitui uma síntese dos resultados. A memória de cálculo integral, incluindo dados de entrada, coeficientes, resultados intermédios e rastreabilidade das combinações, é disponibilizada pela exportação XLSX. Os resultados devem ser revistos por técnico habilitado e confrontados com o relatório geotécnico, o modelo global e as peças do projeto.</small></p>
{footer_html(result)}</body></html>"""
    from .report_professional import professionally_format_standard_report
    return professionally_format_standard_report(document,result,"isolated")


def _register_pdf_courier_new() -> Dict[str, str]:
    """Regista Courier New quando disponível; utiliza uma fonte métrica compatível como alternativa."""
    try:
        from reportlab.pdfbase import pdfmetrics
        from reportlab.pdfbase.ttfonts import TTFont
    except ImportError:
        return {"regular": "Courier", "bold": "Courier-Bold", "italic": "Courier-Oblique", "bold_italic": "Courier-BoldOblique"}

    candidates = [
        (
            Path("C:/Windows/Fonts/cour.ttf"), Path("C:/Windows/Fonts/courbd.ttf"),
            Path("C:/Windows/Fonts/couri.ttf"), Path("C:/Windows/Fonts/courbi.ttf"),
        ),
        (
            Path("/usr/share/fonts/truetype/croscore/Cousine-Regular.ttf"),
            Path("/usr/share/fonts/truetype/croscore/Cousine-Bold.ttf"),
            Path("/usr/share/fonts/truetype/croscore/Cousine-Italic.ttf"),
            Path("/usr/share/fonts/truetype/croscore/Cousine-BoldItalic.ttf"),
        ),
        (
            Path("/usr/share/fonts/truetype/liberation/LiberationMono-Regular.ttf"),
            Path("/usr/share/fonts/truetype/liberation/LiberationMono-Bold.ttf"),
            Path("/usr/share/fonts/truetype/liberation/LiberationMono-Italic.ttf"),
            Path("/usr/share/fonts/truetype/liberation/LiberationMono-BoldItalic.ttf"),
        ),
    ]
    for regular, bold, italic, bold_italic in candidates:
        if all(p.exists() for p in (regular, bold, italic, bold_italic)):
            try:
                pdfmetrics.registerFont(TTFont("CourierNew", str(regular)))
                pdfmetrics.registerFont(TTFont("CourierNew-Bold", str(bold)))
                pdfmetrics.registerFont(TTFont("CourierNew-Italic", str(italic)))
                pdfmetrics.registerFont(TTFont("CourierNew-BoldItalic", str(bold_italic)))
                pdfmetrics.registerFontFamily(
                    "CourierNew", normal="CourierNew", bold="CourierNew-Bold",
                    italic="CourierNew-Italic", boldItalic="CourierNew-BoldItalic",
                )
                return {"regular": "CourierNew", "bold": "CourierNew-Bold", "italic": "CourierNew-Italic", "bold_italic": "CourierNew-BoldItalic"}
            except Exception:
                continue
    return {"regular": "Courier", "bold": "Courier-Bold", "italic": "Courier-Oblique", "bold_italic": "Courier-BoldOblique"}


def export_pdf(result: CalculationResult, path: str) -> None:
    """Exporta o relatório síntese em PDF."""
    try:
        from reportlab.lib import colors
        from reportlab.lib.pagesizes import A4, landscape
        from reportlab.lib.styles import getSampleStyleSheet, ParagraphStyle
        from reportlab.lib.units import mm
        from reportlab.platypus import PageBreak, Paragraph, SimpleDocTemplate, Spacer, Table, TableStyle
    except ImportError as exc:  # pragma: no cover
        raise CalculationError("A exportação PDF requer a biblioteca reportlab. Execute: pip install reportlab") from exc

    fonts = _register_pdf_courier_new()
    styles = getSampleStyleSheet()
    for style in styles.byName.values():
        style.fontName = fonts["regular"]
    styles["Title"].fontName = fonts["bold"]
    styles["Heading2"].fontName = fonts["bold"]
    styles["Heading3"].fontName = fonts["bold"]
    styles["Title"].fontSize = 17
    styles["Heading2"].fontSize = 11
    styles["Heading3"].fontSize = 9
    styles["BodyText"].fontSize = 7.5
    styles["BodyText"].leading = 11.25

    doc = SimpleDocTemplate(
        path, pagesize=landscape(A4), rightMargin=12*mm, leftMargin=12*mm,
        topMargin=12*mm, bottomMargin=12*mm,
        title=f"{APP_NAME} - {result.project.project_name}", author=result.project.author,
        subject="Relatório síntese de verificação de sapata isolada",
    )

    def page_footer(canvas: Any, document: Any) -> None:
        from .report_geometry import pdf_footer
        pdf_footer(canvas,result,12*mm,landscape(A4)[0]-12*mm,7*mm,fonts["regular"])


    story: List[Any] = [Paragraph("FootingsEC7 - Relatório síntese de verificação", styles["Title"]), Spacer(1, 4*mm)]
    story.append(Paragraph(
        f"<b>Projeto:</b> {html.escape(result.project.project_name)} &nbsp;&nbsp; "
        f"<b>Fundação:</b> {html.escape(result.project.foundation_name or 'Não designada')} &nbsp;&nbsp; "
        f"<b>Autor:</b> {html.escape(result.project.author)} &nbsp;&nbsp; "
        f"<b>Resultado global:</b> {result.overall_status} &nbsp;&nbsp; <b>Versão:</b> {VERSION}",
        styles["BodyText"],
    ))
    story.append(Spacer(1, 4*mm))
    g, m, s = result.project.geometry, result.project.materials, result.project.soil
    from .report_geometry import geometry_drawing
    story.append(geometry_drawing(g))
    if is_sls_limit(s):
        soil_report=(f"Modo: σadm — ELS\nσadm = {s.sigma_adm_kpa:.2f} kPa\n"
            f"Tipo = {s.sigma_adm_type}\nFonte = {s.sigma_adm_source or 'Não indicada'}\n" +
            (estimated_elu_note(s) if is_estimated_elu(s) else "ELU: não demonstrado por σadm"))
    elif is_uls_limit(s):
        soil_report=(f"Modo: qRd — ELU\nqRd = {s.q_rd_kpa:.2f} kPa\n"
            f"Combinações = {s.q_rd_scope or 'Não indicadas'}\nFonte = {s.q_rd_source or 'Não indicada'}\n"
            "ELS: não demonstrado por qRd")
    else:
        soil_report=(f"phi'k = {s.phi_k_deg:.1f} deg\nc'k = {s.c_k:.1f} kPa\n"
            f"cu,k = {s.cu_k:.1f} kPa\nNível freático = {s.water_table_depth:.2f} m")

    data = [["Geometria", "Materiais", "Parâmetros geotécnicos"], [
        f"B x L x h = {g.B:.3f} x {g.L:.3f} x {g.h:.3f} m\nPilar = {g.bx:.3f} x {g.ly:.3f} m\n"         f"Centro do pilar X/Y = {g.column_offset_x:+.3f} / {g.column_offset_y:+.3f} m\n" f"Implantacao fixa: {position_constraint_label(g)}\n"         f"Balanços esq./dir. = {column_edge_distances(g)['left']:.3f} / {column_edge_distances(g)['right']:.3f} m\n"         f"Balanços inf./sup. = {column_edge_distances(g)['bottom']:.3f} / {column_edge_distances(g)['top']:.3f} m\n"         f"Profundidade D = {g.D:.3f} m\nc_nom = {g.c_nom*1000:.0f} mm",
        f"fck = {m.fck:.1f} MPa\nfyk = {m.fyk:.1f} MPa\ngamma_c = {m.gamma_c:.2f}\ngamma_s = {m.gamma_s:.2f}",
        soil_report,
    ]]
    # As células são parágrafos com quebra de linha: ReportLab não quebra
    # strings simples, que anteriormente se sobrepunham entre colunas.
    data_cell_style=ParagraphStyle('FootingsDataCellV148',parent=styles['BodyText'],
        fontName=fonts['regular'],fontSize=6.9,leading=9.0,spaceAfter=0)
    data_head_style=ParagraphStyle('FootingsDataHeaderV148',parent=data_cell_style,
        fontName=fonts['bold'],fontSize=7.3,leading=9.4)
    data_paragraphs=[[Paragraph(html.escape(str(value)).replace('\n','<br/>'),
                        data_head_style if index==0 else data_cell_style)
                      for value in row] for index,row in enumerate(data)]
    t = Table(data_paragraphs, colWidths=[85*mm]*3)
    t.setStyle(TableStyle([
        ("GRID",(0,0),(-1,-1),0.5,colors.grey), ("BACKGROUND",(0,0),(-1,0),colors.HexColor("#e8edf2")),
        ("VALIGN",(0,0),(-1,-1),"TOP"), ("FONTNAME",(0,0),(-1,-1),fonts["regular"]),
        ("FONTNAME",(0,0),(-1,0),fonts["bold"]), ("FONTSIZE",(0,0),(-1,-1),7.5),
    ]))
    story.extend([t, Spacer(1,6*mm), Paragraph("Verificações regulamentares", styles["Heading2"])])
    # As células da tabela devem quebrar linhas dentro das colunas. Strings longas
    # em tabelas ReportLab não quebram automaticamente, sobrepondo outras células.
    cell_style=ParagraphStyle("CalcCell",parent=styles["BodyText"],
                              fontName=fonts["regular"],fontSize=6.0,leading=7.6,spaceAfter=0)
    header_style=ParagraphStyle("CalcHeader",parent=cell_style,fontName=fonts["bold"],
                                fontSize=6.1,leading=8.0)
    table_text=[["Grupo", "Verificação", "Valor atuante", "Resistência/limite", "Utilização", "Resultado", "Referência"]]
    report_checks=_simplified_report_checks(result)
    for c in report_checks:
        table_text.append([c.group, c.name, f"{fmt(c.value)} {c.unit}", f"{fmt(c.limit)} {c.unit}", fmt(c.utilization,3), c.status, c.reference])
    rows=[[Paragraph(html.escape(str(value)),header_style if idx==0 else cell_style)
           for value in row] for idx,row in enumerate(table_text)]
    table = Table(rows, repeatRows=1, colWidths=[35*mm,70*mm,29*mm,30*mm,19*mm,24*mm,41*mm])
    style = [
        ("GRID",(0,0),(-1,-1),0.35,colors.grey), ("BACKGROUND",(0,0),(-1,0),colors.HexColor("#e8edf2")),
        ("FONTNAME",(0,0),(-1,-1),fonts["regular"]), ("FONTNAME",(0,0),(-1,0),fonts["bold"]),
        ("FONTSIZE",(0,0),(-1,-1),6.1), ("VALIGN",(0,0),(-1,-1),"TOP"),
    ]
    for i, c in enumerate(report_checks, start=1):
        bg = colors.HexColor("#d9ead3") if c.status == "OK" else colors.HexColor("#f4cccc") if c.status == "NÃO OK" else colors.HexColor("#eef3f8") if c.status == "INFORMATIVO" else colors.HexColor("#fff2cc")
        style.append(("BACKGROUND",(5,i),(5,i),bg))
    table.setStyle(TableStyle(style))
    story.extend([table, Spacer(1, 5*mm), Paragraph("Armaduras e observações técnicas", styles["Heading2"])])
    reinforcement_lines = []
    for key, label in (("x", "Inferior - direção x"), ("y", "Inferior - direção y"), ("x_top", "Superior - direção x"), ("y_top", "Superior - direção y")):
        if key not in result.reinforcement:
            continue
        r = result.reinforcement[key]
        reinforcement_lines.append(
            f"{label}: MEd={r.MEd_kNm_per_m:.2f} kN.m/m; As,dim={r.As_design_mm2_per_m:.0f} mm2/m; "
            f"adotar Ø{r.diameter_mm} // {r.spacing_mm} mm (As,prov={r.As_provided_mm2_per_m:.0f} mm2/m)."
        )
    story.append(Paragraph("<br/>".join(reinforcement_lines), styles["BodyText"]))
    transverse=_governing_transverse_reinforcement(result)
    if transverse.get("required"):
        story.append(Spacer(1,3*mm))
        story.append(Paragraph("Armadura transversal de punçoamento", styles["Heading3"]))
        if transverse.get("standard_solution_available"):
            story.append(Paragraph(
                f"Proposta: Ø{transverse['diameter_mm']} a cada {transverse['tangential_spacing_mm']/10:g} cm no contorno; "
                f"{transverse['bars_per_perimeter']} ramos por perímetro; espaçamento radial "
                f"{transverse['radial_spacing_mm']/10:g} cm; mínimo de {transverse['number_of_perimeters']} perímetros. "
                f"Asw,prov={transverse['Asw_provided_mm2_per_perimeter']:.0f} mm2/perímetro; "
                f"uout,ef requerido ≈ {transverse.get('uout_eff_required_m',0):.3f} m. "
                "Confirmar a realização geométrica do perímetro exterior e a pormenorização final.", styles["BodyText"]
            ))
        else:
            story.append(Paragraph(html.escape(str(transverse.get("reason","Sem solução no catálogo adotado."))), styles["BodyText"]))
    story.append(Spacer(1,4*mm)); story.append(Paragraph("Advertências técnicas", styles["Heading3"]))
    for w in summarized_technical_warnings(result.warnings):
        story.append(Paragraph(f"- {html.escape(w)}", styles["BodyText"]))
    story.append(Spacer(1,3*mm)); story.append(Paragraph("Hipóteses de cálculo e âmbito de aplicação", styles["Heading3"]))
    for a in result.assumptions:
        story.append(Paragraph(f"- {html.escape(a)}", styles["BodyText"]))
    story.append(Spacer(1,4*mm))
    story.append(Paragraph(
        "A memória de cálculo integral, com dados de entrada, resultados intermédios, coeficientes e rastreabilidade das combinações, é disponibilizada pela exportação XLSX. Os resultados devem ser revistos por técnico habilitado.",
        styles["BodyText"],
    ))
    doc.build(story, onFirstPage=page_footer, onLaterPages=page_footer)


def _xlsx_scalar(value: Any) -> Any:
    """Converte valores do motor para tipos suportados pelo Excel."""
    if isinstance(value, np.generic):
        value = value.item()
    if isinstance(value, float):
        if math.isnan(value):
            return "NaN"
        if math.isinf(value):
            return "INF" if value > 0 else "-INF"
    if isinstance(value, (str, int, float, bool, datetime)) or value is None:
        return value
    if isinstance(value, Path):
        return str(value)
    return json.dumps(_json_ready(value), ensure_ascii=False, sort_keys=True)


def _json_ready(value: Any) -> Any:
    if isinstance(value, np.generic):
        return value.item()
    if isinstance(value, float) and not math.isfinite(value):
        return "INF" if value > 0 else "-INF" if value < 0 else "NaN"
    if isinstance(value, dict):
        return {str(k): _json_ready(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_json_ready(v) for v in value]
    if hasattr(value, "__dataclass_fields__"):
        return _json_ready(asdict(value))
    if isinstance(value, Path):
        return str(value)
    return value


def _flatten_for_xlsx(value: Any, prefix: str = "") -> Iterable[Tuple[str, Any]]:
    """Transforma estruturas aninhadas em pares caminho-valor sem omitir resultados intermédios."""
    if hasattr(value, "__dataclass_fields__"):
        value = asdict(value)
    if isinstance(value, dict):
        if not value:
            yield prefix, "{}"
        for key, item in value.items():
            path = f"{prefix}.{key}" if prefix else str(key)
            yield from _flatten_for_xlsx(item, path)
    elif isinstance(value, (list, tuple)):
        if not value:
            yield prefix, "[]"
        for index, item in enumerate(value):
            path = f"{prefix}[{index}]"
            yield from _flatten_for_xlsx(item, path)
    else:
        yield prefix, _xlsx_scalar(value)


def export_xlsx(result: CalculationResult, path: str) -> None:
    """Exporta a memória de cálculo integral em formato XLSX."""
    try:
        from openpyxl import Workbook
        from openpyxl.styles import Alignment, Border, Font, PatternFill, Side
        from openpyxl.utils import get_column_letter
    except ImportError as exc:  # pragma: no cover
        raise CalculationError("A exportação XLSX requer a biblioteca openpyxl. Execute: pip install openpyxl") from exc

    wb = Workbook()
    wb.remove(wb.active)
    wb.properties.creator = result.project.author
    wb.properties.title = f"{APP_NAME} - Memória de cálculo - {result.project.project_name}"
    wb.properties.subject = "Memória de cálculo integral de sapata isolada"
    wb.properties.description = f"Fundação: {result.project.foundation_name or 'Não designada'}. Gerado pelo {APP_NAME} {VERSION}."
    wb.properties.keywords = "EC7, EC2, sapata isolada, fundações superficiais"
    wb.calculation.fullCalcOnLoad = True
    wb.calculation.forceFullCalc = True
    wb.calculation.calcMode = "auto"

    font_body = Font(name="Courier New", size=10)
    font_header = Font(name="Courier New", size=10, bold=True, color="FFFFFF")
    font_subheader = Font(name="Courier New", size=10, bold=True, color="1F2937")
    font_title = Font(name="Courier New", size=14, bold=True, color="1F2937")
    fill_header = PatternFill("solid", fgColor="1F4E78")
    fill_subheader = PatternFill("solid", fgColor="DCE6F1")
    fill_ok = PatternFill("solid", fgColor="D9EAD3")
    fill_fail = PatternFill("solid", fgColor="F4CCCC")
    fill_review = PatternFill("solid", fgColor="FFF2CC")
    fill_info = PatternFill("solid", fgColor="EEF3F8")
    thin = Side(style="thin", color="AAB2BD")
    border = Border(left=thin, right=thin, top=thin, bottom=thin)

    def apply_sheet_style(ws: Any, freeze: Optional[str] = None, auto_filter: Optional[str] = None) -> None:
        if freeze:
            ws.freeze_panes = freeze
        if auto_filter:
            ws.auto_filter.ref = auto_filter
        ws.sheet_view.showGridLines = False
        ws.page_setup.orientation = "landscape"
        ws.page_setup.fitToWidth = 1
        ws.page_setup.fitToHeight = 0
        ws.sheet_properties.pageSetUpPr.fitToPage = True
        # max_row/max_column are linear in populated cells; never inside column loops.
        from openpyxl.cell.cell import MergedCell
        alignment=Alignment(vertical="top", wrap_text=True)
        last_col=ws.max_column
        widths=[10]*(last_col+1)
        for cell in ws._cells.values():
            if isinstance(cell,MergedCell) or cell.value is None:
                continue
            if not cell.has_style or cell.font.name != "Courier New":
                cell.font=font_body
            cell.alignment=alignment
            if isinstance(cell.value,float): cell.number_format="0.000000"
            if cell.row<=300:
                widths[cell.column]=max(widths[cell.column],min(48,len(str(cell.value))+2))
        for col in range(1,last_col+1):
            ws.column_dimensions[get_column_letter(col)].width=widths[col]
        ws.print_title_rows = "1:1"

    def title_row(ws: Any, title: str, last_col: int) -> None:
        ws.merge_cells(start_row=1, start_column=1, end_row=1, end_column=max(1, last_col))
        c = ws.cell(1, 1, title)
        c.font = font_title
        c.fill = fill_subheader
        c.alignment = Alignment(horizontal="left", vertical="center")
        ws.row_dimensions[1].height = 24

    def header_row(ws: Any, row: int, headers: Sequence[str]) -> None:
        for col, value in enumerate(headers, 1):
            c = ws.cell(row, col, value)
            c.font = font_header
            c.fill = fill_header
            c.border = border
            c.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
        ws.row_dimensions[row].height = 28

    def write_records_sheet(name: str, title: str, records: Sequence[Dict[str, Any]]) -> Any:
        ws = wb.create_sheet(name)
        flat_records: List[Dict[str, Any]] = []
        keys: List[str] = []
        for record in records:
            flat: Dict[str, Any] = {}
            for key, value in record.items():
                if isinstance(value, dict):
                    for subkey, subvalue in _flatten_for_xlsx(value, str(key)):
                        flat[subkey] = subvalue
                elif isinstance(value, (list, tuple)):
                    flat[str(key)] = _xlsx_scalar(value)
                else:
                    flat[str(key)] = _xlsx_scalar(value)
            flat_records.append(flat)
            for key in flat:
                if key not in keys:
                    keys.append(key)
        if not keys:
            keys = ["Informação"]
            flat_records = [{"Informação": "Sem resultados."}]
        title_row(ws, title, len(keys))
        header_row(ws, 3, keys)
        for r_idx, record in enumerate(flat_records, 4):
            for c_idx, key in enumerate(keys, 1):
                cell = ws.cell(r_idx, c_idx, record.get(key))
                cell.font = font_body
                cell.border = border
                if isinstance(cell.value, (int, float)):
                    cell.number_format = "0.000000"
        apply_sheet_style(ws, "A4", f"A3:{get_column_letter(len(keys))}{max(3, ws.max_row)}")
        return ws

    stream_specs=[]
    def streamed_sheet(name,title,headers,rows,widths):
        ws=wb.create_sheet(name);ncols=len(headers)
        title_row(ws,title,ncols);header_row(ws,3,headers)
        # A quarta linha é apenas um molde de estilos OOXML, substituída
        # pelos dados na escrita sequencial. Não aparece no ficheiro final.
        for col,val in enumerate(('texto',1.25),1):
            c=ws.cell(4,col,val);c.font=font_body;c.border=border
        apply_sheet_style(ws,'A4',f'A3:{get_column_letter(ncols)}4')
        for col,w in enumerate(widths,1):ws.column_dimensions[get_column_letter(col)].width=w
        stream_specs.append((ws,rows,ncols,ws.cell(4,1).style_id,ws.cell(4,2).style_id))
        return ws

    # 1 - Resumo.
    ws = wb.create_sheet("Resumo")
    title_row(ws, "FootingsEC7 - Memória de cálculo integral", 8)
    metadata = [
        ("Projeto", result.project.project_name), ("Fundação", result.project.foundation_name or "Não designada"), ("Autor", result.project.author),
        ("Data de cálculo", result.calculated_at), ("Versão do programa", VERSION),
        ("Resultado global", result.overall_status),
        ("Fonte das reações", result.project.reaction_table.source_name or "Introdução manual"),
        ("Nó analisado", result.project.reaction_table.selected_node or "-"),
    ]
    for idx, (label, value) in enumerate(metadata, 3):
        ws.cell(idx, 1, label).font = font_subheader
        ws.cell(idx, 2, _xlsx_scalar(value)).font = font_body
    ws["D3"] = "Contagem das verificações"
    ws["D3"].font = font_subheader
    ws["D4"] = "OK"; ws["E4"] = '=COUNTIF(Verificacoes!H:H,"OK")'
    ws["D5"] = "NÃO OK"; ws["E5"] = '=COUNTIF(Verificacoes!H:H,"NÃO OK")'
    ws["D6"] = "VERIFICAR"; ws["E6"] = '=COUNTIF(Verificacoes!H:H,"VERIFICAR")'
    g, m, s = result.project.geometry, result.project.materials, result.project.soil
    summary_values = [
        ("B", g.B, "m"), ("L", g.L, "m"), ("h", g.h, "m"), ("Profundidade D", g.D, "m"),
        ("Pilar bx", g.bx, "m"), ("Pilar ly", g.ly, "m"), ("fck", m.fck, "MPa"), ("fyk", m.fyk, "MPa"),
        *(([("Método", "Tensão limite ELS", ""),("σadm",s.sigma_adm_kpa,"kPa"),("Tipo de σadm",s.sigma_adm_type,"")]+([("Hipótese ELU",estimated_elu_note(s),"")] if is_estimated_elu(s) else [])
             if is_sls_limit(s) else
             [("Método","Tensão limite ELU",""),("qRd",s.q_rd_kpa,"kPa"),("Âmbito de qRd",s.q_rd_scope,"")]
             if is_uls_limit(s) else
             [("Método","Analítico EC7",""),("phi'k",s.phi_k_deg,"graus"),("c'k",s.c_k,"kPa"),("cu,k",s.cu_k,"kPa")])) ,
        ("Assentamento máximo", result.settlement.get("maximum_mm") if result.settlement.get("computed") else None, "mm"),
    ]
    header_row(ws, 12, ["Parâmetro", "Valor", "Unidade"])
    for row, (label, value, unit) in enumerate(summary_values, 13):
        ws.cell(row, 1, label); ws.cell(row, 2, _xlsx_scalar(value)); ws.cell(row, 3, unit)
        for col in range(1, 4): ws.cell(row, col).border = border; ws.cell(row, col).font = font_body
    ws["A27"] = "Conteúdo do ficheiro"
    ws["A27"].font = font_subheader
    ws["A28"] = "As folhas seguintes apresentam os dados de entrada, reações, coeficientes do contacto, verificações EC7/EC2, perfis de esforços, assentamentos por subcamada, advertências, hipóteses e uma listagem integral dos resultados internos do motor."
    ws.merge_cells("A28:H30")
    apply_sheet_style(ws, "A12")

    # 2 - Dados de entrada completos.
    ws = wb.create_sheet("Dados_Entrada")
    title_row(ws, "Dados de entrada do projeto", 4)
    header_row(ws, 3, ["Grupo", "Parâmetro", "Valor", "Observação/unidade"])
    input_rows: List[Tuple[str, str, Any, str]] = []
    sections = [
        ("Projeto", {"project_name": result.project.project_name, "foundation_name": result.project.foundation_name, "author": result.project.author, "notes": result.project.notes}),
        ("Geometria", asdict(result.project.geometry)), ("Materiais", asdict(result.project.materials)),
        ("Terreno", asdict(result.project.soil)),
        ("Ações manuais C1", asdict(result.project.actions_c1)), ("Ações manuais C2", asdict(result.project.actions_c2)),
        ("Ações manuais ELS", asdict(result.project.actions_sls)),
        ("Configuração das reações", {k: v for k, v in asdict(result.project.reaction_table).items() if k != "rows"}),
    ]
    for section, data in sections:
        for path_key, value in _flatten_for_xlsx(data):
            input_rows.append((section, path_key, value, ""))
    for idx, layer in enumerate(result.project.layers, 1):
        for key, value in asdict(layer).items():
            input_rows.append((f"Camada {idx}", key, _xlsx_scalar(value), ""))
    for row, values in enumerate(input_rows, 4):
        for col, value in enumerate(values, 1):
            ws.cell(row, col, value); ws.cell(row, col).font = font_body; ws.cell(row, col).border = border
    apply_sheet_style(ws, "A4", f"A3:D{ws.max_row}")

    # 3 - Reações e classificação das combinações.
    ws = wb.create_sheet("Reacoes")
    title_row(ws, "Reações importadas e classificação das combinações", 13)
    cfg = result.project.reaction_table
    config_rows = [
        ("Fonte", cfg.source_name or "Introdução manual"), ("Nó selecionado", cfg.selected_node or "-"),
        ("ELS característica", cfg.sls_cases), ("ELS frequente", cfg.sls_frequent_cases),
        ("ELS quase permanente", cfg.sls_quasi_permanent_cases), ("DA1-C1", cfg.c1_cases),
        ("DA1-C2", cfg.c2_cases), ("Convenção FZ", cfg.fz_compression_sign), ("Modo EC7", cfg.ec7_mode),
    ]
    for row, (label, value) in enumerate(config_rows, 3):
        ws.cell(row, 1, label).font = font_subheader; ws.cell(row, 2, value).font = font_body
    table_start = 13
    headers = ["Ativa", "Nó", "Caso", "Designação", "FX [kN]", "FY [kN]", "FZ [kN]", "MX [kN.m]", "MY [kN.m]", "MZ [kN.m]", "Selecionada", "Classificação", "Observação"]
    header_row(ws, table_start, headers)
    ids_char = parse_case_spec(cfg.sls_cases); ids_freq = parse_case_spec(cfg.sls_frequent_cases); ids_qp = parse_case_spec(cfg.sls_quasi_permanent_cases)
    ids_c1 = parse_case_spec(cfg.c1_cases); ids_c2 = parse_case_spec(cfg.c2_cases)
    source_rows = cfg.rows if cfg.rows else [
        ReactionRow("manual", "C1", "DA1 - Combinação 1", FZ=result.project.actions_c1.N, FX=result.project.actions_c1.Hx, FY=result.project.actions_c1.Hy, MX=result.project.actions_c1.Mx, MY=result.project.actions_c1.My, MZ=result.project.actions_c1.Mz),
        ReactionRow("manual", "C2", "DA1 - Combinação 2", FZ=result.project.actions_c2.N, FX=result.project.actions_c2.Hx, FY=result.project.actions_c2.Hy, MX=result.project.actions_c2.Mx, MY=result.project.actions_c2.My, MZ=result.project.actions_c2.Mz),
        ReactionRow("manual", "ELS", "Estado limite de utilização", FZ=result.project.actions_sls.N, FX=result.project.actions_sls.Hx, FY=result.project.actions_sls.Hy, MX=result.project.actions_sls.Mx, MY=result.project.actions_sls.My, MZ=result.project.actions_sls.Mz),
    ]
    for idx, row_data in enumerate(source_rows, table_start + 1):
        selected = (not cfg.selected_node) or row_data.node == cfg.selected_node
        if row_data.case in ids_qp: classification = "ELS quase permanente"
        elif row_data.case in ids_freq: classification = "ELS frequente"
        elif row_data.case in ids_char: classification = "ELS característica"
        elif row_data.case in ids_c1: classification = "ELU DA1-C1"
        elif row_data.case in ids_c2: classification = "ELU DA1-C2"
        elif cfg.rows and cfg.ec7_mode == "all_both": classification = "ELU genérica — aproximação C1/M1 + C2/M2"
        elif not cfg.rows: classification = row_data.case
        else: classification = "ELU não classificada explicitamente"
        values = [row_data.active, row_data.node, row_data.case, row_data.label, row_data.FX, row_data.FY, row_data.FZ, row_data.MX, row_data.MY, row_data.MZ, selected, classification, ""]
        for col, value in enumerate(values, 1):
            ws.cell(idx, col, _xlsx_scalar(value)); ws.cell(idx, col).font = font_body; ws.cell(idx, col).border = border
    apply_sheet_style(ws, f"A{table_start+1}", f"A{table_start}:M{ws.max_row}")

    # 4 - Contactos e pontos de controlo.
    ws = wb.create_sheet("Contactos")
    headers = ["Combinação", "V [kN]", "Mx [kN.m]", "My [kN.m]", "ex=My/V [m]", "ey=Mx/V [m]", "a [kPa]", "b [kPa/m]", "c [kPa/m]", "qmin [kPa]", "qmax [kPa]", "Área contacto [m²]", "Rácio contacto", "Contacto integral", "x_R [m]", "y_R [m]", "q(x_R,y_R) [kPa]", "Iterações", "Resíduo", "Erro V [kN]", "Erro Mx [kN.m]", "Erro My [kN.m]", "q_LL", "q_LR", "q_UR", "q_UL", "Polígono de contacto", "Lei de pressão"]
    title_row(ws, "Equilíbrio e distribuição das pressões de contacto", len(headers))
    header_row(ws, 3, headers)
    contact_rows_map: Dict[str, int] = {}
    for row_idx, (key, c) in enumerate(result.contacts.items(), 4):
        contact_rows_map[key] = row_idx
        vals = [key, c.V, c.Mx, c.My, None, None, c.a, c.b, c.c, c.q_min, c.q_max, c.contact_area, c.contact_ratio, c.full_contact, c.centroid_x_m, c.centroid_y_m, None, c.iterations, c.residual_norm, c.equilibrium_force_error_kN, c.equilibrium_mx_error_kNm, c.equilibrium_my_error_kNm, c.q_corners.get("LL"), c.q_corners.get("LR"), c.q_corners.get("UR"), c.q_corners.get("UL"), _xlsx_scalar(c.contact_polygon), "q(x,y)=MAX(0;a+b*x+c*y)"]
        for col, value in enumerate(vals, 1):
            ws.cell(row_idx, col, _xlsx_scalar(value)); ws.cell(row_idx, col).font = font_body; ws.cell(row_idx, col).border = border
        ws.cell(row_idx, 5, f'=IF(B{row_idx}=0,"",D{row_idx}/B{row_idx})')
        ws.cell(row_idx, 6, f'=IF(B{row_idx}=0,"",C{row_idx}/B{row_idx})')
        ws.cell(row_idx, 17, f'=MAX(0,G{row_idx}+H{row_idx}*O{row_idx}+I{row_idx}*P{row_idx})')
        ws.cell(row_idx, 13).number_format = "0.00%"
    apply_sheet_style(ws, "A4", f"A3:AB{ws.max_row}")

    ws = wb.create_sheet("Pontos_Pressao")
    title_row(ws, "Pontos de controlo da lei de pressão", 6)
    header_row(ws, 3, ["Combinação", "Ponto", "x [m]", "y [m]", "q [kPa] - fórmula Excel", "Observação"])
    point_defs = [
        ("Centro", 0.0, 0.0), ("Meio esquerdo", -g.B/2, 0.0), ("Meio direito", g.B/2, 0.0),
        ("Meio inferior", 0.0, -g.L/2), ("Meio superior", 0.0, g.L/2),
        ("Canto LL", -g.B/2, -g.L/2), ("Canto LR", g.B/2, -g.L/2),
        ("Canto UR", g.B/2, g.L/2), ("Canto UL", -g.B/2, g.L/2),
    ]
    out_row = 4
    for key, contact_row in contact_rows_map.items():
        for point_name, x, y in point_defs:
            ws.cell(out_row, 1, key); ws.cell(out_row, 2, point_name); ws.cell(out_row, 3, x); ws.cell(out_row, 4, y)
            ws.cell(out_row, 5, f'=MAX(0,Contactos!$G${contact_row}+Contactos!$H${contact_row}*C{out_row}+Contactos!$I${contact_row}*D{out_row})')
            ws.cell(out_row, 6, "Avaliação direta de q(x,y)=MAX(0;a+b*x+c*y).")
            for col in range(1, 7): ws.cell(out_row, col).font = font_body; ws.cell(out_row, col).border = border
            out_row += 1
    apply_sheet_style(ws, "A4", f"A3:F{ws.max_row}")

    # 5 - Verificações.
    ws = wb.create_sheet("Verificacoes")
    headers = ["Grupo", "Verificação", "Valor atuante", "Resistência/limite", "Unidade", "Utilização - motor", "Utilização - Excel", "Resultado", "Referência", "Observação"]
    title_row(ws, "Verificações regulamentares", len(headers)); header_row(ws, 3, headers)
    for row_idx, check in enumerate(result.checks, 4):
        values = [check.group, check.name, check.value, check.limit, check.unit, check.utilization, None, check.status, check.reference, check.note]
        for col, value in enumerate(values, 1):
            ws.cell(row_idx, col, _xlsx_scalar(value)); ws.cell(row_idx, col).font = font_body; ws.cell(row_idx, col).border = border
        ws.cell(row_idx, 7, f'=IF(OR(D{row_idx}=0,NOT(ISNUMBER(C{row_idx})),NOT(ISNUMBER(D{row_idx}))),"",C{row_idx}/D{row_idx})')
        ws.cell(row_idx, 6).number_format = "0.000"
        ws.cell(row_idx, 7).number_format = "0.000"
        status_cell = ws.cell(row_idx, 8)
        status_cell.fill = fill_ok if check.status == "OK" else fill_fail if check.status == "NÃO OK" else fill_info if check.status == "INFORMATIVO" else fill_review
        status_cell.font = Font(name="Courier New", size=10, bold=True)
    apply_sheet_style(ws, "A4", f"A3:J{ws.max_row}")

    # 6 - Armaduras.
    ws = wb.create_sheet("Armaduras")
    headers = ["Direção/zona", "MEd [kN.m/m]", "As,req [mm²/m]", "As,min [mm²/m]", "As,dim [mm²/m]", "Ø [mm]", "s [mm]", "As,prov - motor [mm²/m]", "As,prov - Excel [mm²/m]", "Utilização As", "d [mm]", "z [mm]", "x [mm]", "s,max [mm]"]
    title_row(ws, "Dimensionamento e seleção das armaduras", len(headers)); header_row(ws, 3, headers)
    for row_idx, (key, rebar) in enumerate(result.reinforcement.items(), 4):
        values = [key, rebar.MEd_kNm_per_m, rebar.As_required_mm2_per_m, rebar.As_min_mm2_per_m, rebar.As_design_mm2_per_m, rebar.diameter_mm, rebar.spacing_mm, rebar.As_provided_mm2_per_m, None, None, rebar.d_mm, rebar.z_mm, rebar.x_mm, rebar.max_spacing_mm]
        for col, value in enumerate(values, 1):
            ws.cell(row_idx, col, _xlsx_scalar(value)); ws.cell(row_idx, col).font = font_body; ws.cell(row_idx, col).border = border
        ws.cell(row_idx, 9, f'=PI()*F{row_idx}^2/4*1000/G{row_idx}')
        ws.cell(row_idx, 10, f'=IF(I{row_idx}=0,"",E{row_idx}/I{row_idx})')

    transverse=_governing_transverse_reinforcement(result)
    transverse_title_row=ws.max_row+3
    ws.cell(transverse_title_row,1,"Armadura transversal de punçoamento — combinação condicionante")
    ws.cell(transverse_title_row,1).font=font_subheader
    transverse_header_row=transverse_title_row+1
    transverse_headers=["Necessária", "Solução normalizada", "Asw,req [mm²/perímetro]", "Ø [mm]", "s tangencial nominal [mm]", "s tangencial real [mm]", "Ramos/perímetro", "s radial [mm]", "N.º perímetros", "Asw,prov [mm²/perímetro]", "Utilização Asw", "Observação"]
    header_row(ws,transverse_header_row,transverse_headers)
    transverse_data_row=transverse_header_row+1
    if transverse:
        values=[
            bool(transverse.get("required",False)), bool(transverse.get("standard_solution_available",False)),
            transverse.get("Asw_required_mm2_per_perimeter",0.0), transverse.get("diameter_mm",0),
            transverse.get("tangential_spacing_mm",0), transverse.get("actual_tangential_spacing_mm",0.0),
            transverse.get("bars_per_perimeter",0), transverse.get("radial_spacing_mm",0),
            transverse.get("number_of_perimeters",0), transverse.get("Asw_provided_mm2_per_perimeter",0.0),
            transverse.get("utilization",0.0),
            (f"uout,ef requerido ≈ {transverse.get('uout_eff_required_m',0):.3f} m; confirmar geometria e pormenorização final." if transverse.get("standard_solution_available",False) else transverse.get("reason","Sem solução normalizada.")),
        ]
    else:
        values=[False,True,0.0,0,0,0.0,0,0,0,0.0,0.0,"Armadura transversal de punçoamento não necessária."]
    for col,value in enumerate(values,1):
        ws.cell(transverse_data_row,col,_xlsx_scalar(value)); ws.cell(transverse_data_row,col).font=font_body; ws.cell(transverse_data_row,col).border=border
    ws.cell(transverse_data_row,11).number_format="0.000"
    apply_sheet_style(ws, "A4", f"A3:N{ws.max_row}")

    # 7 e 8 - EC7.
    write_records_sheet("Capacidade_GEO", "Capacidade resistente do terreno ao carregamento", result.bearing)
    write_records_sheet("Deslizamento", "Capacidade resistente ao deslizamento", result.sliding)

    # 9–10: folhas volumosas, integralmente preservadas e escritas em fluxo.
    def structural_rows():
        for group_name,group_value in result.structural.items():
            if isinstance(group_value,dict):
                for case_name,case_value in group_value.items():
                    if isinstance(case_value,(dict,list,tuple)):
                        for path_key,value in _flatten_for_xlsx(case_value):
                            yield (group_name,str(case_name),path_key,_xlsx_scalar(value))
                    else:yield (group_name,str(case_name),"",_xlsx_scalar(case_value))
            else:yield (group_name,None,None,_xlsx_scalar(group_value))
    streamed_sheet("Calculos_EC2","Resultados estruturais e valores intermédios",
        ["Grupo","Caso","Caminho do resultado","Valor"],structural_rows(),[30,30,48,30])
    def moment_rows():
        found=False
        for case,moments in result.structural.get("moments",{}).items():
            for profile_name,points in moments.get("profiles",{}).items():
                for point in points:
                    found=True
                    yield tuple(_xlsx_scalar(v) for v in (case,profile_name,point.get("coord_m"),point.get("moment_kNm_m")))
        if not found:yield ("Sem perfis disponíveis.",None,None,None)
    streamed_sheet("Perfis_Momentos","Perfis de momentos fletores por faixa",
        ["Caso","Perfil","Coordenada [m]","Momento [kN.m/m]"],moment_rows(),[30,32,24,24])

    # 11 e 12 - Assentamentos e subcamadas.
    ws = wb.create_sheet("Assentamentos")
    title_row(ws, "Resultados dos assentamentos", 7)
    header_row(ws, 3, ["Combinação", "Ponto", "x [m]", "y [m]", "Assentamento [mm]", "Rácio final Δσ/σ'v0", "Método/observação"])
    settlement_cases: Dict[str, Any] = result.settlement.get("by_case", {}) if isinstance(result.settlement, dict) else {}
    if not settlement_cases:
        settlement_cases = {str(result.settlement.get("governing_case", "ELS")): result.settlement}
    row_idx = 4
    for case, settlement_data in settlement_cases.items():
        for point in settlement_data.get("points", []) if isinstance(settlement_data, dict) else []:
            values = [case, point.get("label"), point.get("x_m"), point.get("y_m"), point.get("settlement_mm"), point.get("last_stress_ratio"), settlement_data.get("method", "")]
            for col, value in enumerate(values, 1):
                ws.cell(row_idx, col, _xlsx_scalar(value)); ws.cell(row_idx, col).font = font_body; ws.cell(row_idx, col).border = border
            row_idx += 1
    if row_idx == 4:
        ws.cell(4, 1, result.settlement.get("reason", "Assentamentos não calculados."))
    apply_sheet_style(ws, "A4", f"A3:G{ws.max_row}")

    ws = wb.create_sheet("Subcamadas")
    title_row(ws, "Integração dos assentamentos por subcamadas", 10)
    header_row(ws, 3, ["Combinação", "Ponto", "Camada", "z médio [m]", "Δz [m]", "Δσz [kPa]", "σ'v0 [kPa]", "Δσ/σ'v0", "Extensão", "Parcela de assentamento [mm]"])
    row_idx = 4
    for case, settlement_data in settlement_cases.items():
        for point in settlement_data.get("points", []) if isinstance(settlement_data, dict) else []:
            for layer in point.get("layers", []):
                values = [case, point.get("label"), layer.get("layer"), layer.get("z_mid_m"), layer.get("dz_m"), layer.get("delta_sigma_kPa"), layer.get("sigma_v0_eff_kPa"), layer.get("stress_ratio"), layer.get("strain"), layer.get("settlement_mm")]
                for col, value in enumerate(values, 1):
                    ws.cell(row_idx, col, _xlsx_scalar(value)); ws.cell(row_idx, col).font = font_body; ws.cell(row_idx, col).border = border
                row_idx += 1
    if row_idx == 4:
        ws.cell(4, 1, "Sem resultados por subcamada.")
    apply_sheet_style(ws, "A4", f"A3:J{ws.max_row}")

    # 13 - Metodologia e fórmulas principais.
    ws = wb.create_sheet("Metodologia")
    title_row(ws, "Metodologia e fórmulas principais", 4)
    header_row(ws, 3, ["Tema", "Expressão/critério", "Aplicação no programa", "Referência"])
    methodology = [
        ("Contacto sem tração", "q(x,y)=MAX(0; a+b*x+c*y)", "a, b e c são determinados para equilibrar V, Mx e My.", "Equilíbrio estático / modelo de base rígida"),
        ("Excentricidades", "ex=My/V; ey=Mx/V", "Determinação da posição da resultante e das dimensões efetivas.", "NP EN 1997-1, 6.5"),
        ("Área efetiva", "B'=B-2|ex|; L'=L-2|ey|; A'=B'*L'", "Utilizada na resistência do terreno ao carregamento.", "NP EN 1997-1, Anexo D"),
        ("Fatores de capacidade", "Nq=e^(π tanφ)*tan²(45°+φ/2); Nc=(Nq-1)cotφ; Nγ=2(Nq-1)tanφ", "Condições drenadas.", "NP EN 1997-1, Anexo D"),
        ("Deslizamento drenado", "Rd=V'd*tanδd", "A resistência passiva só é incluída quando expressamente ativada.", "NP EN 1997-1, 6.5.3"),
        ("Armadura de flexão", "As=MEd/(z*fyd), com verificação de As,min", "Dimensionamento por metro e seleção de diâmetro/espaçamento.", "NP EN 1992-1-1, 6.1 e 9.8.2"),
        ("Corte unidirecional", "vEd=VEd/(b*d) <= vRd,c", "Verificação em ambos os lados e nas duas direções.", "NP EN 1992-1-1, 6.2.2"),
        ("Punçoamento", "vEd=β*VEd/(u*d)", "Pesquisa de vários perímetros de controlo e verificação de vRd,c/vRd,max.", "NP EN 1992-1-1, 6.4"),
        ("Assentamento", "s=Σ(Δσz/Eoed)*Δz", "Integração por subcamadas com tensões de Boussinesq.", "NP EN 1997-1, Anexo F"),
    ]
    for row_idx, values in enumerate(methodology, 4):
        for col, value in enumerate(values, 1):
            ws.cell(row_idx, col, value); ws.cell(row_idx, col).font = font_body; ws.cell(row_idx, col).border = border
    apply_sheet_style(ws, "A4", f"A3:D{ws.max_row}")

    # 14 - Advertências e hipóteses.
    ws = wb.create_sheet("Avisos_Hipoteses")
    title_row(ws, "Advertências técnicas e hipóteses de cálculo", 3)
    header_row(ws, 3, ["Tipo", "N.º", "Texto"])
    row_idx = 4
    for idx, warning in enumerate(result.warnings, 1):
        for col, value in enumerate(["Advertência", idx, warning], 1):
            ws.cell(row_idx, col, value); ws.cell(row_idx, col).font = font_body; ws.cell(row_idx, col).border = border
        row_idx += 1
    for idx, assumption in enumerate(result.assumptions, 1):
        for col, value in enumerate(["Hipótese/âmbito", idx, assumption], 1):
            ws.cell(row_idx, col, value); ws.cell(row_idx, col).font = font_body; ws.cell(row_idx, col).border = border
        row_idx += 1
    if row_idx == 4:
        ws.cell(4, 1, "Informação"); ws.cell(4, 3, "Sem advertências ou hipóteses registadas.")
    apply_sheet_style(ws, "A4", f"A3:C{ws.max_row}")

    # 15 - Listagem integral para auditabilidade e regressão.
    raw_sections = {
        "project": result.project, "contacts": result.contacts, "bearing": result.bearing,
        "sliding": result.sliding, "checks": result.checks, "reinforcement": result.reinforcement,
        "structural": result.structural, "settlement": result.settlement,
        "warnings": result.warnings, "assumptions": result.assumptions,
    }
    def raw_rows():
        for section,section_value in raw_sections.items():
            for path_key,value in _flatten_for_xlsx(section_value):
                yield (section,path_key,_xlsx_scalar(value))
    streamed_sheet("Dados_Brutos","Listagem integral dos dados e resultados internos",
        ["Secção","Caminho","Valor"],raw_rows(),[22,70,40])

    # Ajustes finais e formatação de números.
    for ws in wb.worksheets:
        ws.oddFooter.left.text = APP_NAME
        ws.oddFooter.right.text = result.calculated_at
        ws.oddFooter.center.size = 8
        ws.oddFooter.center.font = "Courier New"

    try:
        from .xlsx_stream import save_streamed_workbook
        save_streamed_workbook(wb,path,stream_specs)
    except PermissionError as exc:
        raise CalculationError("Não foi possível guardar o ficheiro XLSX. Confirme se o ficheiro não está aberto no Excel.") from exc


# -----------------------------------------------------------------------------
# Auto-dimensionamento
# -----------------------------------------------------------------------------




# -----------------------------------------------------------------------------
# Motor consolidado — estas definições substituem as versões anteriores
# -----------------------------------------------------------------------------


