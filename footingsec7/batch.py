"""FootingsEC7: módulo batch (v1.14.0)."""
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
from .soil_limit import is_limit, is_sls_limit, is_uls_limit, limit_description, is_estimated_elu, estimated_elu_note
from .data import tk, ttk, filedialog, messagebox, simpledialog

from .data import APP_NAME, CalculationError, CalculationResult, Geometry, ProjectData, ReactionRow, VERSION
from .reports import _flatten_for_xlsx, _json_ready, _xlsx_scalar, export_pdf, export_xlsx, fmt, result_to_html
from .foundation import apply_column_position, capture_column_position, column_edge_distances, position_constraint_label
from .calc import calculate_project, validate_project, validate_reaction_classification
from .inputs import reaction_to_action, round_up

def comparable_calculation_inputs(p: ProjectData) -> Dict[str, Any]:
    """Campos que alteram os resultados, sem opções de lote meramente administrativas."""
    data={name:asdict(getattr(p,name)) for name in
          ("geometry","materials","soil","actions_c1","actions_c2","actions_sls","reaction_table")}
    data["layers"]=[asdict(layer) for layer in p.layers]
    return data


def results_match_project(result: CalculationResult, current: ProjectData, batch: bool = False) -> bool:
    """Impede reutilização de resultados quando se modificam parâmetros na interface."""
    if batch:
        node=str(result.project.reaction_table.selected_node)
        try:
            current=node_project_from_batch(current,node)
        except (CalculationError,KeyError,ValueError,TypeError):
            return False
    return comparable_calculation_inputs(result.project)==comparable_calculation_inputs(current)


def batch_matches_project(batch: BatchCalculationResult, current: ProjectData) -> bool:
    previous=ProjectData.from_dict(batch.project.to_dict())
    candidate=ProjectData.from_dict(current.to_dict())
    # Alterar o nó atualmente apresentado na GUI não altera os resultados do lote.
    candidate.reaction_table.selected_node=previous.reaction_table.selected_node
    # Cadastro/nomes são dados de apresentação; sincronizar a planta após o lote
    # não invalida pressões, armaduras ou verificações. A geometria por nó sim.
    candidate.foundation_registry=previous.foundation_registry
    candidate.node_foundation_names=previous.node_foundation_names
    candidate.foundation_name=previous.foundation_name
    return candidate.to_dict()==previous.to_dict()


def available_reaction_nodes(rows: Sequence[ReactionRow]) -> List[str]:
    return sorted({str(row.node) for row in rows}, key=lambda v: (0, int(v)) if v.isdigit() else (1, v))


def parse_node_selection(spec: str, available: Sequence[str]) -> List[str]:
    """Seleção explícita de nós: 1, 3-5, 12 ou TODOS; erro para nó inexistente."""
    nodes = list(available)
    if not nodes:
        raise CalculationError("Não existem nós importados para análise conjunta.")
    text = str(spec).strip()
    if not text:
        raise CalculationError("Indique os nós para o cálculo conjunto (ex.: 1-5, 8), ou selecione TODOS.")
    if text.casefold() in ("*", "todos", "all"):
        return nodes
    wanted = set()
    for part in re.split(r"[,;\s]+", text):
        if not part:continue
        match = re.fullmatch(r"(\d+)\s*-\s*(\d+)", part)
        if match:
            first,last = map(int,match.groups())
            if last<first or last-first>100000:
                raise CalculationError(f"Intervalo de nós inválido: {part}.")
            # Intervalos incluem apenas nós existentes; ausências intermédias são normais.
            selected_range = [n for n in nodes if n.isdigit() and first <= int(n) <= last]
            if not selected_range:
                raise CalculationError(f"Não existem nós no intervalo {part}.")
            wanted.update(selected_range)
        elif re.fullmatch(r"[A-Za-z0-9_.]+", part):
            wanted.add(part)
        else:
            raise CalculationError(f"Identificador de nó inválido: {part}.")
    missing = wanted.difference(nodes)
    if missing:
        raise CalculationError("Nós não encontrados na tabela: " + ", ".join(sorted(missing)))
    return [node for node in nodes if node in wanted]


@dataclass
class BatchCalculationResult:
    project: ProjectData
    nodes: List[str]
    results: Dict[str, CalculationResult] = field(default_factory=dict)
    errors: Dict[str, str] = field(default_factory=dict)

    @property
    def summary_status(self) -> str:
        if is_limit(self.project.soil) and not self.errors and self.results:
            if any(r.overall_status == "NÃO OK" for r in self.results.values()):return "NÃO OK / CONDICIONADO"
            return "VERIFICAR — tensão limite"
        if self.errors or any(r.overall_status == "NÃO OK" for r in self.results.values()):
            return "NÃO OK / INCOMPLETO"
        if any(r.overall_status == "VERIFICAR" for r in self.results.values()):
            return "VERIFICAR"
        return "OK" if self.results else "SEM RESULTADOS"


def node_project_from_batch(project: ProjectData, node: str) -> ProjectData:
    if node not in available_reaction_nodes(project.reaction_table.rows):
        raise CalculationError(f"O nó {node} não existe na tabela de reações.")
    p = ProjectData.from_dict(project.to_dict())
    p.project_name = project.project_name
    p.foundation_name = project.node_foundation_names.get(node) or (
        project.foundation_name if project.reaction_table.selected_node == node else f"Sapata Nó {node}")
    p.reaction_table.selected_node = node
    # Só se entregam ao motor as reações deste nó; reduz a memória e impede mistura de esforços.
    p.reaction_table.rows = [row for row in p.reaction_table.rows if row.node == node]
    overrides = project.node_geometries.get(node, {})
    if overrides:
        allowed = set(asdict(p.geometry)) | {"sigma_adm_kpa", "q_rd_kpa"}
        unknown = set(overrides).difference(allowed)
        if unknown:raise CalculationError(f"Nó {node}: parâmetros não reconhecidos: {', '.join(sorted(unknown))}.")
        for key,val in overrides.items():
            if key in ("sigma_adm_kpa", "q_rd_kpa"):setattr(p.soil,key,float(val))
            else:setattr(p.geometry,key,val)
    return p


def preflight_node_batch(project: ProjectData, nodes: Sequence[str]) -> Dict[str, Dict[str, Any]]:
    """Verifica dados, geometria e classificação sem executar os modelos físicos.

    O resultado pode ser exibido na GUI ou registado em auditorias CLI.
    """
    outcome={}
    for node in dict.fromkeys(str(n) for n in nodes):
        try:
            specific=node_project_from_batch(project,node)
            validate_project(specific)
            cls=validate_reaction_classification(specific.reaction_table.rows,specific.reaction_table)
            rows=[r for r in specific.reaction_table.rows if r.active]
            elu=[r for r in rows if r.case in cls["elu"]]
            sls=[r for r in rows if r.case in cls["sls"]]
            if not any(reaction_to_action(row,specific.reaction_table).N>0 for row in elu):
                np=sum(row.FZ>0 for row in elu);nn=sum(row.FZ<0 for row in elu)
                sign="Compressão positiva" if np>=nn else "Compressão negativa"
                raise CalculationError(f"Força FZ: nenhuma ELU produz compressão. Verifique a convenção; provável opção: {sign}.")
            outcome[node]={"status":"OK — DADOS","elu":len(elu),"sls":len(sls),
                           "geometry":f"{specific.geometry.B:.2f} × {specific.geometry.L:.2f} × {specific.geometry.h:.2f} m",
                           "soil":limit_description(specific.soil),
                           "warning":"DA1 aproximada (ELU genéricas)" if specific.reaction_table.ec7_mode=="all_both" else ""}
        except Exception as exc:
            outcome[node]={"status":"ERRO DE DADOS","error":str(exc)}
    return outcome


def calculate_node_batch(
    project: ProjectData,
    nodes: Sequence[str],
    progress_callback: Optional[Callable[[int,int,str,str], None]] = None,
    cancel_event: Optional[threading.Event] = None,
    auto_dimension: bool = False,
) -> BatchCalculationResult:
    """Cálculo isolado por nó; uma falha não interrompe os restantes nós."""
    selected = list(dict.fromkeys(str(n) for n in nodes))
    if not selected:raise CalculationError("Não foram selecionados nós para calcular.")
    batch = BatchCalculationResult(project=ProjectData.from_dict(project.to_dict()),nodes=selected)
    for index,node in enumerate(selected,1):
        if cancel_event is not None and cancel_event.is_set():
            # Cancelamento não pode ser apresentado como lote integral concluído.
            batch.errors.update({x:"Não calculado — execução cancelada" for x in selected[index-1:]})
            break
        if progress_callback:progress_callback(index,len(selected),node,"A calcular")
        try:
            npj=node_project_from_batch(project,node)
            if auto_dimension:
                npj,result=auto_size_project(npj,cancel_event=cancel_event)
                batch.project.node_geometries[node]=asdict(npj.geometry)
            else:
                result=calculate_project(npj)
            batch.results[node]=result
        except Exception as exc:
            batch.errors[node]=f"{type(exc).__name__}: {exc}"
        if progress_callback:progress_callback(index,len(selected),node,"Concluído" if node in batch.results else "Erro")
    return batch


def _batch_node_summary(batch: BatchCalculationResult, node: str) -> Dict[str, Any]:
    r=batch.results.get(node)
    if r is None:
        return {"node":node,"status":"ERRO","error":batch.errors.get(node,"Não calculado")}
    qelu=[c.q_max for name,c in r.contacts.items() if name.startswith("ELU") or name in ("C1","C2")]
    qsls=[c.q_max for name,c in r.contacts.items() if name.startswith("ELS") or name == "SLS"]
    failures=[c for c in r.checks if c.status=="NÃO OK"]
    pending=[c for c in r.checks if c.status=="VERIFICAR"]
    finite=[c for c in r.checks if c.status in ("OK","NÃO OK") and math.isfinite(c.utilization)]
    governing=max(finite,key=lambda c:c.utilization) if finite else None
    g=r.project.geometry
    return dict(node=node,status=r.overall_status,B=g.B,L=g.L,h=g.h,bx=g.bx,ly=g.ly,
                qelu=max(qelu) if qelu else None,qsls=max(qsls) if qsls else None,
                max_settlement=r.settlement.get("maximum_mm") if r.settlement.get("computed") else None,
                x=f"Ø{r.reinforcement['x'].diameter_mm}/{r.reinforcement['x'].spacing_mm}",
                y=f"Ø{r.reinforcement['y'].diameter_mm}/{r.reinforcement['y'].spacing_mm}",
                failures=len(failures),pending=len(pending),warnings=len(r.warnings),
                governing=governing.name if governing else "—", max_util=governing.utilization if governing else None,error="")


def export_batch_xlsx(batch: BatchCalculationResult, path: str) -> None:
    """Memória consolidada: todas as verificações, envolventes, contactos e dados GEO por nó."""
    try:
        from openpyxl import Workbook
        from openpyxl.styles import Font,PatternFill,Alignment
    except ImportError as exc:raise CalculationError("Instale openpyxl para exportar o lote: pip install openpyxl") from exc
    wb=Workbook(); wb.remove(wb.active)
    wb.properties.creator=batch.project.author
    wb.properties.title=f"{APP_NAME} {VERSION} — Memória consolidada — {batch.project.project_name}"
    titles={"Resumo":["Nó","Fundação","Estado","B (m)","L (m)","h (m)","Pilar bx (m)","Pilar ly (m)","q ELU max (kPa)","q ELS max (kPa)","s max (mm)","Armadura X","Armadura Y","NÃO OK","VERIFICAR","Avisos","Máx. utilização","Verificação condicionante","Erro"],
            "Verificacoes":["Nó","Grupo","Verificação","Atuante","Limite","Unidade","Utilização Python","Utilização XLSX","Estado","Referência","Nota"],
            "Contactos":["Nó","Combinação","V (kN)","Mx (kN.m)","My (kN.m)","qmin (kPa)","qmax (kPa)","Área contacto (m2)","Contacto (%)","a (kPa)","b (kPa/m)","c (kPa/m)","Equilíbrio N (kN)","Equilíbrio Mx (kN.m)","Equilíbrio My (kN.m)"],
            "Capacidade_GEO":["Nó","Combinação","Condição","Valores completos (JSON)"],
            "Deslizamento":["Nó","Combinação","Condição","Valores completos (JSON)"],
            "Armaduras":["Nó","Face/direção","MEd (kNm/m)","As requerido (mm2/m)","As mínimo (mm2/m)","As adotado (mm2/m)","Diâmetro (mm)","Espaçamento (mm)","As fornecido (mm2/m)","As calculado XLSX (mm2/m)","d (mm)"],
            "Assentamentos":["Nó","Campo","Valor"],
            "Avisos":["Nó","Advertência"],
            "Erros":["Nó","Descrição"],
            "Dados":["Parâmetro","Valor"]}
    sheets={name:wb.create_sheet(name) for name in titles}
    for name,heads in titles.items():sheets[name].append(heads)
    verif_row=2; arm_row=2
    for node in batch.nodes:
        info=_batch_node_summary(batch,node)
        sheets["Resumo"].append([node, batch.project.node_foundation_names.get(node, f"Sapata Nó {node}")] + [info.get(k) for k in ("status","B","L","h","bx","ly","qelu","qsls","max_settlement","x","y","failures","pending","warnings","max_util","governing","error")])
        if node in batch.errors:sheets["Erros"].append([node,batch.errors[node]])
        if node not in batch.results:continue
        r=batch.results[node]
        for c in r.checks:
            ix=verif_row; verif_row+=1
            sheets["Verificacoes"].append([node,c.group,c.name,c.value,c.limit,c.unit,c.utilization,
                f'=IF(AND(ISNUMBER(D{ix}),ISNUMBER(E{ix}),E{ix}>0),D{ix}/E{ix},"")',c.status,c.reference,c.note])
        for key,c in r.contacts.items():
            sheets["Contactos"].append([node,key,c.V,c.Mx,c.My,c.q_min,c.q_max,c.contact_area,c.contact_ratio*100,c.a,c.b,c.c,c.equilibrium_force_error_kN,c.equilibrium_mx_error_kNm,c.equilibrium_my_error_kNm])
        for category,items in (("Capacidade_GEO",r.bearing),("Deslizamento",r.sliding)):
            for rec in items:
                sheets[category].append([node,str(rec.get("case") or rec.get("key") or rec.get("label") or ""),str(rec.get("condition") or rec.get("mode") or ""),json.dumps(_json_ready(rec),ensure_ascii=False)])
        for direction,rb in r.reinforcement.items():
            ix=arm_row; arm_row+=1
            sheets["Armaduras"].append([node,direction,rb.MEd_kNm_per_m,rb.As_required_mm2_per_m,rb.As_min_mm2_per_m,rb.As_design_mm2_per_m,rb.diameter_mm,rb.spacing_mm,rb.As_provided_mm2_per_m,f'=IF(H{ix}>0,PI()*G{ix}^2/4*1000/H{ix},"")',rb.d_mm])
        for key,val in _flatten_for_xlsx(r.settlement):
            sheets["Assentamentos"].append([node,key,_xlsx_scalar(val)])
        for warning in r.warnings:sheets["Avisos"].append([node,warning])
    sheets["Dados"].append(["Versão",VERSION]);sheets["Dados"].append(["Método geotécnico",limit_description(batch.project.soil)])
    if is_sls_limit(batch.project.soil):
        sheets["Dados"].append(["σadm geral (kPa)",batch.project.soil.sigma_adm_kpa]);sheets["Dados"].append(["Fonte de σadm",batch.project.soil.sigma_adm_source])
        if is_estimated_elu(batch.project.soil):sheets["Dados"].append(["Resistência ELU estimada — hipótese",estimated_elu_note(batch.project.soil)])
    if is_uls_limit(batch.project.soil):
        sheets["Dados"].append(["qRd geral (kPa)",batch.project.soil.q_rd_kpa]);sheets["Dados"].append(["Âmbito qRd",batch.project.soil.q_rd_scope]);sheets["Dados"].append(["Fonte de qRd",batch.project.soil.q_rd_source])
    for _node in batch.nodes:
        if _node in batch.results:
            if is_sls_limit(batch.results[_node].project.soil):
                sheets["Dados"].append([f"σadm nó {_node} (kPa)",batch.results[_node].project.soil.sigma_adm_kpa])
            if is_uls_limit(batch.results[_node].project.soil):
                sheets["Dados"].append([f"qRd nó {_node} (kPa)",batch.results[_node].project.soil.q_rd_kpa])
    sheets["Dados"].append(["Projeto",batch.project.project_name]);
    sheets["Dados"].append(["Nomes por nó",json.dumps(batch.project.node_foundation_names,ensure_ascii=False)]);sheets["Dados"].append(["Origem",batch.project.reaction_table.source_name]);sheets["Dados"].append(["Nós selecionados",", ".join(batch.nodes)]);sheets["Dados"].append(["Tratamento DA1",batch.project.reaction_table.ec7_mode]);sheets["Dados"].append(["Observação","Reações por nó calculadas independentemente. Resultados detalhados individuais disponíveis na exportação ZIP."])
    for sh in sheets.values():
        sh.freeze_panes="B2";sh.auto_filter.ref=sh.dimensions;sh.sheet_view.showGridLines=False
        for cell in sh[1]:cell.font=Font(name="Courier New",size=10,bold=True,color="FFFFFF");cell.fill=PatternFill("solid",fgColor="344A5F");cell.alignment=Alignment(wrap_text=True,vertical="center")
        sh.row_dimensions[1].height=32
        for row in sh.iter_rows(min_row=2):
            for cell in row:
                cell.font=Font(name="Courier New",size=9)
                if isinstance(cell.value,float):cell.number_format='0.000'
        from openpyxl.utils import get_column_letter
        for ci,head in enumerate(titles[sh.title],1):
            sh.column_dimensions[get_column_letter(ci)].width=min(55,max(13,len(head)+3))
    wb.calculation.fullCalcOnLoad=True
    wb.calculation.forceFullCalc=True
    wb.calculation.calcMode="auto"
    wb.save(path)


def _batch_fast_node_xlsx(result: CalculationResult, path: str) -> None:
    """Memória técnica por nó com escrita sequencial e sem duplicação de matrizes.

    As malhas, os perfis completos e TODAS as matrizes internas seguem no
    ficheiro JSON.gz homónimo incluído no mesmo ZIP. Nenhum resultado é omitido
    do pacote; o XLSX contém os quadros auditáveis e os valores por combinação.
    """
    try:
        from openpyxl import Workbook
        from openpyxl.cell import WriteOnlyCell
        from openpyxl.styles import Font, PatternFill, Alignment
        from openpyxl.utils import get_column_letter
    except ImportError as exc:
        raise CalculationError("Instale openpyxl para exportar o lote: pip install openpyxl") from exc

    wb = Workbook(write_only=True)
    wb.properties.creator = result.project.author
    wb.properties.title = f"{APP_NAME} {VERSION} — Memória técnica — {result.project.project_name}"
    wb.properties.description = "Quadros de cálculo por combinação; dados internos integrais no JSON.gz associado."
    wb.calculation.fullCalcOnLoad = True
    wb.calculation.forceFullCalc = True
    header_font = Font(name="Courier New", size=10, bold=True, color="FFFFFF")
    body_font = Font(name="Courier New", size=9)
    header_fill = PatternFill("solid", fgColor="344A5F")
    for_sheet = {}

    def sheet(name: str, headers: Sequence[str]):
        ws = wb.create_sheet(name)
        ws.freeze_panes = "A2"
        ws.sheet_view.showGridLines = False
        for i, head in enumerate(headers,1):
            ws.column_dimensions[get_column_letter(i)].width = min(42,max(13,len(head)+2))
        ws.append([_styled_head(ws, x) for x in headers])
        for_sheet[name]=ws
        return ws

    def _styled_head(ws, text):
        c=WriteOnlyCell(ws, value=text)
        c.font=header_font;c.fill=header_fill
        c.alignment=Alignment(vertical="center",wrap_text=True)
        return c

    def append(ws,*values):
        cells=[]
        for value in values:
            val = _xlsx_scalar(value)
            # Excel limita texto de cada célula a 32767 caracteres. Estruturas
            # demasiado grandes são encontradas no JSON.gz integral.
            if isinstance(val,str) and len(val)>30000:
                val = "[Detalhe integral no JSON.gz do mesmo nó]"
            c=WriteOnlyCell(ws,value=val)
            c.font=body_font
            if isinstance(val,float):c.number_format="0.000000"
            cells.append(c)
        ws.append(cells)

    g=result.project.geometry
    ws=sheet("Resumo",["Parâmetro","Valor","Unidade / nota"])
    for label,value,unit in [
        ("Programa",f"{APP_NAME} {VERSION}",""),
        ("Projeto",result.project.project_name,""),
        ("Fundação",result.project.foundation_name or "Não designada",""),
        ("Autor",result.project.author,""),
        ("Data",datetime.now().isoformat(timespec="seconds"),""),
        ("Estado",result.overall_status,""),
        ("B",g.B,"m"),("L",g.L,"m"),("h",g.h,"m"),
        ("Pilar bx",g.bx,"m"),("Pilar ly",g.ly,"m"),
        ("Descentramento centro X",g.column_offset_x,"m"),
        ("Descentramento centro Y",g.column_offset_y,"m"),
        ("Referência de implantação X",g.position_reference_x,""),
        ("Referência de implantação Y",g.position_reference_y,""),
        ("Implantação no redimensionamento",position_constraint_label(g),""),
        *[(f"Distância ao bordo {edge}",dist,"m") for edge,dist in column_edge_distances(g).items()],
        ("N.º verificações",len(result.checks),""),
        ("N.º combinações de contacto",len(result.contacts),""),
        ("Dados integrais", "No_<nó>_Dados_Internos.json.gz", "Incluído no ZIP; conserva todos os pontos e cálculos intermédios")]:
        append(ws,label,value,unit)

    ws=sheet("Dados_Entrada",["Grupo","Propriedade","Valor"])
    for group,items in [
        ("Geometria",asdict(result.project.geometry)),
        ("Materiais",asdict(result.project.materials)),
        ("Solo",asdict(result.project.soil)),
        ("Ações C1",asdict(result.project.actions_c1)),
        ("Ações C2",asdict(result.project.actions_c2)),
        ("Ações ELS",asdict(result.project.actions_sls)),
        ("Configuração",{k:v for k,v in asdict(result.project.reaction_table).items() if k!="rows"}),
        ("Camadas",[asdict(x) for x in result.project.layers]),
    ]:
        for key,value in _flatten_for_xlsx(items):append(ws,group,key,value)

    ws=sheet("Reacoes",["Nó","Combinação","Designação","FX (kN)","FY (kN)","FZ (kN)","MX (kN.m)","MY (kN.m)","MZ (kN.m)","Ativa"])
    for r in result.project.reaction_table.rows:
        append(ws,r.node,r.case,r.label,r.FX,r.FY,r.FZ,r.MX,r.MY,r.MZ,r.active)

    ws=sheet("Verificacoes",["Grupo","Verificação","Atuante","Resistência/limite","Unidade","Utilização motor","Utilização Excel","Estado","Referência","Nota"])
    for i,c in enumerate(result.checks,2):
        append(ws,c.group,c.name,c.value,c.limit,c.unit,c.utilization,f'=IFERROR(C{i}/D{i}," ")',c.status,c.reference,c.note)

    ws=sheet("Contactos",["Combinação","V (kN)","Mx (kN.m)","My (kN.m)","qmin (kPa)","qmax (kPa)","Área (m²)","Contacto (%)","a","b","c","Erro V","Erro Mx","Erro My"])
    for case,c in result.contacts.items():
        append(ws,case,c.V,c.Mx,c.My,c.q_min,c.q_max,c.contact_area,c.contact_ratio*100,c.a,c.b,c.c,c.equilibrium_force_error_kN,c.equilibrium_mx_error_kNm,c.equilibrium_my_error_kNm)

    for name,items in [("Capacidade_GEO",result.bearing),("Deslizamento",result.sliding)]:
        keys=list(dict.fromkeys(k for rec in items for k in rec))
        # Permite análise direta por coluna; campos profundamente estruturados
        # permanecem integralmente no JSON.gz.
        ws=sheet(name,keys if keys else ["Sem resultados"])
        for rec in items:append(ws,*(rec.get(k) for k in keys))

    ws=sheet("Armaduras",["Direção","MEd (kNm/m)","As req (mm²/m)","As min (mm²/m)","As dim (mm²/m)","Ø (mm)","s (mm)","As prov motor","d (mm)","As prov Excel","Utilização Excel"])
    for i,(name,rb) in enumerate(result.reinforcement.items(),2):
        append(ws,name,rb.MEd_kNm_per_m,rb.As_required_mm2_per_m,rb.As_min_mm2_per_m,rb.As_design_mm2_per_m,rb.diameter_mm,rb.spacing_mm,rb.As_provided_mm2_per_m,rb.d_mm,f'=IFERROR(PI()*F{i}^2/4*1000/G{i}," ")',f'=IFERROR(E{i}/J{i}," ")')

    ws=sheet("EC2_Flexao",["Caso","Mx esquerdo","Mx direito","My inferior","My superior","MEd x","MEd y","Mx superior","My superior","Convergência","Convergiu"])
    for case,rec in result.structural.get("moments",{}).items():
        append(ws,case,rec.get("x_left"),rec.get("x_right"),rec.get("y_bottom"),rec.get("y_top"),rec.get("x_governing"),rec.get("y_governing"),rec.get("x_top_governing"),rec.get("y_top_governing"),rec.get("convergence_relative"),rec.get("converged"))

    ws=sheet("EC2_Corte",["Caso","Lado","VEd","VEd sem redução","VRdc","Vmax","ρ","vRdc","Utilização","Posição (m)","Convergência","Convergiu"])
    for case,rec in result.structural.get("shear",{}).items():
        for side in ("x_left","x_right","y_bottom","y_top"):
            item=rec.get(side,{})
            append(ws,case,side,item.get("VEd"),item.get("VEd_unreduced"),item.get("VRdc"),item.get("Vmax"),item.get("rho"),item.get("vrdc"),item.get("utilization"),item.get("coord_m"),rec.get("convergence_relative"),rec.get("converged"))

    ws=sheet("EC2_Puncoamento",["Caso","Estado","Utilização","Posição","ρ","d (mm)","vEd(u0) (MPa)","vRdmax (MPa)","Asw req","N.º perímetros","uout,ef (m)","Nota"])
    for case,rec in result.structural.get("punching",{}).items():
        append(ws,case,rec.get("status"),rec.get("utilization"),rec.get("position"),rec.get("rho"),rec.get("d_mm"),rec.get("vEd0_MPa"),rec.get("vRdmax_MPa"),rec.get("Asw_required_mm2_per_perimeter"),rec.get("recommended_number_of_perimeters"),rec.get("uout_eff_required_m"),rec.get("warning"))
    ws=sheet("Perimetros",["Caso","Distância a (m)","u (m)","Vred (kN)","Mx red","My red","β","vEd (MPa)","vRd (MPa)","Utilização","Recortado"])
    for case,rec in result.structural.get("punching",{}).items():
        for per in rec.get("perimeters",[]):
            append(ws,case,per.get("a_m"),per.get("u_m"),per.get("Vred_kN"),per.get("Mx_red_kNm"),per.get("My_red_kNm"),per.get("beta"),per.get("vEd_MPa"),per.get("vRd_MPa"),per.get("utilization"),per.get("clipped"))

    ws=sheet("EC2_Amarracao",["Caso","Direção","lbd (mm)","Disponível (mm)","Utilização","Hipótese"])
    for case,rec in result.structural.get("anchorage",{}).items():
        for direction,item in rec.items():
            append(ws,case,direction,item.get("lbd_mm"),item.get("available_mm"),item.get("utilization"),item.get("bond_assumption"))
    ws=sheet("Amarracao_Detalhe",["Caso","Direção","Linha","Bordo","x (m)","R líquida (kN)","Fs (kN)","Varões creditados","As creditada (mm²)","σsd (MPa)","lbd (mm)","Disponível (mm)","Défice (mm)","Alternativa a verificar","Parâmetros calculados (JSON)"])
    for case,rec in result.structural.get("anchorage",{}).items():
        for direction,item in rec.items():
            for i,line in enumerate(item.get("rows",[]),1):
                append(ws,case,direction,i,*(line.get(k) for k in ("side","x_m","R_signed_kN","Fs_kN","bar_count","As_total_mm2","sigma_sd_MPa","lbd_mm","available_mm","shortfall_mm","end_detail")),json.dumps(_json_ready(line),ensure_ascii=False))

    ws=sheet("Assentamentos",["Combinação","Ponto","x (m)","y (m)","s (mm)","Razão de tensões"])
    settles=result.settlement.get("by_case",{}) if isinstance(result.settlement,dict) else {}
    for case,rec in settles.items():
        for point in rec.get("points",[]):
            append(ws,case,point.get("label"),point.get("x_m"),point.get("y_m"),point.get("settlement_mm"),point.get("last_stress_ratio"))
    ws=sheet("Subcamadas",["Combinação","Ponto","Camada","z médio","dz","Δσz","σ'v0","Razão","Extensão","s parcial"])
    for case,rec in settles.items():
        for point in rec.get("points",[]):
            for layer in point.get("layers",[]):
                append(ws,case,point.get("label"),layer.get("layer"),layer.get("z_mid_m"),layer.get("dz_m"),layer.get("delta_sigma_kPa"),layer.get("sigma_v0_eff_kPa"),layer.get("stress_ratio"),layer.get("strain"),layer.get("settlement_mm"))

    ws=sheet("Avisos",["Tipo","Texto"])
    for text in result.warnings:append(ws,"Advertência",text)
    for text in result.assumptions:append(ws,"Hipótese",text)
    append(ws,"Arquivo integral","As séries densas, perfis de momentos e cortes, malhas e resultados internos estão no JSON.gz incluído no mesmo ZIP.")
    wb.save(path)


def export_batch_full_zip(
    batch:BatchCalculationResult,path:str,include_pdf:bool=False,include_html:bool=False,
    progress_callback:Optional[Callable[[int,int,str,str],None]]=None,
    cancel_event:Optional[threading.Event]=None,
    legacy_exhaustive_xlsx:bool=False,
)->None:
    """Exportação progressiva de um lote, sem repetir 700 mil linhas por nó.

    O modo otimizado inclui XLSX tabular técnico e JSON.gz INTEGRAL com todos os
    pontos de integração por nó. O formato XLSX legado, lento, mantém-se opcional.
    XLSX, PDF e JSON.gz já são comprimidos: evitar recompressão ZIP redundante.
    """
    if not batch.results:raise CalculationError("O lote não contém resultados calculados.")
    import gzip
    target=Path(path)
    target.parent.mkdir(parents=True,exist_ok=True)
    temp_zip=target.with_name(target.name+".incompleto")
    if temp_zip.exists():temp_zip.unlink()
    total=len(batch.results)
    try:
        with tempfile.TemporaryDirectory(prefix="FootingsEC7_nodes_") as td:
            base=Path(td)
            if progress_callback:progress_callback(0,total,"Lote","A gerar síntese consolidada")
            summary=base/"Resumo_Consolidado.xlsx"
            export_batch_xlsx(batch,str(summary))
            with zipfile.ZipFile(temp_zip,"w",allowZip64=True) as archive:
                archive.write(summary,summary.name,compress_type=zipfile.ZIP_STORED)
                for index,(node,r) in enumerate(batch.results.items(),1):
                    if cancel_event is not None and cancel_event.is_set():
                        raise CalculationError("Exportação cancelada pelo utilizador.")
                    display_name=r.project.foundation_name or f"Sapata_No_{node}"
                    safe_name=re.sub(r'[^A-Za-z0-9_-]+','_',display_name).strip('_')[:50] or 'Sapata'
                    filename=f"{safe_name}_No_{re.sub(r'[^A-Za-z0-9_-]', '_',node)}"
                    if progress_callback:progress_callback(index,total,node,"A criar memória XLSX")
                    detail=base/(filename+"_Memoria_Tecnica.xlsx")
                    if legacy_exhaustive_xlsx:
                        detail=base/(filename+"_Memoria_Completa_Legada.xlsx")
                        export_xlsx(r,str(detail))
                    else:
                        _batch_fast_node_xlsx(r,str(detail))
                    archive.write(detail,detail.name,compress_type=zipfile.ZIP_STORED)
                    detail.unlink()
                    if not legacy_exhaustive_xlsx:
                        if progress_callback:progress_callback(index,total,node,"A guardar dados internos integrais")
                        raw=base/(filename+"_Dados_Internos.json.gz")
                        # A lista integral mantém pressões, perfis, resíduos,
                        # matrizes, resultados EC7 e EC2, e todos os avisos.
                        with gzip.open(raw,"wt",encoding="utf-8",compresslevel=3) as stream:
                            json.dump(_json_ready({
                                "software":APP_NAME,"version":VERSION,"node":node,
                                "project":r.project,"contacts":r.contacts,"bearing":r.bearing,
                                "sliding":r.sliding,"checks":r.checks,"reinforcement":r.reinforcement,
                                "structural":r.structural,"settlement":r.settlement,
                                "warnings":r.warnings,"assumptions":r.assumptions,
                            }),stream,ensure_ascii=False,separators=(",",":"),allow_nan=False)
                        archive.write(raw,raw.name,compress_type=zipfile.ZIP_STORED)
                        raw.unlink()
                    if include_html:
                        archive.writestr(filename+"_Relatorio_Sintese.html",result_to_html(r).encode("utf-8"),compress_type=zipfile.ZIP_DEFLATED,compresslevel=2)
                    if include_pdf:
                        if progress_callback:progress_callback(index,total,node,"A gerar relatório PDF")
                        pdf=base/(filename+"_Relatorio_Sintese.pdf")
                        export_pdf(r,str(pdf))
                        archive.write(pdf,pdf.name,compress_type=zipfile.ZIP_STORED)
                        pdf.unlink()
                    if progress_callback:progress_callback(index,total,node,"Concluído")
                if batch.errors:
                    archive.writestr("Erros_Lote.txt","\n".join(f"Nó {n}: {v}" for n,v in batch.errors.items()))
                archive.writestr("LEIA_ME_EXPORTACAO.txt",(
                    f"{APP_NAME} {VERSION} - Exportação por nós\n"
                    "Resumo_Consolidado.xlsx: verificações e envolventes do lote.\n"
                    "No_<nó>_Memoria_Tecnica.xlsx: tabelas EC7/EC2 por combinação e pormenorização.\n"
                    "No_<nó>_Dados_Internos.json.gz: todos os valores internos, sem exclusão de malhas ou perfis.\n"
                    "Para abrir um JSON.gz: gzip.open(caminho,'rt',encoding='utf-8') com Python.\n"
                    "Os dados de projeto e os resultados do programa exigem revisão técnica independente.\n"
                ).encode("utf-8"),compress_type=zipfile.ZIP_DEFLATED)
        if cancel_event is not None and cancel_event.is_set():
            raise CalculationError("Exportação cancelada pelo utilizador.")
        os.replace(temp_zip,target)
    finally:
        if temp_zip.exists():temp_zip.unlink()


def auto_size_project(
    project: ProjectData,
    max_iterations: int = 24,
    progress_callback: Optional[Callable[[int, int, Geometry, str], None]] = None,
    cancel_event: Optional[threading.Event] = None,
    max_dimensions: Optional[Tuple[float,float,float]] = None,
) -> Tuple[ProjectData,CalculationResult]:
    """Dimensionamento iterativo orientado pelo tipo de verificação condicionante.

    Alterações de planta e de espessura são aplicadas apenas quando podem corrigir
    fisicamente a verificação em causa. As verificações de amarração deixam de ser
    tratadas por aumento cego de h, evitando ciclos sem convergência.
    """
    p=ProjectData.from_dict(project.to_dict());g=p.geometry
    validate_project(p)
    if max_dimensions is not None:
        if len(max_dimensions)!=3 or any(not math.isfinite(float(v)) or v<=0 for v in max_dimensions):raise CalculationError('Limites máximos B/L/h inválidos.')
        max_dimensions=tuple(float(v) for v in max_dimensions)
    def enforce_limits():
        if max_dimensions and any(v>limit+1e-9 for v,limit in zip((g.B,g.L,g.h),max_dimensions)):
            raise CalculationError('Limite de implantação/espessura atingido. O dimensionamento não pode aumentar as dimensões autorizadas. Rever continuidade, armaduras ou hipóteses; sem solução automática validada.')
    position_constraint=capture_column_position(g)
    ratio=max(.5,min(2.0,g.L/g.B))
    if max_dimensions is None:g.B=max(g.B,g.bx+.40);g.L=max(g.L,g.ly+.40);g.h=max(g.h,.35)
    enforce_limits()
    apply_column_position(g,position_constraint)
    last=None
    previous_signature=None
    stagnant_iterations=0
    recoverable=("resultante","área efectiva","área efetiva","contacto","compressão vertical","pilar não cabe")

    def _blocking_summary(result: CalculationResult) -> str:
        rows=[c for c in result.checks if c.status=="NÃO OK" or (c.status=="VERIFICAR" and c.group in {"EC2 - STR","EC2 - Pormenorização","Modelo estrutural","Importação/Equilíbrio"})]
        if not rows:return "sem identificação de verificação bloqueante"
        return "; ".join(f"{c.group}: {c.name} (utilização {fmt(c.utilization,2)})" for c in rows[:5])

    for iteration in range(1,max_iterations+1):
        enforce_limits()
        if cancel_event is not None and cancel_event.is_set():
            raise CalculationError("Dimensionamento automático cancelado pelo utilizador.")
        if progress_callback is not None:
            progress_callback(iteration,max_iterations,g,"A avaliar combinações e verificações")
        try:
            apply_column_position(g,position_constraint)
            last=calculate_project(p)
        except CalculationError as exc:
            msg=str(exc).lower()
            if not any(token in msg for token in recoverable):
                raise
            if any(k in msg for k in ("resultante","área efectiva","área efetiva","contacto","compressão vertical")):
                g.B=round_up(g.B+.10,.05);g.L=round_up(max(g.L+.10,ratio*g.B),.05)
            else:
                g.h=round_up(g.h+.05,.05)
            continue

        failed=[c for c in last.checks if c.status=="NÃO OK"]
        blocking_review=[c for c in last.checks if c.status=="VERIFICAR" and c.group in {"EC2 - STR","EC2 - Pormenorização","Modelo estrutural","Importação/Equilíbrio","Validação numérica"}]
        blocking_warnings=[w for w in last.warnings if w.startswith("CRÍTICO:") and "all_both" not in w]
        # Um balanço que permanece nulo por restrição de implantação não é corrigível
        # aumentando B/L. Não ocultar a impossibilidade de amarração RECTA.
        for direction,reference,sides in (("x",position_constraint.reference_x,("left","right")),
                                           ("y",position_constraint.reference_y,("bottom","top"))):
            if reference not in sides:
                continue
            if column_edge_distances(g)[reference] > g.c_nom + g.nominal_bar_diameter_mm/2000 + 1e-9:
                continue
            failed_anchor=any("amarração específica " + direction in ch.name.lower()
                              and ch.status in ("NÃO OK","VERIFICAR") for ch in failed+blocking_review)
            if failed_anchor:
                raise CalculationError(
                    f"Dimensionamento automático interrompido: pilar ligado ao bordo {reference}, "
                    f"sem espaço para amarração reta na direção {direction.upper()}. "
                    "Aumentar a sapata não cria balanço nesse bordo fixo. "
                    "Defina e verifique uma solução de pormenorização (varões dobrados ou dispositivos de extremidade) "
                    "ou altere a implantação/tipologia de fundação; as soluções alternativas não são verificadas automaticamente."
                )
        if not failed and not blocking_review and not blocking_warnings:
            if progress_callback is not None:
                msg=("Pré-dimensionamento concluído — GEO/deslizamento/assentamentos por confirmar" 
                    if is_limit(p.soil) else "Solução encontrada")
                progress_callback(iteration,max_iterations,g,msg)
            return p,last

        signature=tuple(sorted((c.group,c.name,c.status,round(c.utilization,3) if math.isfinite(c.utilization) else math.inf) for c in failed+blocking_review))
        if signature==previous_signature:stagnant_iterations+=1
        else:stagnant_iterations=0
        previous_signature=signature

        plan_x=plan_y=False
        thickness=False
        plan_util=[]; thickness_util=[]
        for c in failed+blocking_review:
            name=c.name.lower(); group=c.group
            if group.startswith("EC7") or group in ("Importação/Equilíbrio","Geotecnia por σadm","GEO — qRd fornecido","GEO — qRd estimado") :
                plan_x=plan_y=True
                if math.isfinite(c.utilization):plan_util.append(c.utilization)
            elif "amarração específica x" in name:
                plan_x=True
                if math.isfinite(c.utilization):plan_util.append(c.utilization)
            elif "amarração específica y" in name:
                plan_y=True
                if math.isfinite(c.utilization):plan_util.append(c.utilization)
            elif group=="Modelo estrutural" or group.startswith("EC2"):
                thickness=True
                if math.isfinite(c.utilization):thickness_util.append(c.utilization)

        if blocking_warnings and not failed and not blocking_review:
            raise CalculationError("Dimensionamento interrompido por uma limitação do modelo: "+blocking_warnings[0])
        if not (plan_x or plan_y or thickness):
            raise CalculationError("O dimensionamento automático não identificou uma alteração geométrica capaz de resolver: "+_blocking_summary(last))

        if plan_x or plan_y:
            maxu=max(plan_util) if plan_util else 1.10
            fac=min(1.30,max(1.04,math.sqrt(max(maxu,1.0))*1.02))
            if plan_x:g.B=round_up(max(g.B*fac,g.bx+.40),.05)
            if plan_y:g.L=round_up(max(g.L*fac,g.ly+.40),.05)
            # preserva aproximadamente a proporção inicial quando ambas crescem
            if plan_x and plan_y:
                g.L=round_up(max(g.L,ratio*g.B,g.ly+.40),.05)
        if thickness:
            maxu=max(thickness_util) if thickness_util else 1.10
            step=.15 if maxu>2.0 else .10 if maxu>1.25 else .05
            g.h=round_up(g.h+step,.05)

        if stagnant_iterations>=4:
            raise CalculationError("O dimensionamento automático não apresentou evolução suficiente. Verificações bloqueantes: "+_blocking_summary(last))
        enforce_limits()
        apply_column_position(g,position_constraint)
        if g.B>12 or g.L>12 or g.h>3:
            raise CalculationError("O dimensionamento automático ultrapassou os limites geométricos definidos. Verificações bloqueantes: "+_blocking_summary(last))
    if last is None:raise CalculationError("O dimensionamento automático não encontrou uma solução.")
    raise CalculationError("O dimensionamento automático atingiu o limite de iterações. Verificações bloqueantes: "+_blocking_summary(last))


# -----------------------------------------------------------------------------
# MODELOS COMPLEMENTARES INTEGRADOS — dupla, corrida e núcleo
# Código legível, sem segundo ficheiro .py obrigatório.
# -----------------------------------------------------------------------------

# -*- coding: utf-8 -*-
"""FootingsEC7 — modelos complementares de fundações: duplas, corridas e núcleos.

Este módulo não converte paredes ou pilares múltiplos em um pilar fictício para
verificações EC2. A verificação geotécnica trata a resultante global de cada
combinação; o dimensionamento local de laje/viga/parede fica explicitamente pendente.
Versão 1.9.0: modelo da base rígida, geometria, ações, equilíbrio, GEO/ELS, e
pré-análise da flexão longitudinal da sapata dupla.
"""

from dataclasses import dataclass, field, asdict
from typing import Any, Dict, List, Optional, Sequence
import json
import math
from pathlib import Path
import csv
import io
import html
from datetime import datetime


