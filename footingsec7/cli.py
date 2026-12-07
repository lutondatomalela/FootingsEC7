"""FootingsEC7: módulo cli."""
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
from .data import tk, ttk, filedialog, messagebox, simpledialog

from . import calc as engine
from .data import APP_NAME, ActionSet, CalculationError, Geometry, LONGITUDINAL_BAR_DIAMETERS_MM, Materials, ProjectData, ReactionRow, ReactionTableConfig, STANDARD_REBAR_SPACINGS_MM, Soil, TRANSVERSE_BAR_DIAMETERS_MM, VERSION, validate_foundation_registry
from .gui import FootingsEC7GUI
from .strap import StrapModel, calculate_strap, run_strap_self_tests, strap_result_to_html
from .calc import _append_sls_checks, anchorage_check_ec2_footing, calculate_project, choose_punching_reinforcement, choose_reinforcement, design_flexural_reinforcement, flexural_moments_from_pressure, one_way_shear_checks, punching_check, solve_no_tension_contact, validate_project, validate_reaction_classification
from .batch import _batch_node_summary, available_reaction_nodes, batch_matches_project, calculate_node_batch, export_batch_full_zip, export_batch_xlsx, parse_node_selection, preflight_node_batch, results_match_project
from .reports import _simplified_report_checks, export_pdf, export_xlsx, fmt, result_to_html, summarized_technical_warnings
from .foundation import apply_column_position, capture_column_position, column_edge_distances, column_offset_at_edge
from .extended import extended
from .inputs import node_coordinates_from_text, reaction_rows_from_file, reaction_rows_from_text, supports_from_global_nodes

def run_self_tests(verbose: bool = True) -> None:
    def close(a: float, b: float, tol: float, label: str) -> None:
        if abs(a - b) > tol:
            raise AssertionError(f"{label}: {a} != {b}")

    c = solve_no_tension_contact(1000.0, 0.0, 0.0, 2.0, 3.0)
    close(c.q_max, 1000.0 / 6.0, 1e-5, "pressão uniforme")
    assert c.full_contact

    # Contacto integral uniaxial.
    c = solve_no_tension_contact(1000.0, 0.0, 100.0, 2.0, 3.0)
    qmax_expected = 1000.0 / 6.0 + 6.0 * 100.0 / (3.0 * 2.0**2)
    close(c.q_max, qmax_expected, 2e-3, "pressão linear")

    # Contacto parcial uniaxial: e=0,5m; comprimento comprimido=1,5m.
    c = solve_no_tension_contact(1000.0, 0.0, 500.0, 2.0, 3.0, order=38)
    close(c.q_max, 2.0 * 1000.0 / (3.0 * 1.5), 1.5, "pressão triangular")
    assert not c.full_contact

    # Contacto parcial biaxial e auditoria exacta do equilíbrio.
    c = solve_no_tension_contact(1250.0, 310.0, -260.0, 2.4, 2.8)
    assert c.contact_ratio > 0.0
    assert abs(c.equilibrium_force_error_kN) < 1.0e-6
    assert abs(c.equilibrium_mx_error_kNm) < 1.0e-6
    assert abs(c.equilibrium_my_error_kNm) < 1.0e-6

    p = ProjectData()
    result = calculate_project(p)
    assert result.contacts["C1"].q_max > 0
    assert result.reinforcement["x"].As_provided_mm2_per_m >= result.reinforcement["x"].As_design_mm2_per_m
    assert all(r.diameter_mm in LONGITUDINAL_BAR_DIAMETERS_MM for r in result.reinforcement.values())
    assert all(r.spacing_mm in STANDARD_REBAR_SPACINGS_MM for r in result.reinforcement.values())
    assert result.structural.get("governing_punching")
    assert result.structural.get("rigidity")

    # Catálogo discreto: nunca selecionar Ø8/Ø14 nem espaçamentos fora da série definida.
    dia_cat,spacing_cat,As_cat=choose_reinforcement(550.0,400.0,20.0)
    assert dia_cat in LONGITUDINAL_BAR_DIAMETERS_MM and dia_cat not in (8,14)
    assert spacing_cat in STANDARD_REBAR_SPACINGS_MM
    assert As_cat>=550.0
    tr_cat=choose_punching_reinforcement(500.0,3.20,400.0,0.20)
    assert tr_cat["standard_solution_available"]
    assert tr_cat["diameter_mm"] in TRANSVERSE_BAR_DIAMETERS_MM
    assert tr_cat["tangential_spacing_mm"] in STANDARD_REBAR_SPACINGS_MM
    assert tr_cat["radial_spacing_mm"] in STANDARD_REBAR_SPACINGS_MM

    # Regressão v1.5.4: os perímetros de punçoamento totalmente exteriores
    # à base são descartados e nunca podem gerar vEd infinito.
    gp = Geometry(B=1.20, L=1.20, h=0.50, bx=0.25, ly=0.40, c_nom=0.05)
    mp = Materials(c_min_dur_mm=40.0, delta_c_dev_mm=10.0)
    ap = ActionSet("ELU teste", 300.0, 2.5, -1.2, 0.0, 0.0, 0.0)
    cp = solve_no_tension_contact(340.0, 0.6, 1.25, gp.B, gp.L)
    rxp = design_flexural_reinforcement(25.0, gp, mp, "x")
    ryp = design_flexural_reinforcement(18.0, gp, mp, "y", rxp.diameter_mm)
    pp = punching_check(cp, ap, gp, mp, rxp, ryp, 1.35, 0.0)
    assert math.isfinite(pp["utilization"])
    assert pp.get("discarded_perimeters")
    assert all(row["u_m"] > 0.0 for row in pp["perimeters"])
    assert "uout_eff_required_m" in pp and math.isfinite(pp["uout_eff_required_m"])

    # Regressão v1.6.0: h/2 superior à consola não pode criar lbd=∞ artificial.
    ga=Geometry(B=1.00,L=1.00,h=0.50,bx=0.25,ly=0.40,c_nom=0.05,nominal_bar_diameter_mm=12)
    ma=Materials(fck=30.0,fyk=500.0,c_min_dur_mm=40.0,delta_c_dev_mm=10.0)
    ca=solve_no_tension_contact(300.0,0.0,0.0,ga.B,ga.L)
    rxa=design_flexural_reinforcement(20.0,ga,ma,"x")
    aa=anchorage_check_ec2_footing(ca,rxa,ga,ma,"x",1.0,0.0)
    assert math.isfinite(aa["lbd_mm"]) and math.isfinite(aa["utilization"])
    assert aa["available_mm"]>0.0

    # Flexão e corte locais usam pesquisa adaptativa com controlo explícito de convergência.
    gf=Geometry(B=2.00,L=1.80,h=0.45,bx=0.30,ly=0.35,c_nom=0.05,nominal_bar_diameter_mm=12)
    cf=solve_no_tension_contact(500.0,20.0,35.0,gf.B,gf.L)
    mf=flexural_moments_from_pressure(cf,gf,1.0,0.0)
    assert mf["converged"] and mf["npoints"]>=129
    rxf=design_flexural_reinforcement(max(10.0,mf["x_governing"]),gf,ma,"x")
    ryf=design_flexural_reinforcement(max(10.0,mf["y_governing"]),gf,ma,"y",rxf.diameter_mm)
    shf=one_way_shear_checks(cf,gf,ma,rxf,ryf,1.0,0.0)
    assert shf["converged"] and shf[shf["governing"]]["VEd"]>=0.0
    assert "coord_m" in shf[shf["governing"]]

    # Contacto ELS sem critério imposto é informativo; um critério explícito é verificado.
    tmp_checks=[]; tmp_warn=[]
    ss=Soil(q_sls_limit=0.0,min_contact_ratio_sls_pct=0.0)
    _append_sls_checks(tmp_checks,tmp_warn,ss,"teste",ca,{"computed":False})
    assert any(c.status=="INFORMATIVO" and "Área em contacto" in c.name for c in tmp_checks)
    ss.min_contact_ratio_sls_pct=101.0 if False else 95.0
    tmp_checks=[]; _append_sls_checks(tmp_checks,tmp_warn,ss,"teste",ca,{"computed":False})
    assert any(c.status=="OK" and "Área em contacto" in c.name for c in tmp_checks)

    # Importação: separação ELS característica/frequente/quase permanente e um nó por cálculo.
    pi = ProjectData()
    pi.reaction_table = ReactionTableConfig(
        rows=[
            ReactionRow("75", "352", FZ=-1000.0, MX=20.0, MY=30.0),
            ReactionRow("75", "361", FZ=-700.0, MX=10.0, MY=15.0),
            ReactionRow("75", "362", FZ=-650.0, MX=8.0, MY=12.0),
            ReactionRow("75", "363", FZ=-600.0, MX=5.0, MY=10.0),
        ],
        selected_node="75", sls_cases="361", sls_frequent_cases="362",
        sls_quasi_permanent_cases="363", ec7_mode="all_both",
        fz_compression_sign="negative", invert_transverse_and_moments=True,
    )
    ri = calculate_project(pi)
    assert ri.structural["selected_node"] == "75"
    assert ri.structural["sls_characteristic_cases"] == ["361"]
    assert ri.structural["sls_frequent_cases"] == ["362"]
    assert ri.structural["sls_quasi_permanent_cases"] == ["363"]
    assert ri.settlement.get("governing_case") == "363"
    assert len(_simplified_report_checks(ri)) < len(ri.checks)

    # Importação robusta de texto: linhas de estado e colunas auxiliares.
    pasted = """Node/Case  FX (kN)  FY (kN)  FZ (kN)  MX (kNm)  MY (kNm)  MZ (kNm)
1/ 101 (C)  -2,67  1,24  287,69  0,00  0,00  0,00
ELU Avb Ok
1/ 102 (C)  ELU Avb Ok  -2,83  1,03  287,90  0,00  0,00  0,00
"""
    parsed_rows = reaction_rows_from_text(pasted)
    assert len(parsed_rows) == 2
    assert parsed_rows[0].node == "1" and parsed_rows[0].case == "101"
    close(parsed_rows[0].FZ, 287.69, 1.0e-9, "FZ importado")
    close(parsed_rows[1].FX, -2.83, 1.0e-9, "FX com coluna auxiliar")

    pasted_tabs = """Node/Case	FX (kN)	FY (kN)	FZ (kN)	MX (kNm)	MY (kNm)	MZ (kNm)
1/ 201 (C)	-1,00	2,00	300,00	0,00	0,00	0,00
ELU Avb Ok						
"""
    parsed_tabs = reaction_rows_from_text(pasted_tabs)
    assert len(parsed_tabs) == 1 and parsed_tabs[0].case == "201"

    # CSV UTF-16 LE com BOM, formato frequente em exportações do Robot.
    with tempfile.TemporaryDirectory() as csv_td:
        csv_path = Path(csv_td) / "reacoes_utf16.csv"
        csv_path.write_text(
            "Node/Case;FX (kN);FY (kN);FZ (kN);MX (kNm);MY (kNm);MZ (kNm)\n"
            "1/ 301 (C);-2,67;1,24;287,69;0,00;0,00;0,00\n",
            encoding="utf-16",
        )
        parsed_utf16 = reaction_rows_from_file(str(csv_path))
        assert len(parsed_utf16) == 1 and parsed_utf16[0].case == "301"
        close(parsed_utf16[0].FZ, 287.69, 1.0e-9, "FZ CSV UTF-16")

    # Persistência dos novos campos da v1.4.
    restored = ProjectData.from_dict(pi.to_dict())
    assert restored.reaction_table.sls_quasi_permanent_cases == "363"
    assert restored.geometry.action_height_above_base == pi.geometry.action_height_above_base

    with tempfile.TemporaryDirectory() as td:
        pdf = os.path.join(td, "test.pdf")
        export_pdf(ri, pdf)
        assert os.path.getsize(pdf) > 2000
        xlsx = os.path.join(td, "test.xlsx")
        export_xlsx(ri, xlsx)
        assert os.path.getsize(xlsx) > 15000
        from openpyxl import load_workbook
        test_wb = load_workbook(xlsx, read_only=False, data_only=False)
        assert {"Resumo", "Dados_Entrada", "Reacoes", "Contactos", "Verificacoes", "Armaduras", "Capacidade_GEO", "Deslizamento", "Calculos_EC2", "Assentamentos", "Subcamadas", "Dados_Brutos"}.issubset(set(test_wb.sheetnames))
        assert test_wb["Verificacoes"]["G4"].data_type == "f"
        assert test_wb["Armaduras"]["I4"].data_type == "f"
        assert test_wb["Armaduras"]["F4"].value in LONGITUDINAL_BAR_DIAMETERS_MM
        assert test_wb["Armaduras"]["G4"].value in STANDARD_REBAR_SPACINGS_MM
        assert any(cell.value == "Armadura transversal de punçoamento — combinação condicionante" for cell in test_wb["Armaduras"]["A"])
        assert test_wb["Resumo"]["A1"].font.name == "Courier New"
    # Modo σadm sem parâmetros de terreno: ELS pressionável, GEO não presumido.
    psig=ProjectData()
    psig.soil.geotechnical_input_mode="sigma_adm"
    psig.soil.sigma_adm_kpa=400.0
    psig.soil.sigma_adm_source="Nota geotécnica — ensaio interno"
    sig_res=calculate_project(psig)
    assert not sig_res.bearing and not sig_res.sliding
    assert any(c.group=="Geotecnia por σadm" and c.status in ("OK","NÃO OK") for c in sig_res.checks)
    assert any("Deslizamento" in c.name and c.status=="VERIFICAR" for c in sig_res.checks)
    assert any("Assentamentos" in c.name and c.status=="VERIFICAR" for c in sig_res.checks)
    assert not sig_res.settlement.get("computed",False)
    psig.soil.allow_elu_reference=True
    try:calculate_project(psig)
    except CalculationError:pass
    else:raise AssertionError("Converter σadm em qRd é proibido; deve solicitar qRd independentemente.")
    psig.soil.allow_elu_reference=False
    assert not any(c.group=="EC7 - GEO" and "Capacidade" in c.name for c in sig_res.checks)
    psig.soil.sigma_adm_type="net"
    try:calculate_project(psig)
    except CalculationError:pass
    else:raise AssertionError("Deve exigir σv0 explícito para σadm líquida")
    psig.soil.sigma0_reference_kpa=20.0
    net_result=calculate_project(psig)
    assert any(c.group=="Geotecnia por σadm" for c in net_result.checks)
    psig.soil.water_table_depth=0.0
    wet_result=calculate_project(psig)
    assert any("Pressão líquida" in c.note and "kPa" in c.note for c in wet_result.checks if c.group=="Geotecnia por σadm")
    psig.soil.water_table_depth=10.0
    psig.soil.sigma_adm_kpa=0
    try:calculate_project(psig)
    except CalculationError:pass
    else:raise AssertionError("Deve bloquear σadm nula no modo σadm")
    assert parse_node_selection("75-76, 91",["75","76","91"])==["75","76","91"]
    pb=ProjectData()
    pb.reaction_table.rows=[ReactionRow("4","101",FZ=-250.0),ReactionRow("4","302",FZ=-200.0),ReactionRow("5","101",FZ=-260.0),ReactionRow("5","302",FZ=-210.0)]
    pb.reaction_table.sls_quasi_permanent_cases="302"
    pb.soil.geotechnical_input_mode="sigma_adm";pb.soil.sigma_adm_kpa=250.0
    pb.node_geometries={"5":{"B":2.8,"sigma_adm_kpa":300.0}}
    batch_calc=calculate_node_batch(pb,["4","5"])
    assert set(batch_calc.results)=={"4","5"} and not batch_calc.errors
    assert abs(batch_calc.results["5"].project.geometry.B-2.8)<1e-9
    assert batch_calc.results["5"].project.soil.sigma_adm_kpa==300.0
    assert batch_calc.results["4"].project.soil.sigma_adm_kpa==250.0
    assert pb.geometry.B!=batch_calc.results["5"].project.geometry.B
    assert ProjectData.from_dict(pb.to_dict()).node_geometries["5"]["sigma_adm_kpa"]==300.0
    # Robustez dos dados: classificação única, presença de combinações e duplicados.
    classification=validate_reaction_classification(pb.reaction_table.rows,
                           ReactionTableConfig(rows=pb.reaction_table.rows,selected_node="4",sls_quasi_permanent_cases="302"))
    assert classification["elu"]=={"101"} and classification["sls"]=={"302"}
    def expected_invalid(cfg:ReactionTableConfig,label:str)->None:
        try:validate_reaction_classification(cfg.rows,cfg)
        except CalculationError:return
        raise AssertionError("Pré-validação deveria bloquear: "+label)
    expected_invalid(ReactionTableConfig(rows=pb.reaction_table.rows,selected_node="4",
                     sls_cases="302",sls_quasi_permanent_cases="302"),"ELS sobreposta")
    expected_invalid(ReactionTableConfig(rows=pb.reaction_table.rows,selected_node="4",
                     sls_cases="303"),"ELS inexistente")
    expected_invalid(ReactionTableConfig(rows=[ReactionRow("4","101",FZ=-250),ReactionRow("4","101",FZ=-250),ReactionRow("4","302",FZ=-200)],
                     selected_node="4",sls_cases="302"),"ELU duplicada")
    assert preflight_node_batch(pb,["4","5"])["4"]["status"]=="OK — DADOS"
    assert not preflight_node_batch(pb,["8"])["8"]["status"].startswith("OK")
    first=batch_calc.results["4"]
    assert results_match_project(first,pb,True)
    changed=ProjectData.from_dict(pb.to_dict());changed.soil.sigma_adm_kpa=100
    assert not results_match_project(first,changed,True)
    assert batch_matches_project(batch_calc,pb)
    assert not batch_matches_project(batch_calc,changed)
    longwarn=["CRÍTICO: ELU 101 — momentos por faixas não convergiram"]*25+[
             "ELU 101 — perímetro de controlo recortado pelos bordos"]*60
    summary=summarized_technical_warnings(longwarn)
    assert len(summary)<len(longwarn) and any("CRÍTICO" in x for x in summary)
    # Regressão v1.9.3: um pilar encostado ao bordo é geometria válida.
    g_edge=Geometry(B=1.0,L=1.0,h=.50,bx=.30,ly=.30,column_offset_x=-.35,column_offset_y=0.,D=1.0)
    p_edge=ProjectData(geometry=g_edge)
    validate_project(p_edge)
    edges=column_edge_distances(g_edge)
    close(edges["left"],0.,1e-10,"pilar encostado à esquerda")
    close(edges["right"],.70,1e-10,"balanço direito")
    close(column_offset_at_edge(g_edge,"left")[0],-.35,1e-10,"posicionamento esquerda")
    close(column_offset_at_edge(g_edge,"right")[0],.35,1e-10,"posicionamento direita")
    close(column_offset_at_edge(g_edge,"bottom")[1],-.35,1e-10,"posicionamento inferior")
    close(column_offset_at_edge(g_edge,"top")[1],.35,1e-10,"posicionamento superior")
    # Regressão v1.9.4 — NÃO converter inadvertidamente uma sapata de bordo em centrada.
    px=capture_column_position(g_edge)
    assert px.reference_x=="left" and px.reference_y=="center"
    grew=Geometry(**asdict(g_edge));grew.B=2.0;grew.L=1.50
    apply_column_position(grew,px)
    close(grew.column_offset_x,-.85,1e-10,"implantaçao fixa no bordo esquerdo")
    close(column_edge_distances(grew)["left"],0.0,1e-10,"folga esquerda invariável")
    close(grew.column_offset_y,0.0,1e-10,"posição central em Y")
    # Modo explícito centro: mantém eX/EY mesmo se a sapata crescer.
    gcenter=Geometry(**asdict(g_edge));gcenter.position_reference_x="center"
    cc=capture_column_position(gcenter);gcenter.B=2.0
    apply_column_position(gcenter,cc)
    close(gcenter.column_offset_x,-.35,1e-10,"centro explicitamente fixo")
    # Quatro cantos, inclusive após ampliação assimétrica da planta.
    for k,xside,yside in (("bottom_left","left","bottom"),("bottom_right","right","bottom"),
                          ("top_left","left","top"),("top_right","right","top")):
        gx=Geometry(B=1.0,L=1.0,bx=.30,ly=.30)
        gx.column_offset_x,gx.column_offset_y=column_offset_at_edge(gx,k)
        gc=capture_column_position(gx)
        assert (gc.reference_x,gc.reference_y)==(xside,yside)
        gx.B=2.0;gx.L=1.6;apply_column_position(gx,gc)
        close(column_edge_distances(gx)[xside],0.,1e-10,k+' X')
        close(column_edge_distances(gx)[yside],0.,1e-10,k+' Y')
    # Contacto analítico: aumentar apenas o lado oposto à carga NÃO reduz qmax
    # num caso puramente axial na face do bordo, sem cargas distribuídas.
    c_small=solve_no_tension_contact(200.0,0.0,-70.0,1.0,1.0)
    c_pinned=solve_no_tension_contact(200.0,0.0,-170.0,2.0,1.0)
    c_false=solve_no_tension_contact(200.0,0.0,-70.0,2.0,1.0)
    close(c_small.q_max,888.888888889,1e-6,"pressão triangular inicial")
    close(c_pinned.q_max,c_small.q_max,1e-6,"pressão triangular com bordo fixo")
    assert c_false.q_max < .25*c_pinned.q_max  # falso benefício sem restrição
    # Folga arbitrária 0,10 m relativamente ao bordo, com dimensão alterada.
    gr=Geometry(B=1.0,L=1.0,bx=.30,ly=.30,column_offset_x=-.25,
                position_reference_x="left")
    grc=capture_column_position(gr);gr.B=2.0;apply_column_position(gr,grc)
    close(column_edge_distances(gr)['left'],.10,1e-10,"folga de projeto")
    assert ProjectData.from_dict(ProjectData(geometry=gr).to_dict()).geometry.position_reference_x=="left"
    # O mode auto em projetos antigos não deve fixar um bordo quando existe folga.
    grel=Geometry(B=1.0,L=1.0,bx=.30,ly=.30,column_offset_x=-.20)
    assert capture_column_position(grel).reference_x=="center"
    # Segurança: entrada com modo mal definido não é aceite.
    gbad=ProjectData(geometry=Geometry(position_reference_x="unknown"))
    try:validate_project(gbad)
    except CalculationError:pass
    else:raise AssertionError('Deve rejeitar referências de implantação inválidas')
    bad_edge=ProjectData.from_dict(p_edge.to_dict())
    bad_edge.geometry.column_offset_x=-.351
    try:
        validate_project(bad_edge)
    except CalculationError:
        pass
    else:
        raise AssertionError("O pilar que ultrapassa a base deveria ser rejeitado.")

    # Importação robusta de coordenadas UTF-16 CSV e conversão global -> local.
    raw_coords = ("Node;X (m);Y (m);Z (m);Support\n"
                  "15087;23,90;15,07;81,81;Pinned\n"
                  "15088;25,79;15,07;81,81;Pinned\n*;;;;\n")
    points = node_coordinates_from_text(raw_coords)
    assert len(points) == 2 and points['15087']['support'] == 'Pinned'
    places,center = supports_from_global_nodes(('15087','15088'), points,
             {'15087':(.30,.30,'rectangular'), '15088':(.30,.30,'circular')})
    close(places[0].x, -.945, 1e-10, 'pilar 15087 em local X')
    close(places[1].x,  .945, 1e-10, 'pilar 15088 em local X')
    close(center['x'],24.845,1e-10,'origem global')
    assert places[1].shape=='circular'
    assert len(ProjectData.from_dict(ProjectData(node_coordinates=points).to_dict()).node_coordinates)==2
    for bad in ("Node;X (m);Y (m);Z (m);Support\n1;0;0;0;\n1;1;1;1;",
                "Node;X (m);Y (m);Z (m);Support\n1;nan;0;0;"):
        try:node_coordinates_from_text(bad)
        except CalculationError:pass
        else:raise AssertionError('CSV de coordenadas inválido aceite')

    # Persistência do cadastro e de nomes individuais; sem alterar resultados resistentes.
    test_registry=[{'name':'S21','kind':'isolated','nodes':['15087']},
                   {'name':'VE01','kind':'strap','nodes':['15087','15088']}]
    names=ProjectData(foundation_name='S21',node_foundation_names={'15087':'S21'},
                      foundation_registry=test_registry)
    restored=ProjectData.from_dict(names.to_dict())
    assert restored.foundation_registry==test_registry and restored.node_foundation_names['15087']=='S21'
    try:validate_foundation_registry(test_registry+[test_registry[0]])
    except CalculationError:pass
    else:raise AssertionError('Cadastro com nomes duplicados não foi rejeitado')
    if verbose:
        print(f"{APP_NAME} {VERSION}: todos os testes internos passaram.")


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = argparse.ArgumentParser(description="Dimensionamento de fundações superficiais segundo EC7 e EC2, com âmbito de aplicação declarado.")
    parser.add_argument("--self-test", action="store_true", help="executa os testes internos")
    parser.add_argument("--extended-config",help="JSON da tipologia dupla/corrida/núcleo")
    parser.add_argument("--strap-config",help="JSON de pré-análise viga de equilíbrio")
    parser.add_argument("--strap-html",help="relatório HTML preliminar da viga de equilíbrio")
    parser.add_argument("--extended-xlsx",help="memória detalhada da nova tipologia")
    parser.add_argument("--extended-pdf",help="síntese PDF da nova tipologia")
    parser.add_argument("--extended-html",help="síntese HTML da nova tipologia")
    parser.add_argument("--input", help="ficheiro de projecto JSON")
    parser.add_argument("--html", help="exporta relatório HTML")
    parser.add_argument("--pdf", help="exporta o relatório síntese em PDF")
    parser.add_argument("--xlsx", help="exporta a memória de cálculo integral em XLSX")
    parser.add_argument("--no-gui", action="store_true", help="não inicia a interface gráfica")
    parser.add_argument("--reactions", help="CSV/XLSX com reações a importar para o projeto")
    parser.add_argument("--nodes", help="seleção de nós para cálculo conjunto, ex.: 1-5,8 ou TODOS")
    parser.add_argument("--preflight",action="store_true",help="valida entradas e combinações de cada nó sem calcular")
    parser.add_argument("--batch-xlsx",help="exporta síntese consolidada de todos os nós selecionados")
    parser.add_argument("--batch-zip",help="exporta ZIP otimizado com XLSX técnico + dados internos integrais JSON.gz por nó")
    parser.add_argument("--batch-pdf-html",action="store_true",help="inclui PDF e HTML de cada nó no ZIP")
    parser.add_argument("--batch-zip-legacy",action="store_true",help="gera XLSX bruto exaustivo antigo (muito demorado)")
    parser.add_argument("--auto-size-batch",action="store_true",help="dimensiona automaticamente cada nó selecionado")
    args = parser.parse_args(argv)
    if args.batch_pdf_html and not args.batch_zip:
        parser.error("--batch-pdf-html só pode ser usado juntamente com --batch-zip")
    if args.self_test:
        run_self_tests(True)
        extended.run_extended_self_tests(engine)
        run_strap_self_tests()
        print("Modelos complementares e viga de equilíbrio: testes internos passaram.")
        return 0
    if args.strap_html and not args.strap_config:
        parser.error("--strap-html exige --strap-config")
    if args.input or args.reactions or args.extended_config or args.strap_config:
        if args.input:
            with open(args.input, "r", encoding="utf-8") as f:
                project = ProjectData.from_dict(json.load(f))
        else:
            project=ProjectData()
        if args.reactions:
            project.reaction_table.rows=reaction_rows_from_file(args.reactions)
            project.reaction_table.source_name=Path(args.reactions).name
        if args.strap_config:
            raw=json.loads(Path(args.strap_config).read_text(encoding='utf-8'))
            model=StrapModel.from_dict(raw.get('strap',raw))
            r=calculate_strap(model,project)
            print(f'{model.name}: {r.status} | {len(r.cases)} situações verificadas')
            for c in r.cases:
                print(f'{c.case} {c.combination}: R1={c.R_edge:.3f} R2={c.R_inner:.3f} kN; '
                      f'q1={fmt(c.q_edge_kpa,3)} q2={fmt(c.q_inner_kpa,3)} kPa; '
                      f'Mv={fmt(c.M_beam_kNm,3)} kNm')
            if args.strap_html:Path(args.strap_html).write_text(strap_result_to_html(r),encoding='utf-8')
            return 1 if r.status=='NÃO OK' else 0
        if args.extended_config:
            raw=json.loads(Path(args.extended_config).read_text(encoding='utf-8'))
            model=extended.ExtendedProject.from_dict(raw.get('extended_foundation',raw))
            er=extended.calculate_extended(model,project,engine)
            print(f"{model.kind} — {er.status} | {len(er.cases)} combinações, {len(er.checks)} verificações")
            for case in extended.case_summary(er):print(f"{case['case']} {case['kind']}: qmax {case['qmax']:.3f} kPa, falhas {case['nonconformities']}, pendentes {case['pending']}")
            if args.extended_xlsx:extended.export_xlsx(er,args.extended_xlsx)
            if args.extended_pdf:extended.export_pdf(er,args.extended_pdf)
            if args.extended_html:extended.export_html(er,args.extended_html)
            return 1 if er.status=='NÃO OK' else 0
        batch_requested=bool(args.nodes or args.preflight or args.batch_xlsx or args.batch_zip or args.auto_size_batch)
        if batch_requested:
            nodes=parse_node_selection(args.nodes or project.batch_node_spec or "TODOS",available_reaction_nodes(project.reaction_table.rows))
            preflight=preflight_node_batch(project,nodes)
            for node,item in preflight.items():
                print(f"Nó {node}: {item['status']}" + (f" — {item['error']}" if item.get('error') else f" | ELU {item['elu']} | ELS {item['sls']} | {item['geometry']}"))
            if args.preflight:
                return 2 if any(x['status'].startswith('ERRO') for x in preflight.values()) else 0
            print(f"Cálculo conjunto: {len(nodes)} nós")
            batch=calculate_node_batch(project,nodes,auto_dimension=args.auto_size_batch)
            for node in nodes:
                item=_batch_node_summary(batch,node)
                print(f"Nó {node}: {item['status']}" + (f" — {item['error']}" if item.get('error') else f" | B={item['B']:.2f} L={item['L']:.2f} h={item['h']:.2f} m | armaduras {item['x']} / {item['y']}"))
            if args.batch_xlsx:export_batch_xlsx(batch,args.batch_xlsx)
            if args.batch_zip:export_batch_full_zip(batch,args.batch_zip,include_pdf=args.batch_pdf_html,include_html=args.batch_pdf_html,legacy_exhaustive_xlsx=args.batch_zip_legacy)
            print(f"Estado do lote: {batch.summary_status} — {len(batch.results)}/{len(nodes)} nós calculados")
            return 2 if batch.errors else 1 if any(r.overall_status=='NÃO OK' for r in batch.results.values()) else 0
        result = calculate_project(project)
        print(f"Estado global: {result.overall_status}")
        for check in result.checks:
            print(f"{check.status:9s} | {check.group:20s} | {check.name:45s} | util={fmt(check.utilization,3)}")
        if args.html:
            Path(args.html).write_text(result_to_html(result), encoding="utf-8")
        if args.pdf:
            export_pdf(result, args.pdf)
        if args.xlsx:
            export_xlsx(result, args.xlsx)
        return 0
    if args.no_gui:
        parser.error("--no-gui requer --input")
    if tk is None:
        raise SystemExit("Tkinter não está disponível neste Python.")
    root = tk.Tk()
    FootingsEC7GUI(root)
    root.mainloop()
    return 0


def _write_fatal_error_log(exc: BaseException) -> Path:
    """Regista erros fatais para que o diagnóstico não desapareça ao abrir por duplo clique."""
    try:
        base = Path(sys.argv[0]).resolve().parent
    except Exception:
        base = Path.cwd()
    log_path = base / "FootingsEC7_error.log"
    details = "".join(traceback.format_exception(type(exc), exc, exc.__traceback__))
    try:
        log_path.write_text(
            f"{APP_NAME} {VERSION} — erro fatal\n"
            f"Data: {datetime.now().isoformat(sep=' ', timespec='seconds')}\n"
            f"Python: {sys.version}\n\n{details}",
            encoding="utf-8",
        )
    except Exception:
        log_path = Path.cwd() / "FootingsEC7_error.log"
    return log_path


