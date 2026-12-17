# -*- coding: utf-8 -*-
"""
FootingsEC7.py
==============
Aplicação de cálculo e verificação de sapatas isoladas, com modelos
complementares de contacto GEO para sapatas duplas, corridas e núcleos, segundo:

- NP EN 1997-1:2010 + A1:2016 + Errata 1:2019 (EC7)
- NP EN 1992-1-1:2010 + A1:2019 (EC2)

O programa integra:
- contacto solo-sapata com ou sem levantamento, por solução numérica sem tracção;
- EC7 DA1, Combinações 1 e 2, para capacidade resistente ao carregamento;
- condições drenadas e não drenadas, incluindo excentricidade, força horizontal,
  inclinação da base e nível freático;
- verificação ao deslizamento;
- pressões de contacto em ELS e controlo opcional por tensão-limite de projecto;
- assentamentos por integração de deformações em camadas, segundo o espírito do
  método tensão-deformação do Anexo F do EC7;
- EC2: flexão, armadura mínima, corte unidireccional, punçoamento, compressão
  localizada e verificação de amarração;
- colagem directa e importação XLSX/CSV de tabelas Node/Case, com selecção de um nó e classificação das combinações ELS/ELU;
- integração estrutural por faixas, armadura superior quando necessária, amarração específica 9.8.2.2 e punçoamento em múltiplos perímetros;
- verificações de robustez numérica, rigidez, durabilidade, levantamento, torção no deslizamento e assentamentos/rotações por combinação;
- GUI, ficheiros de projeto JSON, relatório síntese HTML/PDF, memória de cálculo integral XLSX e dimensionamento automático.

Convenções:
- B: dimensão da sapata segundo x; L: dimensão segundo y [m].
- bx, ly: dimensões do pilar segundo x e y [m].
- N > 0: compressão [kN].
- Hx, Hy [kN]; Mx, My [kN.m], fornecidos no topo da sapata.
- A GUI aceita valores manuais ou reacções já combinadas do modelo global. O utilizador identifica as combinações ELS; as restantes são tratadas como ELU e verificadas segundo o modo DA1 seleccionado.

Limites de aplicação:
- sapata corrida: flexão/corte transversais por faixa de 1 m apenas sob carga
  e contacto invariantes no eixo da parede, além de GEO/ELS; outras verificações
  EC2 permanecem pendentes.
- modelos complementares dupla/corrida/núcleo: não são verificações
  estruturais EC2 finais. Consulte a aba Resultados.
- viga de equilíbrio: pré-análise 1D sem apoio da viga no solo, pressões
  uniformes impostas e sem compatibilidade real de assentamentos; NÃO é
  dimensionamento EC2 final. Eixos oblíquos admitidos com transformação local;
  ações transversais, água elevada e torção permanecem fora do domínio.
- sapata isolada rectangular, base plana e maciço aproximadamente homogéneo no
  mecanismo de rotura; depósitos fortemente estratificados, estabilidade global,
  liquefacção, interacção sísmica e rocha exigem análise específica;
- o cálculo de assentamentos requer módulos de deformabilidade representativos e
  não substitui a interpretação geotécnica do relatório de prospecção.

Autor: Eng.º Lutonda Tomalela
Versão: definida por VERSION
"""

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

try:
    import numpy as np
except ImportError as exc:  # pragma: no cover
    raise SystemExit("FootingsEC7 requer NumPy: pip install numpy") from exc

try:
    import tkinter as tk
    from tkinter import filedialog, messagebox, ttk, simpledialog
except ImportError:  # pragma: no cover
    tk = None
    ttk = None

APP_NAME = "FootingsEC7"
VERSION = "3.0.0"
GAMMA_W_DEFAULT = 9.81
EPS = 1.0e-12

# Catálogo de armaduras adotado para o projeto.
# Armaduras longitudinais: varões de flexão inferiores e superiores.
# Armaduras transversais: punçoamento e futuras soluções de esforço transverso.
LONGITUDINAL_BAR_DIAMETERS_MM = (10, 12, 16, 20, 25, 32)
TRANSVERSE_BAR_DIAMETERS_MM = (10, 12, 16)
STANDARD_REBAR_SPACINGS_MM = (100, 125, 150, 175, 200)

GUI_COLUMN_SHAPES = {"Retangular": "rectangular", "Circular": "circular"}
GUI_ANALYSIS_MODES = {
    "Drenada e não drenada": "both",
    "Drenada": "drained",
    "Não drenada": "undrained",
}
GUI_EC7_MODES = {
    "DA1 - combinações C1 e C2 separadas": "explicit_da1",
    "ELU genéricas — avaliação C1/M1 e C2/M2 (aproximação EC7)": "all_both",
    "DA1 - lista C2 explícita (modo avançado)": "separate_c2",
}
GUI_SOIL_INPUT_MODES = {"Analítico — parâmetros do terreno (EC7)": "parameters", "Tensão limite — valor fornecido": "limit"}
GUI_LIMIT_STATES = {"Tensão admissível — ELS (σadm)": "sls", "Resistência de cálculo — ELU (qRd)": "uls"}
GUI_QRD_SCOPES = {"C1 e C2 (documentado)": "both", "DA1-C1": "C1", "DA1-C2": "C2"}
GUI_SIGMA_TYPES = {"Bruta (gross)": "gross", "Líquida (net)": "net"}
GUI_POSITION_X = {
    "Automática — detetar contacto com bordo": "auto",
    "Centro da sapata — eX constante": "center",
    "Bordo esquerdo — folga constante": "left",
    "Bordo direito — folga constante": "right",
}
GUI_POSITION_Y = {
    "Automática — detetar contacto com bordo": "auto",
    "Centro da sapata — eY constante": "center",
    "Bordo inferior — folga constante": "bottom",
    "Bordo superior — folga constante": "top",
}
GUI_FZ_SIGNS = {"Compressão negativa": "negative", "Compressão positiva": "positive"}

# Classes normalizadas: NP EN 1992-1-1:2010, Quadro 3.1, fck cilíndrico.
EC2_CONCRETE_CLASSES = {
    "C12/15": 12, "C16/20": 16, "C20/25": 20, "C25/30": 25,
    "C30/37": 30, "C35/45": 35, "C40/50": 40, "C45/55": 45,
    "C50/60": 50, "C55/67": 55, "C60/75": 60, "C70/85": 70,
    "C80/95": 80, "C90/105": 90,
}
# Designações presentes nas listas de Documentos de Classificação do LNEC.
# A designação não prova, só por si, a certificação de determinado produto.
LNEC_STEEL_CLASSES = {"A400 NR": 400, "A500 NR": 500, "A500 NR SD": 500}
CUSTOM_CONCRETE = "Personalizado (fck manual)"
CUSTOM_STEEL = "Personalizado (fyk manual)"
FOUNDATION_TYPES = {
    "Sapata isolada": "isolated", "Sapata dupla": "combined",
    "Sapata corrida": "strip", "Sapata de núcleo": "core",
}



def _gui_label(mapping: Dict[str, str], code: str, fallback: str) -> str:
    return next((label for label, value in mapping.items() if value == code), fallback)


class CalculationError(ValueError):
    """Erro de dados ou impossibilidade física detectada pelo motor de cálculo."""


# -----------------------------------------------------------------------------
# Dados
# -----------------------------------------------------------------------------


@dataclass
class Geometry:
    B: float = 2.40
    L: float = 2.40
    h: float = 0.55
    bx: float = 0.40
    ly: float = 0.40
    column_shape: str = "rectangular"  # rectangular | circular (bx = diâmetro)
    column_offset_x: float = 0.0
    column_offset_y: float = 0.0
    position_reference_x: str = "auto"  # auto | center | left | right
    position_reference_y: str = "auto"  # auto | center | bottom | top
    D: float = 1.00
    action_height_above_base: float = 0.55
    base_inclination_deg: float = 0.0
    c_nom: float = 0.075
    nominal_bar_diameter_mm: float = 16.0
    gamma_concrete: float = 25.0
    gamma_backfill: float = 18.0



@dataclass
class Materials:
    fck: float = 25.0
    fyk: float = 500.0
    gamma_c: float = 1.50
    gamma_s: float = 1.15
    alpha_cc: float = 1.00
    c_min_dur_mm: float = 50.0
    delta_c_dev_mm: float = 10.0
    max_aggregate_mm: float = 20.0
    crack_width_limit_mm: float = 0.30
    steel_stress_limit_ratio: float = 0.80
    concrete_stress_limit_ratio: float = 0.60



@dataclass
class Soil:
    geotechnical_input_mode: str = "parameters"  # parameters | limit; sigma_adm (ficheiros legados)
    limit_state: str = "sls"  # sls (σadm) | uls (qRd)
    q_rd_kpa: float = 0.0  # resistência ELU fornecida independentemente
    q_rd_source: str = ""  # estudo, documento, data, condições
    q_rd_scope: str = ""  # C1 | C2 | both; obrigatório para qRd
    q_rd_basis: str = "effective"  # qRd referido à área efetiva e a pressões efetivas
    sigma_adm_kpa: float = 0.0
    sigma_adm_type: str = "gross" # gross | net
    sigma0_reference_kpa: float = -1.0 # obrigatório para a referência líquida
    allow_elu_reference: bool = False
    elu_reference_factor: float = 1.5 # explicitamente adotado pelo projetista, não fixado pelo EC7
    sigma_adm_source: str = "" # estudo geotécnico, documento, data, ressalvas
    estimated_elu_enabled: bool = False  # adesão explícita; distinta do legado desativado
    estimated_elu_factor: float = 1.5  # hipótese do projetista, não coeficiente EC7
    analysis_mode: str = "both"  # drained, undrained, both
    phi_k_deg: float = 30.0
    c_k: float = 0.0
    cu_k: float = 75.0
    gamma_unsat: float = 18.0
    gamma_sat: float = 20.0
    gamma_water: float = GAMMA_W_DEFAULT
    water_table_depth: float = 10.0  # abaixo do terreno; negativo = acima do terreno
    interface_delta_ratio: float = 1.0
    base_air_water_access: bool = False
    include_passive_resistance: bool = False
    passive_resistance_kN: float = 0.0
    passive_mobilisation_factor: float = 0.0
    q_sls_limit: float = 0.0
    min_contact_ratio_sls_pct: float = 0.0
    settlement_limit_mm: float = 25.0
    differential_settlement_limit_mm: float = 15.0
    angular_distortion_limit_ratio: float = 500.0



@dataclass
class ActionSet:
    name: str
    N: float
    Hx: float = 0.0
    Hy: float = 0.0
    Mx: float = 0.0
    My: float = 0.0
    Mz: float = 0.0
    node: str = ""
    case: str = ""


@dataclass
class ReactionRow:
    node: str
    case: str
    label: str = ""
    FX: float = 0.0
    FY: float = 0.0
    FZ: float = 0.0
    MX: float = 0.0
    MY: float = 0.0
    MZ: float = 0.0
    active: bool = True


@dataclass
class ReactionTableConfig:
    rows: List[ReactionRow] = field(default_factory=list)
    selected_node: str = ""
    sls_cases: str = ""  # característica / genérica
    sls_frequent_cases: str = ""
    sls_quasi_permanent_cases: str = ""
    c1_cases: str = ""
    c2_cases: str = ""
    ec7_mode: str = "all_both"  # all_both | explicit_da1 | separate_c2 (compatibilidade)
    fz_compression_sign: str = "negative"  # negative | positive
    invert_transverse_and_moments: bool = True
    source_name: str = ""
    da1_generation_reference: str = ""  # prova documental da exportação A1/M1 e A2/M2; não inferida de IDs



@dataclass
class SoilLayer:
    thickness: float
    oedometric_modulus_mpa: float
    description: str = ""
    poisson_ratio: float = 0.30
    compression_index: float = 0.0
    recompression_index: float = 0.0
    void_ratio: float = 0.0
    preconsolidation_kpa: float = 0.0
    secondary_index: float = 0.0


@dataclass
class ProjectData:
    project_name: str = ""
    foundation_name: str = ""  # nome da sapata isolada selecionada
    node_foundation_names: Dict[str, str] = field(default_factory=dict)  # nomes individuais no lote
    foundation_registry: List[Dict[str, Any]] = field(default_factory=list)  # cadastro de fundações na planta
    author: str = ""
    notes: str = ""
    geometry: Geometry = field(default_factory=Geometry)
    materials: Materials = field(default_factory=Materials)
    soil: Soil = field(default_factory=Soil)
    actions_c1: ActionSet = field(
        default_factory=lambda: ActionSet("DA1 - Combinação 1", 1000.0, 0.0, 0.0, 0.0, 0.0)
    )
    actions_c2: ActionSet = field(
        default_factory=lambda: ActionSet("DA1 - Combinação 2", 850.0, 0.0, 0.0, 0.0, 0.0)
    )
    actions_sls: ActionSet = field(
        default_factory=lambda: ActionSet("ELS", 700.0, 0.0, 0.0, 0.0, 0.0)
    )
    reaction_table: ReactionTableConfig = field(default_factory=ReactionTableConfig)
    batch_node_spec: str = ""  # seleção para cálculo em lote; lista/intervalos ou TODOS
    node_geometries: Dict[str, Dict[str, Any]] = field(default_factory=dict)
    extended_foundation: Dict[str, Any] = field(default_factory=dict)
    node_coordinates: Dict[str, Dict[str, Any]] = field(default_factory=dict)
    node_coordinates_source: str = ""
    linear_actions: Dict[str, Any] = field(default_factory=dict)  # arquivo importado na aba Ações
    linear_elu_cases: str = ""
    linear_foundation_paths: List[Dict[str, Any]] = field(default_factory=list)
    selected_foundation_type: str = "isolated"  # organização de GUI; não altera motor
    concrete_class_label: str = ""  # designação selecionada; não modifica fck
    steel_class_label: str = ""  # ductilidade: A500 NR e A500 NR SD são distintos
    action_reference_policy: str = "registered"  # legacy explicit reference; footing_top = h
    network_punching_beta_mode: str = "general"  # explicit simplified comparison on connected plates
    network_geometry_lock: Dict[str, Any] = field(default_factory=dict)  # optional audit manifest; never a calculation gate
    independent_mef_settings: Dict[str, Any] = field(default_factory=dict)  # explicit experimental whole-project route
    layers: List[SoilLayer] = field(
        default_factory=lambda: [SoilLayer(2.0, 20.0, "Camada 1"), SoilLayer(3.0, 35.0, "Camada 2")]
    )

    def to_dict(self) -> Dict[str, Any]:
        raw=asdict(self)
        # Compatibilidade de leitura sem perpetuar o fator ELU legado nos JSON novos.
        raw["soil"].pop("allow_elu_reference",None)
        raw["soil"].pop("elu_reference_factor",None)
        return raw

    @staticmethod
    def from_dict(data: Dict[str, Any]) -> "ProjectData":
        p = ProjectData()
        p.project_name = str(data.get("project_name", p.project_name))
        p.foundation_name = str(data.get("foundation_name", ""))
        p.node_foundation_names = {str(k):str(v) for k,v in (data.get("node_foundation_names", {}) or {}).items()}
        p.foundation_registry = validate_foundation_registry(data.get("foundation_registry", []))
        p.author = str(data.get("author", p.author))
        p.selected_foundation_type = str(data.get("selected_foundation_type", "isolated"))
        if p.selected_foundation_type not in FOUNDATION_TYPES.values():
            p.selected_foundation_type = "isolated"
        p.concrete_class_label = str(data.get("concrete_class_label", ""))
        p.steel_class_label = str(data.get("steel_class_label", ""))
        p.notes = str(data.get("notes", p.notes))
        p.geometry = Geometry(**data.get("geometry", {}))
        p.materials = Materials(**data.get("materials", {}))
        raw_soil = dict(data.get("soil", {}) or {})
        # Preservar a representação legada sigma_adm nos JSON existentes.
        # A compatibilidade semântica é tratada por soil_limit; a GUI apresentará
        # o novo rótulo, mas só altera o modo na gravação/recalculo.
        # Um projeto legado que usava a conversão ELU obsoleta pode ser aberto;
        # esse método é desligado e os resultados antigos devem ser recalculados.
        if raw_soil.get("allow_elu_reference"):
            raw_soil["allow_elu_reference"] = False
            p.notes += "\nNota de migração V2.0.1: comparação ELU de σadm desativada; forneça qRd próprio."
        p.soil = Soil(**raw_soil)
        p.actions_c1 = ActionSet(**data.get("actions_c1", asdict(p.actions_c1)))
        p.actions_c2 = ActionSet(**data.get("actions_c2", asdict(p.actions_c2)))
        p.actions_sls = ActionSet(**data.get("actions_sls", asdict(p.actions_sls)))
        rt = data.get("reaction_table", {}) or {}
        p.reaction_table = ReactionTableConfig(
            rows=[ReactionRow(**row) for row in rt.get("rows", [])],
            selected_node=str(rt.get("selected_node", "")),
            sls_cases=str(rt.get("sls_cases", "")),
            sls_frequent_cases=str(rt.get("sls_frequent_cases", "")),
            sls_quasi_permanent_cases=str(rt.get("sls_quasi_permanent_cases", "")),
            c1_cases=str(rt.get("c1_cases", "")),
            c2_cases=str(rt.get("c2_cases", "")),
            ec7_mode=str(rt.get("ec7_mode", "all_both")),
            fz_compression_sign=str(rt.get("fz_compression_sign", "negative")),
            invert_transverse_and_moments=bool(rt.get("invert_transverse_and_moments", True)),
            source_name=str(rt.get("source_name", "")),
            da1_generation_reference=str(rt.get("da1_generation_reference", "")),
        )
        p.batch_node_spec = str(data.get("batch_node_spec", ""))
        p.node_geometries = {str(k): dict(v) for k,v in (data.get("node_geometries", {}) or {}).items()}
        p.extended_foundation = dict(data.get("extended_foundation", {}) or {})
        p.node_coordinates = {str(k):dict(v) for k,v in (data.get("node_coordinates", {}) or {}).items()}
        p.node_coordinates_source = str(data.get("node_coordinates_source", ""))
        p.linear_actions = dict(data.get("linear_actions", {}) or {})
        p.linear_elu_cases = str(data.get("linear_elu_cases", ""))
        p.linear_foundation_paths = [dict(x) for x in (data.get("linear_foundation_paths", []) or [])]
        p.action_reference_policy = str(data.get('action_reference_policy','registered'))
        if p.action_reference_policy not in ('registered','footing_top'):
            raise CalculationError('Política de altura de referência desconhecida.')
        p.network_punching_beta_mode = str(data.get('network_punching_beta_mode','general'))
        if p.network_punching_beta_mode not in ('general','simplified'):
            raise CalculationError('Método de β de rede desconhecido.')
        from .network_geometry_lock import validate_lock
        p.network_geometry_lock = validate_lock(data.get('network_geometry_lock',{}))
        p.independent_mef_settings = dict(data.get("independent_mef_settings", {}) or {})
        p.layers = [SoilLayer(**row) for row in data.get("layers", [])]
        from .action_reference import apply_top_reference
        return apply_top_reference(p)




def validate_foundation_registry(items: Any) -> List[Dict[str, Any]]:
    """Não pressupõe resistência nem dimensões das fundações: apenas cadastro geométrico."""
    if not isinstance(items, list):
        raise CalculationError("Cadastro de fundações inválido: esperada uma lista.")
    result=[]; used=set()
    for item in items:
        if not isinstance(item, dict):
            raise CalculationError("Fundação inválida no cadastro do projeto.")
        name=str(item.get('name','')).strip()
        kind=str(item.get('kind','')).strip()
        nodes=[str(v).strip() for v in item.get('nodes', [])]
        if not name or len(name)>90 or any(ch in name for ch in '\r\n\t'):
            raise CalculationError('A designação da fundação deve ter 1–90 caracteres, numa linha.')
        if name.casefold() in used:
            raise CalculationError(f'Designação de fundação repetida: {name}')
        used.add(name.casefold())
        if kind not in ('isolated','combined','strip','core','strap','network'):
            raise CalculationError(f'{name}: tipologia desconhecida.')
        if not nodes or any(not n for n in nodes) or len(set(nodes))!=len(nodes):
            raise CalculationError(f'{name}: lista de nós inválida.')
        if kind in ('combined','strap') and len(nodes)!=2:
            raise CalculationError(f'{name}: são necessários exatamente dois nós.')
        if kind=='network' and len(nodes)<2:
            raise CalculationError(f'{name}: conjunto requer nós de pelo menos duas fundações.')
        if kind=='isolated' and len(nodes)!=1:
            raise CalculationError(f'{name}: é necessário exatamente um nó.')
        cleaned={'name':name,'kind':kind,'nodes':nodes}
        if isinstance(item.get('geometry'),dict):cleaned['geometry']=dict(item['geometry'])
        if isinstance(item.get('extended'),dict):cleaned['extended']=dict(item['extended'])
        if isinstance(item.get('strap'),dict):cleaned['strap']=dict(item['strap'])
        if isinstance(item.get('network'),dict):cleaned['network']=dict(item['network'])
        if isinstance(item.get('placement'),dict):cleaned['placement']=dict(item['placement'])
        if 'confirmed_point_supports' in item:
            if kind not in ('strip','core'):raise CalculationError(f'{name}: pilares adicionais só em corridas/núcleos.')
            from .point_supports import clean_points
            cleaned['confirmed_point_supports']=clean_points(item['confirmed_point_supports'])
        if 'wall_axis_eccentricity' in item:
            if kind not in ('strip','core') or not isinstance(item['wall_axis_eccentricity'],dict):
                raise CalculationError(f'{name}: confirmação de excentricidade de parede inválida.')
            meta=item['wall_axis_eccentricity']
            try:
                dx,dy=float(meta['dx_m']),float(meta['dy_m'])
            except (TypeError,ValueError,KeyError) as exc:
                raise CalculationError(f'{name}: confirmação sem vector XY numérico.') from exc
            if not all(math.isfinite(v) and abs(v)<=10 for v in (dx,dy)):
                raise CalculationError(f'{name}: excentricidade não finita ou fora do intervalo.')
            ref=str(meta.get('actions_reference','unverified'))
            if ref not in ('unverified','physical_wall_axis','imported_node'):
                raise CalculationError(f'{name}: referencial de reacções inválido.')
            cleaned['wall_axis_eccentricity']={
                'confirmed':meta.get('confirmed') is True,'dx_m':dx,'dy_m':dy,
                'actions_reference':ref,'source':str(meta.get('source',''))[:250]}
        if isinstance(item.get('linear_paths'),list):
            paths=[]
            for path in item['linear_paths']:
                if not isinstance(path,dict) or not isinstance(path.get('nodes'),list):
                    raise CalculationError(f'{name}: trajetória linear inválida.')
                ids=[str(n).strip() for n in path['nodes']]
                if len(ids)<2 or len(set(ids))!=len(ids) or any(not n for n in ids):
                    raise CalculationError(f'{name}: polilinha com menos de dois nós distintos.')
                if any(n not in nodes for n in ids):
                    raise CalculationError(f'{name}: polilinha com nós não associados ao cadastro.')
                paths.append({'nodes':ids,'closed':bool(path.get('closed',False))})
            cleaned['linear_paths']=paths
        if isinstance(item.get('calculation'),dict):
            c=item['calculation']
            cleaned['calculation']={k:str(c[k]) for k in ('status','source','timestamp','scope','note','fingerprint','software_version') if k in c}
        result.append(cleaned)
    return result

@dataclass
class ContactResult:
    V: float
    Mx: float
    My: float
    a: float
    b: float
    c: float
    q_min: float
    q_max: float
    q_corners: Dict[str, float]
    full_contact: bool
    contact_area: float
    contact_ratio: float
    iterations: int
    residual_norm: float
    order_used: int = 0
    equilibrium_force_error_kN: float = 0.0
    equilibrium_mx_error_kNm: float = 0.0
    equilibrium_my_error_kNm: float = 0.0
    centroid_x_m: float = 0.0
    centroid_y_m: float = 0.0
    contact_polygon: List[Tuple[float, float]] = field(default_factory=list)

    def pressure(self, x: Any, y: Any) -> Any:
        return np.maximum(0.0, self.a + self.b * np.asarray(x) + self.c * np.asarray(y))



@dataclass
class Check:
    group: str
    name: str
    value: float
    limit: float
    unit: str
    utilization: float
    status: str
    reference: str
    note: str = ""


@dataclass
class Reinforcement:
    direction: str
    MEd_kNm_per_m: float
    As_required_mm2_per_m: float
    As_min_mm2_per_m: float
    As_design_mm2_per_m: float
    diameter_mm: int
    spacing_mm: int
    As_provided_mm2_per_m: float
    d_mm: float
    z_mm: float
    x_mm: float
    max_spacing_mm: float


@dataclass
class CalculationResult:
    project: ProjectData
    contacts: Dict[str, ContactResult]
    bearing: List[Dict[str, Any]]
    sliding: List[Dict[str, Any]]
    checks: List[Check]
    reinforcement: Dict[str, Reinforcement]
    structural: Dict[str, Any]
    settlement: Dict[str, Any]
    warnings: List[str]
    assumptions: List[str]
    calculated_at: str = field(default_factory=lambda: __import__("datetime").datetime.now().astimezone().isoformat(timespec="seconds"))

    @property
    def overall_status(self) -> str:
        failed = any(c.status == "NÃO OK" for c in self.checks)
        review = any(c.status == "VERIFICAR" for c in self.checks)
        if failed:
            return "NÃO OK"
        if review or self.warnings:
            return "VERIFICAR"
        return "OK"


# -----------------------------------------------------------------------------
# Utilitários matemáticos
# -----------------------------------------------------------------------------


