"""FootingsEC7: módulo extended (v1.14.0)."""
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
from .soil_limit import is_limit, is_sls_limit, is_uls_limit, qrd_comparison, is_estimated_elu, estimated_elu_comparison, estimated_elu_note
from .data import tk, ttk, filedialog, messagebox, simpledialog

from . import calc as engine
from .data import CalculationError, Geometry, ProjectData, VERSION
from .calc import _net_line_moments, _reduced_shear_line, design_flexural_reinforcement, _anchorage_lbd_for_stress
from .foundation import foundation_distributed_load, shear_resistance_vrdc
from .action_reference import base_moments
from .wall_geometry import wall_rectangle, wall_network_bounds

class ExtendedInputError(ValueError):
    pass


@dataclass
class ColumnSupport:
    node: str
    x: float
    y: float
    bx: float = 0.35
    ly: float = 0.35
    shape: str = 'rectangular'  # rectangular | circular; círculos usam bx=ly=diâmetro

    @property
    def diameter(self) -> float:
        return self.bx if self.shape == 'circular' else 0.0


def supports_intersect(a: ColumnSupport, b: ColumnSupport, tol: float = 1e-9) -> bool:
    """Interseção geométrica real das secções; tangência não é sobreposição."""
    dx, dy = abs(a.x-b.x), abs(a.y-b.y)
    if a.shape == 'circular' and b.shape == 'circular':
        return math.hypot(dx,dy) < (a.bx+b.bx)/2-tol
    if a.shape == 'rectangular' and b.shape == 'rectangular':
        return dx < (a.bx+b.bx)/2-tol and dy < (a.ly+b.ly)/2-tol
    circle,rect = (a,b) if a.shape == 'circular' else (b,a)
    nearest_x = max(abs(circle.x-rect.x)-rect.bx/2,0.0)
    nearest_y = max(abs(circle.y-rect.y)-rect.ly/2,0.0)
    return math.hypot(nearest_x,nearest_y) < circle.bx/2-tol



@dataclass
class WallSegment:
    x1: float
    y1: float
    x2: float
    y2: float
    thickness: float = 0.20
    source_id: str = ""  # opcional: ID da reação por metro associada ao troço


@dataclass
class LineCase:
    case: str
    kind: str
    N_per_m: float
    Hx_per_m: float = 0.0
    Hy_per_m: float = 0.0
    Mx_per_m: float = 0.0
    My_per_m: float = 0.0
    Mz_per_m: float = 0.0


@dataclass
class ExtendedProject:
    kind: str = 'combined'  # combined | strip | core
    name: str = 'Fundação F1'
    B: float = 3.0  # eixo global X
    L: float = 1.8  # eixo global Y
    h: float = 0.55
    D: float = 1.00
    reference_height: float = 0.55
    supports: List[ColumnSupport] = field(default_factory=list)
    walls: List[WallSegment] = field(default_factory=list)
    line_cases: List[LineCase] = field(default_factory=list)
    line_source_id: str = ''  # ID de origem para corrida uniformemente carregada
    core_line_cases: Dict[str, List[LineCase]] = field(default_factory=dict)
    allow_split_segments: bool = False  # polilinhas: várias parcelas tributárias do mesmo ID
    wall_x: float = 0.0  # sapata corrida: distância do eixo à origem, na direção X
    wall_y: float = 0.0  # sapata corrida uniforme: excentricidade longitudinal Y [m]
    wall_length: float = 0.0  # 0 = comprimento total L (compatibilidade de ficheiros antigos)
    wall_thickness: float = .25

    @property
    def effective_wall_length(self) -> float:
        return self.L if self.wall_length == 0 else self.wall_length
    global_node: str = ''  # sapata de núcleo: nó representativo da resultante
    min_flexure_points: int = 81
    frame: Dict[str,float] = field(default_factory=dict)  # origem global e ângulo do eixo X local

    def to_dict(self):
        data=asdict(self)
        if not self.frame: data.pop("frame",None)  # preservar os JSON e assinaturas antigas
        return data

    @staticmethod
    def from_dict(raw: Dict[str, Any]) -> 'ExtendedProject':
        copied = dict(raw)
        copied['supports'] = [ColumnSupport(**v) for v in raw.get('supports', [])]
        copied['walls'] = [WallSegment(**v) for v in raw.get('walls', [])]
        copied['line_cases'] = [LineCase(**v) for v in raw.get('line_cases', [])]
        copied['core_line_cases'] = {str(n):[LineCase(**r) for r in rows] for n,rows in raw.get('core_line_cases', {}).items()}
        return ExtendedProject(**copied)


@dataclass
class ExtendedCheck:
    group: str
    name: str
    case: str
    value: Optional[float]
    limit: Optional[float]
    utilization: Optional[float]
    status: str
    unit: str = ''
    reference: str = ''
    note: str = ''


@dataclass
class ExtendedCaseResult:
    case: str
    kind: str
    resultant: Dict[str, float]
    contact: Dict[str, Any]
    geo: List[Dict[str, Any]]
    checks: List[ExtendedCheck]
    longitudinal: Optional[Dict[str, Any]] = None


@dataclass
class ExtendedResult:
    project: ExtendedProject
    cases: List[ExtendedCaseResult]
    checks: List[ExtendedCheck]
    warnings: List[str]
    methods: List[str]
    source_project: Dict[str, Any]
    calculated_at: str = field(default_factory=lambda: datetime.now().astimezone().isoformat(timespec="seconds"))

    @property
    def status(self):
        if any(c.status == 'NÃO OK' for c in self.checks):
            return 'NÃO OK'
        return 'VERIFICAR' if self.warnings or any(c.status == 'VERIFICAR' for c in self.checks) else 'OK'


def _finite(value, label):
    try: v = float(str(value).replace(',','.'))
    except (TypeError, ValueError): raise ExtendedInputError(f'{label}: valor numérico inválido.')
    if not math.isfinite(v): raise ExtendedInputError(f'{label}: não finito.')
    return v


def _validate_distributed_segments(p: ExtendedProject, *, core: bool) -> None:
    """Nunca integra kN/m em kN sem IDs, comprimentos e posições explícitos."""
    if not p.core_line_cases:
        return
    if p.line_cases:
        raise ExtendedInputError('Não misture reações uniformes e ações de troços: risco de dupla contagem.')
    if p.global_node or p.supports:
        raise ExtendedInputError('Não misture ações por troço com reações nodais totais: risco de dupla contagem.')
    ids=[w.source_id for w in p.walls]
    if any(not n for n in ids) or (len(set(ids))!=len(ids) and not p.allow_split_segments) or set(ids)!=set(p.core_line_cases):
        raise ExtendedInputError('Cada ID de reação por metro deve corresponder a um troço distinto de parede.')
    if core and len(set(ids))<2:
        raise ExtendedInputError('Núcleo: indique pelo menos dois troços.')
    signatures=None
    for node,rows in p.core_line_cases.items():
        current={(r.case,r.kind) for r in rows}
        if not rows or len({r.case for r in rows})!=len(rows):
            raise ExtendedInputError(f'ID {node}: faltam ações ou existem combinações repetidas.')
        if signatures is None:signatures=current
        elif current!=signatures:
            raise ExtendedInputError('Troços de parede com combinações diferentes.')
        for r in rows:
            if r.kind not in ('ELU','ELS_C','ELS_F','ELS_QP'):
                raise ExtendedInputError(f'ID {node}: classificação ELU/ELS inválida.')
            for key in ('N_per_m','Hx_per_m','Hy_per_m','Mx_per_m','My_per_m','Mz_per_m'):
                _finite(getattr(r,key),f'ID {node}: {key}')
    for w in p.walls:
        for key in ('x1','y1','x2','y2','thickness'):_finite(getattr(w,key),f'Parede {w.source_id}: {key}')
        if w.thickness<=0 or math.hypot(w.x2-w.x1,w.y2-w.y1)<1.e-8:
            raise ExtendedInputError(f'Parede {w.source_id}: comprimento ou espessura inválidos.')
        for x,y in wall_rectangle(w):
            if abs(x)>p.B/2+1.e-9 or abs(y)>p.L/2+1.e-9:
                raise ExtendedInputError(f'Parede {w.source_id} fora dos limites físicos da fundação, incluindo espessura perpendicular ao troço.')


def validate_extended(p: ExtendedProject):
    if p.kind not in ('combined', 'strip', 'core'):
        raise ExtendedInputError('Tipologia inválida. Use combined, strip ou core.')
    for key in ('B', 'L', 'h', 'D'):
        value=_finite(getattr(p, key), key)
        if value <= 0: raise ExtendedInputError(f'{key} deve ser positivo.')
    if p.h>p.D:
        raise ExtendedInputError('A profundidade de fundação D deve ser >= h.')
    if p.B>50 or p.L>100:
        raise ExtendedInputError('Dimensão fora da faixa analisada; confirme o modelo estrutural.')
    if p.frame:
        if p.kind not in ('strip','core') or not p.core_line_cases or not p.walls or p.supports or p.global_node:
            raise ExtendedInputError('Referencial de implantação explícito exige paredes com ações por troço.')
        for k in ('origin_x','origin_y','angle_deg'):
            _finite(p.frame.get(k),f'Referencial: {k}')
    z=_finite(p.reference_height,'Altura das reações')
    if z<0: raise ExtendedInputError('Altura das reações não pode ser negativa.')
    if p.kind=='combined':
        if len(p.supports)!=2 or p.supports[0].node==p.supports[1].node:
            raise ExtendedInputError('A sapata dupla requer dois nós distintos, um por pilar.')
        for s in p.supports:
            for k in ('x','y','bx','ly'): _finite(getattr(s,k),f'Pilar {s.node}: {k}')
            if s.shape not in ('rectangular','circular'):
                raise ExtendedInputError(f'Pilar {s.node}: forma não suportada ({s.shape}).')
            if s.bx<=0 or s.ly<=0: raise ExtendedInputError('Dimensão do pilar deve ser positiva.')
            if s.shape=='circular' and abs(s.bx-s.ly)>1e-8:
                raise ExtendedInputError(f'Pilar {s.node}: secção circular requer bx=ly=diâmetro.')
            if abs(s.x)+s.bx/2>p.B/2+1e-9 or abs(s.y)+s.ly/2>p.L/2+1e-9:
                raise ExtendedInputError(f'Pilar {s.node} ultrapassa a base da sapata.')
        a,b=p.supports
        if supports_intersect(a,b):
            raise ExtendedInputError('As secções dos dois pilares sobrepõem-se.')
    if p.kind=='strip':
        for attr in ('wall_x','wall_y','wall_length','wall_thickness'):
            _finite(getattr(p,attr),f'Corrida: {attr}')
        if p.wall_thickness<=0 or abs(p.wall_x)+p.wall_thickness/2>p.B/2:
            raise ExtendedInputError('A parede da sapata corrida não cabe na largura B.')
        if not p.core_line_cases:
            if p.wall_length < 0 or p.effective_wall_length <= 0:
                raise ExtendedInputError('O comprimento da parede deve ser positivo; 0 equivale a L.')
            if abs(p.wall_y)+p.effective_wall_length/2 > p.L/2+1e-9:
                raise ExtendedInputError('Parede fora da fundação em Y: |eY| + comprimento/2 deve ser ≤ L/2.')
        if not p.line_cases and not p.core_line_cases:
            raise ExtendedInputError('Introduza ações por metro da sapata corrida.')
        if p.core_line_cases:_validate_distributed_segments(p,core=False)
        if len({r.case for r in p.line_cases}) != len(p.line_cases):
            raise ExtendedInputError('Combinações repetidas no quadro de esforços por metro.')
        for r in p.line_cases:
            if r.kind not in ('ELU','ELS_C','ELS_F','ELS_QP'):
                raise ExtendedInputError(f'Combinação {r.case}: tipo ELU/ELS_C/ELS_F/ELS_QP inválido.')
            for k in ('N_per_m','Hx_per_m','Hy_per_m','Mx_per_m','My_per_m','Mz_per_m'):
                _finite(getattr(r,k),f'Combinação {r.case}: {k}')
    if p.kind=='core':
        if p.supports:
            if len({s.node for s in p.supports})!=len(p.supports):
                raise ExtendedInputError('Nós repetidos nas reações do núcleo.')
            for s in p.supports:
                if abs(s.x)>p.B/2 or abs(s.y)>p.L/2:
                    raise ExtendedInputError(f'Reação do nó {s.node} fora da área da sapata.')
        if p.core_line_cases:
            _validate_distributed_segments(p,core=True)
            if p.global_node or p.supports:
                raise ExtendedInputError('Núcleo: não misture reações por metro com nós de reação total; risco de dupla contagem.')
            wall_ids=[w.source_id for w in p.walls]
            if any(not n for n in wall_ids) or (len(set(wall_ids))!=len(wall_ids) and not p.allow_split_segments):
                raise ExtendedInputError('Núcleo: associe a cada troço o ID da reação por metro; repetições só são permitidas para parcelas de polilinha confirmadas.')
            if set(wall_ids)!=set(p.core_line_cases):
                raise ExtendedInputError('Núcleo: os IDs dos troços não coincidem com os identificadores importados.')
            cases=None
            for node,rows in p.core_line_cases.items():
                current={(r.case,r.kind) for r in rows}
                if len({r.case for r in rows})!=len(rows):
                    raise ExtendedInputError(f'Núcleo: combinação duplicada no ID {node}.')
                if cases is None:cases=current
                elif current!=cases:raise ExtendedInputError('Núcleo: diferentes conjuntos de combinações entre as paredes.')
                for r in rows:
                    if r.kind not in ('ELU','ELS_C','ELS_F','ELS_QP'):
                        raise ExtendedInputError(f'Combinação {r.case}: classificação inválida.')
                    for attr in ('N_per_m','Hx_per_m','Hy_per_m','Mx_per_m','My_per_m','Mz_per_m'):
                        _finite(getattr(r,attr),attr)
        elif not p.global_node and not p.supports:
            raise ExtendedInputError('O núcleo requer um nó global, vários nós com ações totais OU reações por metro associadas aos troços.')
        if len(p.walls)<2: raise ExtendedInputError('Defina pelo menos dois troços de parede para o núcleo.')
        for i,w in enumerate(p.walls,1):
            for key in ('x1','y1','x2','y2','thickness'): _finite(getattr(w,key),f'Parede {i}, {key}')
            if w.thickness<=0 or math.hypot(w.x2-w.x1,w.y2-w.y1)<1e-6:
                raise ExtendedInputError(f'Parede {i}: comprimento/espessura inválido.')
            # Limites exatos da faixa perpendicular ao troço, também oblíquo.
            for x,y in wall_rectangle(w):
                if abs(x)>p.B/2+1e-9 or abs(y)>p.L/2+1e-9:
                    raise ExtendedInputError(f'Parede {i} ultrapassa a base, incluindo espessura perpendicular.')


def parse_supports(text: str) -> List[ColumnSupport]:
    """Formatos compatíveis:
    Nó; x; y; bx; ly               (retangular legado)
    Nó; x; y; RECT; bx; ly         (retangular explícito)
    Nó; x; y; CIRC; diâmetro       (circular)
    As dimensões/centros estão em metros relativamente ao centro da sapata.
    """
    result=[]
    for n,line in enumerate(text.splitlines(),1):
        if not line.strip() or line.lstrip().startswith('#'):continue
        parts=[x.strip() for x in (line.split(';') if ';' in line else line.split(','))]
        if len(parts) not in (5,6) or not parts[0]:
            raise ExtendedInputError(f'Pilares, linha {n}: use nó;x;y;bx;ly ou nó;x;y;CIRC;diâmetro.')
        node=parts[0]
        x,y=(_finite(v,f'Pilares linha {n}') for v in parts[1:3])
        if len(parts)==5 and parts[3].strip().upper() in ('CIRC','CIRCULAR','Ø'):
            d=_finite(parts[4],f'Pilar circular {node}: diâmetro')
            if d<=0:raise ExtendedInputError(f'Pilar circular {node}: diâmetro deve ser positivo.')
            result.append(ColumnSupport(node,x,y,d,d,'circular'))
        elif len(parts)==6 and parts[3].strip().upper() in ('RECT','RET','RETANGULAR'):
            bx,ly=(_finite(v,f'Pilar {node}') for v in parts[4:6])
            result.append(ColumnSupport(node,x,y,bx,ly,'rectangular'))
        elif len(parts)==5:
            bx,ly=(_finite(v,f'Pilar {node}') for v in parts[3:5])
            result.append(ColumnSupport(node,x,y,bx,ly,'rectangular'))
        else:
            raise ExtendedInputError(f'Pilares, linha {n}: forma inválida; use RECT ou CIRC.')
    return result


def format_support(s: ColumnSupport) -> str:
    if s.shape == 'circular':
        return f'{s.node}; {s.x:g}; {s.y:g}; CIRC; {s.bx:g}'
    return f'{s.node}; {s.x:g}; {s.y:g}; {s.bx:g}; {s.ly:g}'


def parse_walls(text: str)->List[WallSegment]:
    result=[]
    for n,line in enumerate(text.splitlines(),1):
        if not line.strip() or line.lstrip().startswith('#'):continue
        parts=[x.strip() for x in (line.split(';') if ';' in line else line.split(','))]
        if len(parts) not in (5,6):
            raise ExtendedInputError(f'Paredes, linha {n}: use x1;y1;x2;y2;espessura[;ID reação por metro].')
        geometry=[_finite(v,f'Parede linha {n}') for v in parts[:5]]
        result.append(WallSegment(*geometry,source_id=parts[5] if len(parts)==6 else ''))
    return result


def parse_line_cases(text:str)->List[LineCase]:
    result=[]
    for n,line in enumerate(text.splitlines(),1):
        if not line.strip() or line.lstrip().startswith('#'):continue
        parts=[x.strip() for x in (line.split(';') if ';' in line else line.split(','))]
        if len(parts)!=8:raise ExtendedInputError(f'Esforços, linha {n}: use comb;tipo;N;Hx;Hy;Mx;My;Mz por metro.')
        result.append(LineCase(parts[0],parts[1].upper(),*[_finite(v,f'Esforços linha {n}') for v in parts[2:]]))
    return result


def _case_kind(case: str, cfg: Any, engine: Any)->str:
    if case in engine.parse_case_spec(cfg.sls_quasi_permanent_cases):return 'ELS_QP'
    if case in engine.parse_case_spec(cfg.sls_frequent_cases):return 'ELS_F'
    if case in engine.parse_case_spec(cfg.sls_cases):return 'ELS_C'
    return 'ELU'


def _reactions_by_case(ext: ExtendedProject, base: Any, engine: Any):
    cfg=base.reaction_table
    nodes=[s.node for s in ext.supports] if (ext.kind=='combined' or (ext.kind=='core' and ext.supports)) else [ext.global_node]
    lookup={}
    for node in nodes:
        # validação indep. por nó e não por combinação agregada
        cfg_node=engine.ReactionTableConfig(**{**asdict(cfg),'rows':[r for r in cfg.rows if r.node==node]})
        cfg_node.selected_node=node
        engine.validate_reaction_classification(cfg_node.rows,cfg_node)
        rows={r.case:r for r in cfg.rows if r.node==node and r.active}
        if not rows:raise ExtendedInputError(f'Nó {node}: sem reações ativas.')
        lookup[node]=rows
    ids=set(lookup[nodes[0]])
    for node in nodes[1:]:
        if set(lookup[node])!=ids:
            missing=sorted(ids.symmetric_difference(set(lookup[node])))
            raise ExtendedInputError(f'As combinações dos nós não coincidem. Verifique o nó {node}: {missing[:12]}')
    if not ids:raise ExtendedInputError('Nenhuma combinação comum encontrada.')
    out=[]
    for case in sorted(ids,key=lambda s:(not s.isdigit(),int(s) if s.isdigit() else s)):
        actions={node:engine.reaction_to_action(lookup[node][case],cfg) for node in nodes}
        out.append((case,_case_kind(case,cfg,engine),actions))
    if not any(kind=='ELU' for _,kind,_ in out) or not any(kind!='ELU' for _,kind,_ in out):
        raise ExtendedInputError('É necessária pelo menos uma combinação ELU e uma ELS.')
    return out


def _combined_resultant(ext:ExtendedProject, actions:Dict[str,Any]):
    N=Hx=Hy=Mx=My=Mz=0.0
    for s in ext.supports:
        a=actions[s.node]
        N+=a.N;Hx+=a.Hx;Hy+=a.Hy;Mz+=a.Mz+s.x*a.Hy-s.y*a.Hx
        mx,my=base_moments(a.Mx,a.My,a.Hx,a.Hy,ext.reference_height)
        Mx+=mx+a.N*s.y
        My+=my+a.N*s.x
    return dict(N=N,Hx=Hx,Hy=Hy,Mx=Mx,My=My,Mz=Mz)


def _core_resultant(ext:ExtendedProject, actions:Dict[str,Any]):
    a=actions[ext.global_node]
    mx,my=base_moments(a.Mx,a.My,a.Hx,a.Hy,ext.reference_height)
    return dict(N=a.N,Hx=a.Hx,Hy=a.Hy,Mx=mx,My=my,Mz=a.Mz)


def _core_line_resultants(ext: ExtendedProject):
    """Integra ações por metro em troços conhecidos, com momentos no centro da base.

    Hipóteses: valores por metro constantes no comprimento de cada troço,
    referencial global XYZ, centro geométrico da sapata na origem local XY;
    força Fz em compressão positiva; momento Mz segundo x*Hy-y*Hx.
    """
    theta=math.radians(float(ext.frame.get('angle_deg',0.0)))
    co,si=math.cos(theta),math.sin(theta)
    lookup={node:{r.case:r for r in cases} for node,cases in ext.core_line_cases.items()}
    cases=next(iter(lookup.values()))
    out=[]
    for case in sorted(cases,key=lambda s:(not s.isdigit(),int(s) if s.isdigit() else s)):
        kind=cases[case].kind
        total=dict.fromkeys(('N','Hx','Hy','Mx','My','Mz'),0.0)
        for wall in ext.walls:
            r=lookup[wall.source_id][case]
            length=math.hypot(wall.x2-wall.x1,wall.y2-wall.y1)
            x=(wall.x1+wall.x2)/2.;y=(wall.y1+wall.y2)/2.
            n,hx,hy=(r.N_per_m*length,r.Hx_per_m*length,r.Hy_per_m*length)
            # Os binários e forças de origem mantêm-se nos eixos globais.
            # Transformar o vetor de primeiros momentos (My,Mx) definido pelo
            # solver de contacto, incluindo o transporte vertical.
            mx0,my0=base_moments(r.Mx_per_m*length,r.My_per_m*length,hx,hy,ext.reference_height)
            hx_l,hy_l=co*hx+si*hy,-si*hx+co*hy
            total['N']+=n;total['Hx']+=hx_l;total['Hy']+=hy_l
            total['Mx']+=-si*my0+co*mx0+n*y
            total['My']+=co*my0+si*mx0+n*x
            total['Mz']+=r.Mz_per_m*length+x*hy_l-y*hx_l
        out.append((case,kind,total,None))
    return out


def _strip_resultant(ext:ExtendedProject, case:LineCase):
    # A resultante é calculada no centro da base, não no centro da parede.
    L=ext.effective_wall_length
    N=case.N_per_m*L; Hx=case.Hx_per_m*L; Hy=case.Hy_per_m*L
    mx,my=base_moments(case.Mx_per_m*L,case.My_per_m*L,Hx,Hy,ext.reference_height)
    return dict(N=N,Hx=Hx,Hy=Hy,
                Mx=mx+N*ext.wall_y,My=my+N*ext.wall_x,
                Mz=case.Mz_per_m*L + ext.wall_x*Hy - ext.wall_y*Hx)


def _get_full_action(a:Dict[str,float], engine:Any, label:str)->Any:
    return engine.ActionSet(label,a['N'],a['Hx'],a['Hy'],a['Mx'],a['My'],a['Mz'])


def _contact_dict(c:Any):
    return dict(V=c.V,Mx=c.Mx,My=c.My,a=c.a,b=c.b,c=c.c,
                qmax=c.q_max,qmin=c.q_min,contact_area=c.contact_area,
                contact_ratio=c.contact_ratio,centroid_x=c.centroid_x_m,centroid_y=c.centroid_y_m,
                residual_N=c.equilibrium_force_error_kN,residual_Mx=c.equilibrium_mx_error_kNm,residual_My=c.equilibrium_my_error_kNm,
                polygon=c.contact_polygon)


def _check(group,name,case,value,limit,unit,reference,pass_condition=True,note=''):
    if limit is None:
        return ExtendedCheck(group,name,case,value,limit,None,'VERIFICAR',unit,reference,note)
    if limit<=0:
        return ExtendedCheck(group,name,case,value,limit,math.inf,'NÃO OK',unit,reference,note)
    util=value/limit
    return ExtendedCheck(group,name,case,value,limit,util,'OK' if pass_condition and util<=1+1e-10 else 'NÃO OK',unit,reference,note)


def _moment_from_beam(ext, base, case, pressure, act_by_node, engine):
    """Pré-análise de viga longitudinal x, em consola/corpo, por equilíbrio exato.

    Solo: q=max(0,a+bx+cy), integração analítica em Y por Gauss 24.
    Cargas distribuídas de pilares: largura bx; momentos pontuais concentrados.
    **Não** é uma verificação EC2 final de sapata dupla: flexão biaxial,
    redistribuição transversal e regiões D ainda exigem modelo estrutural.
    """
    import numpy as np
    if ext.kind=='core':return None
    order=24
    gy,gw=np.polynomial.legendre.leggauss(order)
    y=(gy+1)*ext.L/2-ext.L/2
    wy=gw*ext.L/2
    qdead=(base.geometry.gamma_concrete*ext.h + base.geometry.gamma_backfill*max(0,ext.D-ext.h))*pressure.get('dead_factor',1.)
    z=ext.reference_height
    cols=[]
    if ext.kind=='combined':
        for s in ext.supports:
            a=act_by_node[s.node]
            cols.append(dict(x=s.x,half=s.bx/2,N=a.N,M=a.My+a.Hx*z,node=s.node))
    elif ext.kind=='strip':
        a=act_by_node
        cols.append(dict(x=ext.wall_x,half=ext.wall_thickness/2,N=a['N'],M=a['My']-a['Hx']*z-a['N']*ext.wall_x,node='Parede'))
    # get foundation contact: structural reaction from q'eff + hydro
    qw=pressure.get('water',0.)
    acoef,bcoef,ccoef=pressure['a'],pressure['b'],pressure['c']
    xgrid=np.linspace(-ext.B/2,ext.B/2,max(81,ext.min_flexure_points))
    xstep=xgrid[1]-xgrid[0]
    line_q=np.array([sum(wy*np.maximum(0.,acoef+bcoef*x+ccoef*y)) + (qw-qdead)*ext.L for x in xgrid])
    # cumulative trapezoid (conservative convergence check by refinement)
    Qsoil=np.zeros_like(xgrid);Msoil=np.zeros_like(xgrid)
    for i in range(1,len(xgrid)):
        Qsoil[i]=Qsoil[i-1]+.5*(line_q[i-1]+line_q[i])*xstep
        Msoil[i]=Msoil[i-1]+.5*(Qsoil[i-1]+Qsoil[i])*xstep
    V=Qsoil.copy();M=Msoil.copy()
    for col in cols:
        a,b=col['x']-col['half'],col['x']+col['half']
        if a>=b:continue
        accumulated=np.clip((xgrid-a)/(b-a),0,1)
        V-=col['N']*accumulated
        # integral of accumulated function, exact compact expression
        integral=np.where(xgrid<=a,0,np.where(xgrid>=b,xgrid-col['x'],(xgrid-a)**2/(2*(b-a))))
        M-=col['N']*integral
        # moment concentrated at support location (jump in beam diagram)
        M+=col['M']*(xgrid>=col['x'])
    max_m=float(np.max(np.abs(M)));max_v=float(np.max(np.abs(V)))
    error_v=float(V[-1]); error_m=float(M[-1])
    return dict(x=xgrid.tolist(),shear_kN=V.tolist(),moment_kNm=M.tolist(),
                max_abs_moment_kNm=max_m,max_abs_shear_kN=max_v,
                end_shear_residual_kN=error_v,end_moment_residual_kNm=error_m,
                method='Integração da pressão + cargas distribuídas; pré-análise, não verificação STR final')


def strip_transverse_ec2(ext: ExtendedProject, base: ProjectData, contact_info: Dict[str,Any],
                         label: str, dead_factor: float) -> List[ExtendedCheck]:
    """Flexão e corte transversal em faixa de 1 m de parede contínua.

    Aplicável a carregamentos e contacto invariantes ao longo do eixo Y; as
    verificações longitudinais, extremidades, amarrações e ligação parede–base
    são verificações distintas e mantêm-se pendentes.
    """
    if abs(ext.wall_y)>1e-9 or abs(ext.effective_wall_length-ext.L)>1e-9:
        return [ExtendedCheck('EC2 STR','Flexão/corte transversal — parede parcial ou excêntrica em Y',label,
            None,None,None,'VERIFICAR','','NP EN 1992-1-1 §5.3 / §6 / §9.8',
            'A hipótese de faixa 1D invariável em Y não se verifica. É necessária análise da placa 2D e das extremidades.') ]
    # Uma ação horizontal ou binário aplicado à parede requer transferência
    # local parede–placa, que não é representada pela consola sob pressão
    # líquida. Afastar uma aprovação falsa por falta de momento na face.
    line=next((r for r in ext.line_cases if r.case==label),None)
    if line is not None and any(abs(getattr(line,k))>1e-9 for k in
        ('Hx_per_m','Hy_per_m','Mx_per_m','My_per_m','Mz_per_m')):
        return [ExtendedCheck('EC2 STR','Transferência parede–base com ações 3D',label,
            None,None,None,'VERIFICAR','','NP EN 1992-1-1 §5.3; §6.1; §6.5; §9.8',
            'Cargas horizontais ou momentos distribuídos exigem equilíbrio local e dimensionamento da interface; '
            'o modelo de consolagem sob pressão vertical não representa toda a solicitação.')]
    if abs(float(contact_info['c']))>1e-7:
        return [ExtendedCheck('EC2 STR','Flexão e corte transversal com variação em Y',label,
            None,None,None,'VERIFICAR','','NP EN 1992-1-1 §5.3 / §6',
            'O campo de pressão varia ao longo da parede; é necessário um modelo de placa 2D.')]
    geo=Geometry(**{**asdict(base.geometry),'B':ext.B,'L':ext.L,'h':ext.h,
                    'bx':ext.wall_thickness,'ly':ext.L,'column_offset_x':ext.wall_x,
                    'column_offset_y':0,'D':ext.D})
    contact=SimpleNamespace(a=contact_info['a'],b=contact_info['b'],c=contact_info['c'])
    _,_,qdead=foundation_distributed_load(geo)
    uniform=contact_info.get('water',0.0)-dead_factor*qdead
    a,b=-ext.B/2,ext.B/2
    faces=[('Esquerda',ext.wall_x-ext.wall_thickness/2,-1),
           ('Direita',ext.wall_x+ext.wall_thickness/2,1)]
    rows=[]
    for title,face,side in faces:
        lo,hi=(a,face) if side<0 else (face,b)
        if hi-lo<1e-8:continue
        I0,I1,_=_net_line_moments(contact,uniform,'x',0.,lo,hi)
        moment=(face*I0-I1) if side<0 else (I1-face*I0)
        direction='bottom' if moment>=0 else 'top'
        try:
            steel=design_flexural_reinforcement(abs(moment),geo,base.materials,'x',face=direction)
            rows.append(ExtendedCheck('EC2 STR',f'Flexão transversal {title} ({direction})',label,
                      abs(moment),None,None,'VERIFICAR','kN.m/m',
                      'NP EN 1992-1-1 §6.1; §9.8',
                      f'As,req={steel.As_design_mm2_per_m:.0f} mm²/m; proposta Ø{steel.diameter_mm}/{steel.spacing_mm} mm; detalhamento/amarração por validar.'))
            vd,vun=_reduced_shear_line(contact,uniform,'x',0.,face,side,steel.d_mm/1000.,a,b)
            rd,_,rho=shear_resistance_vrdc(steel.As_provided_mm2_per_m,steel.d_mm,base.materials)
            # Só é OK um rácio numérico; não autorizar a aprovação EC2 sem
            # comprovação da ancoragem, continuidade, distribuição e interfaces.
            ratio=vd/rd if rd>0 else math.inf
            rows.append(ExtendedCheck('EC2 STR',f'Corte transversal {title}',label,vd,rd,ratio,
                         'NÃO OK' if ratio>1+1e-9 else 'VERIFICAR','kN/m',
                         'NP EN 1992-1-1 §6.2.2',
                         f'Faixa de 1 m; d={steel.d_mm:.0f} mm; As={steel.As_provided_mm2_per_m:.0f} mm²/m. '
                         'A disponibilidade/amarração das armaduras e a validade da secção têm de ser confirmadas.'))
            # Crivo CONSERVADOR para varão recto trabalhando a fyd: não usa
            # reduções de tensão sem equilíbrio de tirante na secção EC2 9.8.2.2.
            projection=abs(face-(a if side<0 else b))
            end_cover=geo.c_nom+steel.diameter_mm/2000.
            available=max(0.,(projection-end_cover)*1000.)
            fyd=base.materials.fyk/base.materials.gamma_s
            required,fbd=_anchorage_lbd_for_stress(steel.diameter_mm,fyd,base.materials)
            bond_ratio=required/available if available>0 else math.inf
            rows.append(ExtendedCheck('EC2 STR',f'Amarração recta conservadora {title}',label,
                        required,available,bond_ratio,
                        'VERIFICAR' if bond_ratio<=1. else 'NÃO OK', 'mm',
                        'NP EN 1992-1-1 §8.4 e §9.8.2.2',
                        f'Ø{steel.diameter_mm}; fbd={fbd:.3f} MPa; fyd={fyd:.2f} MPa; '
                        f'projeção livre={projection:.3f} m. Hipótese de varão recto, boas condições de aderência. '
                        'Uma insuficiência pode exigir gancho, pormenorização ou outra armadura; '
                        'uma suficiência NÃO substitui a determinação Fs=R ze/zi da secção física.'))
        except CalculationError as exc:
            rows.append(ExtendedCheck('EC2 STR',f'Flexão/corte transversal {title}',label,
                abs(moment),None,None,'NÃO OK','kN.m/m','NP EN 1992-1-1 §6',str(exc)))
    return rows

def core_ec2_prerequisites(ext: ExtendedProject, base: ProjectData) -> List[ExtendedCheck]:
    """Pré-requisitos quantificados para futura análise EC2 da base do núcleo.

    Nunca atribui estado OK à segurança EC2: a área mínima e o recobrimento
    não substituem envolventes Mxx/Myy/Mxy, VEd, perímetros de punçoamento,
    bielas/tirantes nas descontinuidades, amarração e fissuração ELS.
    """
    if ext.kind != 'core':
        return []
    fck = float(base.materials.fck)
    fyk = float(base.materials.fyk)
    c_mm = 1000.0 * float(base.geometry.c_nom)
    phi_mm = float(base.geometry.nominal_bar_diameter_mm)
    if not (12.0 <= fck <= 90.0 and fyk > 0 and 0 < phi_mm <= 50 and c_mm >= 0):
        return [ExtendedCheck('EC2 PRÉ-DIM', 'Materiais/recobrimento em falta', 'GERAL',
            None, None, None, 'VERIFICAR', '', 'NP EN 1992-1-1 §3; §4; §9.3',
            'Confirmar fck, fyk, cnom e diâmetro nominal.')]
    fcm = fck + 8.0
    fctm = 0.30 * fck**(2.0/3.0) if fck <= 50 else 2.12*math.log(1.0+fcm/10.0)
    # Segunda direção mais desfavorável se os dois panos inferiores se cruzam.
    d_mm = 1000.0*ext.h - c_mm - 1.5*phi_mm
    if d_mm <= 0:
        return [ExtendedCheck('EC2 PRÉ-DIM', 'Altura útil incompatível', 'GERAL',
           d_mm, 0, None, 'NÃO OK', 'mm', 'NP EN 1992-1-1 §4; §9',
           'c_nom e dois panos inferiores Ø impossíveis com a espessura h.')]
    asmin = max(0.26*fctm/fyk*1000.0*d_mm, 0.0013*1000.0*d_mm)
    s_math = 1000.0*(math.pi*phi_mm**2/4.0)/asmin
    xmin,ymin,xmax,ymax = wall_network_bounds(ext.walls)
    clearance = min(ext.B/2+xmin,ext.B/2-xmax,ext.L/2+ymin,ext.L/2-ymax)
    angles = [abs(math.degrees(math.atan2(w.y2-w.y1,w.x2-w.x1)))%90.0 for w in ext.walls]
    oblique = sum(min(angle,90-angle)>1.0 for angle in angles)
    total_length = sum(math.hypot(w.x2-w.x1,w.y2-w.y1) for w in ext.walls)
    label = ('Dados para pré-dimensionamento, NÃO avaliação de resistência: '
             f'fctm={fctm:.3f} MPa; d conservativo={d_mm:.1f} mm; '
             f'c_nom={c_mm:.1f} mm; Ø={phi_mm:.0f} mm. '
             f'Espaçamento que satisfaria apenas As,min: s≤{s_math:.0f} mm, '
             'sem validação de espaçamentos máximos, solicitações ou armadura disponível.')
    return [
        ExtendedCheck('EC2 PRÉ-DIM','As,min referência por direção (faixa 1 m)', 'GERAL',
            asmin, None, None, 'VERIFICAR', 'mm²/m',
            'NP EN 1992-1-1 §9.3.1.1 e §9.2.1.1', label),
        ExtendedCheck('EC2 PRÉ-DIM','Folga geométrica mínima parede–bordo', 'GERAL',
            clearance, None, None, 'VERIFICAR', 'm',
            'NP EN 1992-1-1 §5 e §9.8',
            f'{len(ext.walls)} parcelas; {oblique} oblíquas; {total_length:.3f} m totais. '
            'A folga não demonstra capacidade a corte/flexão nem permite dispensar perímetros críticos.'),
        ExtendedCheck('EC2 PRÉ-DIM','Modelo estrutural de placa e interfaces', 'GERAL',
            None, None, None, 'VERIFICAR', '',
            'NP EN 1992-1-1 §6.1, §6.2, §6.4, §6.5, §8.4, §9.8',
            'Pendente: Mxx/Myy/Mxy, VEd, punçoamento (se aplicável), '
            'regiões D, ancoragens, fissuração ELS e interação solo–estrutura.'),
    ]


def calculate_extended(ext:ExtendedProject, base:Any, engine:Any)->ExtendedResult:
    if getattr(base, "action_reference_policy", "registered")=="footing_top":
        from dataclasses import replace
        ext=replace(ext,reference_height=ext.h)
    if any(e.get('name')==ext.name and e.get('confirmed_point_supports') for e in getattr(base,'foundation_registry',[])):
        raise ExtendedInputError('Pilares adicionais confirmados: cálculo misto individual ainda não qualificado. Utilize o conjunto físico OpenSeesPy 3D; não omitir as ações pontuais.')
    validate_extended(ext)
    # Mantém solo e coeficientes existentes; geometria própria da base da fundação
    gd=asdict(base.geometry)
    gd.update(B=ext.B,L=ext.L,h=ext.h,D=ext.D,action_height_above_base=0.,
              column_offset_x=0.,column_offset_y=0.)
    # apenas geometria da fundação usada no GEO, nunca simular o núcleo como pilar
    geo=engine.Geometry(**gd)
    soil=base.soil
    warnings=['A análise estrutural completa EC2 de placa, punçoamento, ancoragens, ligações e regiões descontínuas não está validada. Em sapatas corridas com contacto invariável em Y, calculam-se apenas verificações transversais em faixa de 1 m. Não utilizar como dimensionamento estrutural final.']
    from .point_supports import pending_candidates
    for n,ids in pending_candidates(base,{ext.name}).items() if hasattr(base,'foundation_registry') else []:
        warnings.append(f'{n}: possíveis apoios pontuais sem confirmação ({", ".join(ids)}); ações não incluídas. Confirmar antes de adotar resultados.')
    methods=['Base retangular horizontal e rígida; q=max(0,a+bx+cy) em contacto unilateral, com equilíbrio exato das resultantes.',
             'A resistência GEO é calculada pela capacidade global EC7 Anexo D, apenas para solo homogéneo e geometria admissível.',
             'Pressões ELS não substituem a verificação de assentamentos e rotação; em tipologias de múltiplos apoios exige-se interação solo-estrutura.',
             'A utilização de ELU genéricas em C1/M1 e C2/M2 não reproduz as combinações A1/A2 do EC7.',
             'Carga vertical dos apoios deve incluir o peso próprio da superestrutura/parede quando esse peso não é calculado separadamente. O recobrimento é assumido uniforme sobre B×L; confirmar ocupação pelas paredes.']
    if ext.frame:
        methods.append(f"Origem global explícita ({ext.frame['origin_x']:.3f}; {ext.frame['origin_y']:.3f}) m; eixo X local rodado {ext.frame['angle_deg']:.3f}°; resultantes de contacto em eixos locais.")
    multi_strip=ext.kind=='strip' and bool(ext.core_line_cases)
    if multi_strip:
        input_cases=_core_line_resultants(ext)
        methods+=['Sapata corrida com vários IDs: ações kN/m integradas por troço confirmado em XYZ. '
                  'A hipótese de carga uniforme em Y e os controlos de faixa 1D não são aplicáveis.']
        warnings.append('Sapata corrida com vários troços: avaliação global de contacto/pressão preliminar; '
                        'distribuição longitudinal, pilares concentrados, continuidade, corte e punçoamento por verificar.')
    elif ext.kind=='strip':
        input_cases=[(c.case,c.kind,_strip_resultant(ext,c),None) for c in ext.line_cases]
        methods += [f'Carga por metro integrada no comprimento físico da parede ({ext.effective_wall_length:.3f} m), '
                    f'com centro local (X={ext.wall_x:+.3f}; Y={ext.wall_y:+.3f}) m e binários transportados ao centro da base.']
        if abs(ext.wall_y)>1e-9 or abs(ext.effective_wall_length-ext.L)>1e-9:
            warnings.append('Parede uniforme excêntrica/mais curta em Y: modelos de faixa 1D não são válidos; '
                            'a flexão longitudinal e transversal exige análise 2D com as extremidades físicas.')
    elif ext.kind=='core' and ext.core_line_cases:
        input_cases=_core_line_resultants(ext)
        methods+=['Reações por metro integradas em cada troço confirmado do núcleo; orientação XYZ global e momentos transportados ao centro da base. Sem geometria ou sem ID associado, a análise é bloqueada.']
    else:
        input_cases=[]
        for case,kind,actions in _reactions_by_case(ext,base,engine):
            sums=_combined_resultant(ext,actions) if (ext.kind=='combined' or (ext.kind=='core' and ext.supports)) else _core_resultant(ext,actions)
            input_cases.append((case,kind,sums,actions))
    if not any(t=='ELU' for _,t,_,_ in input_cases) or not any(t.startswith('ELS') for _,t,_,_ in input_cases):
        raise ExtendedInputError('Introduza pelo menos uma combinação ELU e uma ELS.')
    if ext.kind=='core':
        methods+=['As paredes definem a geometria de transmissão de esforços; utiliza-se um nó global ou vários nós com coordenadas, conforme a entrada.',
                  'Não se calculam perímetros de punçoamento fictícios sobre retângulo envolvente do núcleo.']
    if is_limit(soil):
        methods.append(estimated_elu_note(soil) if is_estimated_elu(soil) else 'Tensão limite fornecida: σadm somente ELS ou qRd somente ELU; sem conversões.')
    checks=[]; results=[]
    for case,kind,resultant,raw in input_cases:
        this=[];geo_data=[]
        if kind!='ELU':
            combs=['ELS']
        elif ext.kind=='strip' or base.reaction_table.ec7_mode=='all_both':
            combs=['C1','C2']
        else:
            cfg=base.reaction_table
            in1=case in engine.parse_case_spec(cfg.c1_cases)
            in2=case in engine.parse_case_spec(cfg.c2_cases)
            if in1==in2:raise ExtendedInputError(f'Combinação {case}: atribuição C1/C2 ambígua.')
            combs=['C1'] if in1 else ['C2']
        for combination in combs:
            factors=engine.dead_factor_variants(combination)
            for variant,factor in factors:
                a=_get_full_action(resultant,engine,case)
                eq=engine.base_equilibrium(a,geo,soil,dead_factor=factor,include_column_offset=False)
                if eq['V_effective']<=0:
                    this.append(ExtendedCheck('Equilíbrio','Sem compressão efetiva',f'{case} {combination} {variant}',eq['V_effective'],0,None,'NÃO OK','kN','EC7 6.5.2'))
                    continue
                try:
                    contact=engine.solve_no_tension_contact(eq['V_effective'],eq['Mx'],eq['My'],ext.B,ext.L)
                except engine.CalculationError as exc:
                    this.append(ExtendedCheck('Equilíbrio','Resultante fora da base',f'{case} {combination} {variant}',None,None,None,'NÃO OK','','EC7 6.5.4',str(exc)))
                    continue
                cc=_contact_dict(contact)
                label=f'{case} {combination} {variant}'
                cc.update(label=label,combination=combination,kind=kind,variant=variant,water=eq['water_pressure_kPa'])
                geo_data.append({'contact':cc,'bearing':[],'sliding':[]})
                if abs(resultant['Mz'])>1e-7:
                    this.append(ExtendedCheck('Estabilidade','Torção Mz não verificada',label,abs(resultant['Mz']),None,None,'VERIFICAR','kN.m','EC7 6.5.3'))
                if kind=='ELU':
                    if soil.geotechnical_input_mode=='parameters':
                        for cond in engine._conditions(soil):
                            br=engine.bearing_resistance_ec7(a,geo,soil,combination,cond,dead_factor=factor,variant=variant)
                            geo_data[-1]['bearing'].append(br)
                            this.append(_check('EC7 GEO',f'Capacidade resistente ({cond})',label,br['Vd'],br['Rd'],'kN','EC7 6.5.2; Anexo D'))
                            if variant==factors[0][0]:
                                sr=engine.sliding_resistance_ec7(a,geo,soil,combination,cond)
                                geo_data[-1]['sliding'].append(sr)
                                this.append(_check('EC7 GEO',f'Deslizamento ({cond})',label,sr['Hd'],sr['Rtotal'],'kN','EC7 6.5.3'))
                    else:
                        this.append(ExtendedCheck('EC7 GEO','Deslizamento não demonstrado por tensão limite',label,None,None,None,'VERIFICAR','','EC7 6.5.3'))
                        if is_estimated_elu(soil):
                            try:
                                cmp=estimated_elu_comparison(soil,eq["V_effective"],ext.B,ext.L,contact.centroid_x_m,contact.centroid_y_m,geo.D)
                                this.append(ExtendedCheck("EC7 GEO — qRd estimado","Pressão efetiva / qRd estimado",label,cmp["q_ed_kpa"],cmp["q_rd_kpa"],cmp["utilization"],cmp["status"],"kPa","Hipótese do projetista; EC7 6.5.2",cmp["note"]))
                            except ValueError as exc:
                                this.append(ExtendedCheck("EC7 GEO — qRd estimado","Resistência pendente",label,None,None,None,"VERIFICAR","","EC7 6.5.2",str(exc)))
                        elif is_uls_limit(soil):
                            try:
                                cmp=qrd_comparison(soil,combination,eq['V_effective'],ext.B,ext.L,
                                                   contact.centroid_x_m,contact.centroid_y_m)
                                this.append(ExtendedCheck('EC7 GEO — qRd fornecido','Pressão efetiva / qRd',label,
                                    cmp['q_ed_kpa'],cmp['q_rd_kpa'],cmp['utilization'],cmp['status'],'kPa','EC7 6.5.2',
                                    'Comparação condicionada à aplicabilidade documental de qRd e à geometria efetiva.'))
                            except ValueError as exc:
                                this.append(ExtendedCheck('EC7 GEO — qRd fornecido','Resistência pendente',label,None,None,None,'VERIFICAR','','EC7 6.5.2',str(exc)))
                            this.append(ExtendedCheck('EC7 GEO','Qualificação integral de qRd pendente',label,None,None,None,'VERIFICAR','','EC7 6.5.2',
                               'Verificar âmbito, inclinação, nível freático, estratigrafia e interação solo-estrutura.'))
                        else:
                            this.append(ExtendedCheck('EC7 GEO','Capacidade não verificada por σadm ELS',label,None,None,None,'VERIFICAR','','EC7 6.5.2'))
                else:
                    qcomp=contact.q_max+eq['water_pressure_kPa']
                    limit=soil.sigma_adm_kpa if is_sls_limit(soil) else soil.q_sls_limit if soil.geotechnical_input_mode=='parameters' else 0.0
                    if is_sls_limit(soil) and soil.sigma_adm_type=='net':
                        if soil.sigma0_reference_kpa<0:raise ExtendedInputError('Defina σv0 para comparação com σadm líquida.')
                        qcomp-=soil.sigma0_reference_kpa
                    if limit>0:
                        this.append(_check('EC7 ELS','Pressão máxima de serviço',label,qcomp,limit,'kPa','Critério geotécnico fornecido'))
                    else:
                        this.append(ExtendedCheck('EC7 ELS','Sem critério de pressão ELS',label,qcomp,None,None,'VERIFICAR','kPa','EC7 6.6'))
                    if contact.contact_ratio<1-1e-8:
                        this.append(ExtendedCheck('EC7 ELS','Área em contacto',label,contact.contact_ratio*100.,None,None,'INFORMATIVO','%','EC7 6.6','Contacto parcial; não implica reprovação isoladamente.'))
        # uma única análise da viga da tipologia combinada/corrida — caso + variante mais desfavorável
        beam=None
        if geo_data and (ext.kind=='combined' or (ext.kind=='strip' and not multi_strip and
                          abs(ext.wall_y)<1e-9 and abs(ext.effective_wall_length-ext.L)<1e-9)):
            best=max(geo_data,key=lambda z:z['contact']['qmax'])['contact']
            pressure={k:best[k] for k in ('a','b','c','water')}
            pressure['dead_factor']=next((factor for name,factor in engine.dead_factor_variants(best['combination']) if name==best['variant']),1.)
            # coluna: cargas individuais, parede: resultante da faixa
            beam=_moment_from_beam(ext,base,case,pressure,raw if ext.kind=='combined' else resultant,engine)
            if beam:
                if abs(beam['end_shear_residual_kN'])>max(0.005*max(resultant['N'],1),.1):
                    warnings.append(f'Comb. {case}: desequilíbrio longitudinal na viga {beam["end_shear_residual_kN"]:.2f} kN; pré-análise condicionada.')
        if ext.kind=='strip' and not multi_strip and kind=='ELU' and geo_data:
            representative=max(geo_data,key=lambda z:z['contact']['qmax'])['contact']
            gf=next((f for nm,f in engine.dead_factor_variants(representative['combination'])
                     if nm==representative['variant']),1.)
            this.extend(strip_transverse_ec2(ext,base,representative,case,gf))
        this.append(ExtendedCheck('EC2 STR','Verificações estruturais complementares pendentes',case,None,None,None,'VERIFICAR','','EC2 5.1.2; 6; 9.8',
            'Dupla/núcleo: placa 2D, punçoamento, ligações e armaduras; corrida: continuidade em Y, extremidades, amarração e parede-base.'))
        checks.extend(this)
        results.append(ExtendedCaseResult(case,kind,resultant,{'variants':geo_data},geo_data,this,beam))
    if ext.kind == 'core':
        checks.extend(core_ec2_prerequisites(ext, base))
        methods.append('EC2 pré-dimensionamento: As,min e folga geométrica quantificados; nenhum destes indicadores certifica a resistência da sapata de núcleo.')
    if base.reaction_table.ec7_mode=='all_both' and (ext.kind!='strip' or multi_strip):
        warnings.append('DA1: mesmos efeitos ELU reutilizados em C1/M1 e C2/M2; exige combinações específicas para verificação normativa completa.')
    if is_limit(soil):
        warnings.append('Modo tensão limite: apenas o estado limite selecionado recebe comparação; restantes verificações EC7 requerem dados adicionais.')
    warnings.append('Assentamentos, rotação e redistribuição estrutural na base comum requerem modelo de interação solo-estrutura.')
    return ExtendedResult(ext,results,checks,list(dict.fromkeys(warnings)),methods,base.to_dict())


def case_summary(r: ExtendedResult):
    groups=[]
    for case in r.cases:
        not_ok=sum(x.status=='NÃO OK' for x in case.checks)
        pending=sum(x.status=='VERIFICAR' for x in case.checks)
        pressure=max((v['contact']['qmax'] for v in case.geo),default=0)
        groups.append(dict(case=case.case,kind=case.kind,qmax=pressure,nonconformities=not_ok,pending=pending))
    return groups


def _typology_name(code:str):return {'combined':'Sapata dupla','strip':'Sapata corrida','core':'Sapata de núcleo'}[code]


def extended_export_html(result:ExtendedResult,path:str):
    from html import escape
    ext=result.project
    rows=[]
    for c in result.checks:
        status=c.status
        values=[c.group,c.case,c.name,'—' if c.value is None else f'{c.value:.3f}',
                '—' if c.limit is None else f'{c.limit:.3f}',status,c.reference]
        rows.append('<tr>'+''.join('<td>'+escape(str(v))+'</td>' for v in values)+'</tr>')
    warning=''.join('<li>'+escape(x)+'</li>' for x in result.warnings)
    provenance=''
    if ext.core_line_cases:
        entries=[]
        for wall in ext.walls:
            length=math.hypot(wall.x2-wall.x1,wall.y2-wall.y1)
            for row in ext.core_line_cases[wall.source_id]:
                entries.append('<tr>'+''.join('<td>'+escape(str(v))+'</td>' for v in (
                  wall.source_id,f'{length:.3f}',row.case,row.kind,f'{row.N_per_m:.3f}',
                  f'{row.Hx_per_m:.3f}',f'{row.Hy_per_m:.3f}',f'{row.Mx_per_m:.3f}',
                  f'{row.My_per_m:.3f}',f'{row.Mz_per_m:.3f}'))+'</tr>')
        provenance='<h2>Reações lineares por troço — dados confirmados pelo utilizador</h2>' + (
          '<p>Forças em kN/m; momentos em kNm/m. Integradas pelo comprimento de cada troço; '
          'não são ações nodais totais.</p><table><tr><th>ID</th><th>Compr. m</th><th>Comb.</th>'
          '<th>Tipo</th><th>N/m</th><th>Hx/m</th><th>Hy/m</th><th>Mx/m</th><th>My/m</th><th>Mz/m</th></tr>'
          + ''.join(entries)+'</table>')
    elif ext.kind=='strip' and ext.line_cases:
        provenance='<h2>Reações lineares confirmadas</h2><p>Forças em kN/m e momentos em kNm/m. '
        provenance+=f'Ações integradas no comprimento físico {ext.effective_wall_length:.3f} m, centro (X={ext.wall_x:.3f}; Y={ext.wall_y:.3f}) m.</p>'
    from .report_geometry import geometry_svg, footer_html
    markup=f'''<!doctype html><html lang="pt"><meta charset="utf-8"><title>{escape(ext.name)} — FootingsEC7</title>
    <style>body{{font-family:'Courier New',monospace;margin:38px;color:#232323}}h1{{font-size:19px}}h2{{font-size:15px}}table{{border-collapse:collapse;width:100%;font-size:10px}}th,td{{border-bottom:1px solid #bbb;padding:5px;text-align:left}}th{{background:#e8e8e8}}.warn{{border-left:3px solid #999;padding:8px}}</style>
    <h1>FootingsEC7 — avaliação de {_typology_name(ext.kind).lower()}</h1><p>{escape(ext.name)} | v{VERSION} | Estado: {result.status} | {escape(result.calculated_at)}</p>
    <p>B={ext.B:.3f} m; L={ext.L:.3f} m; h={ext.h:.3f} m; D={ext.D:.3f} m</p>
    {geometry_svg(ext)}{provenance}<p>Pilares: {escape(' | '.join(('Ø'+format(z.bx, '.3f') if z.shape=='circular' else f'{z.bx:.3f}×{z.ly:.3f}') + f' m, nó {z.node}, centro ({z.x:.3f};{z.y:.3f})' for z in ext.supports))}</p><h2>Síntese de verificações</h2>
    <table><tr><th>Grupo</th><th>Comb.</th><th>Verificação</th><th>Atuante</th><th>Limite</th><th>Estado</th><th>Referência</th></tr>{''.join(rows)}</table>
    <h2>Limites de aplicabilidade</h2><div class="warn"><ul>{warning}</ul></div><h2>Metodologia</h2><ul>{''.join('<li>'+escape(x)+'</li>' for x in result.methods)}</ul>{footer_html(result)}</html>'''
    from .report_professional import professionally_format_standard_report
    Path(path).write_text(professionally_format_standard_report(markup,result,'extended'),encoding='utf-8')


def extended_export_pdf(result:ExtendedResult,path:str):
    from reportlab.lib import colors
    from reportlab.lib.enums import TA_LEFT
    from reportlab.lib.styles import ParagraphStyle
    from reportlab.lib.pagesizes import A4
    from reportlab.lib.units import mm
    from reportlab.platypus import SimpleDocTemplate,Paragraph,Spacer,Table,TableStyle,KeepTogether
    from reportlab.pdfbase import pdfmetrics
    from reportlab.pdfbase.ttfonts import TTFont
    font='Courier'
    for font_file in ('/usr/share/fonts/truetype/msttcorefonts/Courier_New.ttf',
                      '/usr/share/fonts/truetype/msttcorefonts/cour.ttf',
                      'C:/Windows/Fonts/cour.ttf'):
        if Path(font_file).exists():
            try:pdfmetrics.registerFont(TTFont('CourierNewFoot',font_file));font='CourierNewFoot';break
            except Exception:pass
    sty=ParagraphStyle('Base',fontName=font,fontSize=8.5,leading=12,spaceAfter=5)
    head=ParagraphStyle('Head',parent=sty,fontSize=14,leading=18,spaceBefore=4,spaceAfter=12)
    sub=ParagraphStyle('Sub',parent=sty,fontSize=10,leading=14,spaceBefore=12,spaceAfter=6)
    ext=result.project
    story=[Paragraph('FootingsEC7 — '+_typology_name(ext.kind),head),
           Paragraph(f'{html.escape(ext.name)} | versão {VERSION} | resultado: {result.status}',sty),
           Paragraph(f'Base: {ext.B:.2f} × {ext.L:.2f} m | h={ext.h:.2f} m | D={ext.D:.2f} m',sty),
           Paragraph('Síntese dos casos condicionantes',sub)]
    from .report_geometry import geometry_drawing
    story.insert(-1,geometry_drawing(ext))
    if ext.supports:
        for support in ext.supports:
            shape=(f'circular Ø{support.bx:.3f} m' if support.shape=='circular'
                   else f'retangular {support.bx:.3f}×{support.ly:.3f} m')
            story.insert(-1,Paragraph(f'Pilar/nó {html.escape(support.node)}: '
                f'{shape}; centro X={support.x:.3f} m, Y={support.y:.3f} m.',sty))
    status_order={'NÃO OK':0,'VERIFICAR':1,'OK':2,'INFORMATIVO':3}
    sorted_checks=sorted(result.checks,key=lambda c:(status_order.get(c.status,4),-(c.utilization or 0)))
    # Envolventes independentes por tipo de verificação; não repetir 20 vezes a mesma advertência
    unique={}
    for item in sorted_checks:
        key=(item.group,item.name,item.status)
        if key not in unique:unique[key]=item
    shown=list(unique.values())[:min(18,len(unique))]
    data=[[Paragraph(x,sty) for x in ['Grupo','Verificação / combinação','Util.','Estado']]]
    for c in shown:
        data.append([Paragraph(c.group,sty),Paragraph(html.escape(c.name+' — '+c.case),sty),
                    Paragraph('—' if c.utilization is None else f'{c.utilization:.3f}',sty),Paragraph(c.status,sty)])
    t=Table(data,colWidths=[30*mm,105*mm,18*mm,27*mm],repeatRows=1)
    t.setStyle(TableStyle([('BACKGROUND',(0,0),(-1,0),colors.HexColor('#e4e8eb')),('VALIGN',(0,0),(-1,-1),'TOP'),('LINEBELOW',(0,0),(-1,-1),.25,colors.grey),('LEFTPADDING',(0,0),(-1,-1),5),('BOTTOMPADDING',(0,0),(-1,-1),4)]))
    story.append(t)
    if ext.core_line_cases:
        story.append(Paragraph('Reações por metro — origem dos dados',sub))
        for wall in ext.walls:
            length=math.hypot(wall.x2-wall.x1,wall.y2-wall.y1)
            story.append(Paragraph(f'Troço ID {html.escape(wall.source_id)}: '
               f'L={length:.3f} m; {len(ext.core_line_cases[wall.source_id])} combinações por metro (não nodais).',sty))
    story.append(Paragraph('Contacto e combinações',sub))
    info=case_summary(result)
    if info:
        worst=max(info,key=lambda item:item['qmax'])
        story.append(Paragraph(f'Máxima pressão efetiva calculada: {worst["qmax"]:.2f} kPa, combinação {html.escape(worst["case"])} ({html.escape(worst["kind"])}).',sty))
        story.append(Paragraph(f'{len(info)} combinações avaliadas; resultados integrais na memória XLSX.',sty))
    story.append(Paragraph('Advertências e âmbito',sub))
    for x in result.warnings:story.append(Paragraph('• '+html.escape(x),sty))
    doc=SimpleDocTemplate(path,pagesize=A4,rightMargin=15*mm,leftMargin=15*mm,topMargin=15*mm,bottomMargin=16*mm)
    def footer(canvas,doc):
        from .report_geometry import pdf_footer
        pdf_footer(canvas,result,15*mm,195*mm,11*mm,font)
    doc.build(story,onFirstPage=footer,onLaterPages=footer)


def extended_export_xlsx(result:ExtendedResult,path:str):
    # A dependência openpyxl já integra a distribuição principal, mantendo a
    # rastreabilidade detalhada sem alterar a API das memórias legadas.
    from openpyxl import Workbook
    from openpyxl.styles import Font, PatternFill, Alignment
    wb=Workbook();wb.remove(wb.active)
    tabs={n:wb.create_sheet(n) for n in ('Resumo','Ações','Combinações','Contacto','GEO','Verificações','Geometria','Paredes e pilares','Reações por metro','Momentos da viga','Advertências','Método')}
    def append(s,items):tabs[s].append(items)
    append('Resumo',[f'FootingsEC7 v{VERSION} | Tipologias adicionais','Valor'])
    for k,v in [('Projeto',result.project.name),('Tipologia',_typology_name(result.project.kind)),('Estado',result.status),('Modelo','Base rígida com contacto unilateral'),('Data',datetime.now().isoformat(timespec='seconds'))]:append('Resumo',[k,v])
    append('Ações',['Combinação','Tipo','N (kN)','Hx (kN)','Hy (kN)','Mx (kN.m)','My (kN.m)','Mz (kN.m)'])
    append('Contacto',['Combinação','Variante','V efetivo (kN)','Mx (kN.m)','My (kN.m)','a (kPa)','b (kPa/m)','c (kPa/m)','qmax (kPa)','qmin (kPa)','A contacto (m²)','Contacto (%)','Erro N (kN)','Erro Mx (kN.m)','Erro My (kN.m)'])
    append('GEO',['Combinação','Variante','Condição','VEd (kN)','Rd (kN)','Utilização','Estado','Parâmetros integrais (JSON)'])
    append('Verificações',['Grupo','Combinação','Verificação','Atuante','Limite','Unidade','Utilização motor','Utilização folha','Estado','Referência','Nota'])
    append('Combinações',['Combinação','Tipo','qmax (kPa)','NÃO OK','VERIFICAR'])
    append('Geometria',['Parâmetro','Valor','Unidade'])
    for k,v in asdict(result.project).items():
        if k in ('walls','supports','line_cases','core_line_cases'):continue
        append('Geometria',[k,str(v),'m' if k in ('B','L','h','D','reference_height','wall_x','wall_y','wall_length','wall_thickness') else ''])
    append('Paredes e pilares',['Tipo','Identificador','x1 / x (m)','y1 / y (m)','x2 / bx (m)','y2 / ly (m)','Espessura (m)','Secção / forma'])
    for s in result.project.supports:append('Paredes e pilares',['Pilar',s.node,s.x,s.y,s.bx,s.ly,'','Circular (diâmetro)' if s.shape=='circular' else 'Retangular'])
    for i,w in enumerate(result.project.walls,1):
        append('Paredes e pilares',['Parede',i,w.x1,w.y1,w.x2,w.y2,w.thickness,f'ID reação por metro: {w.source_id}' if w.source_id else 'Troço de parede'])
    append('Reações por metro',['Identificador','Comprimento troço (m)','Combinação','Tipo','N (kN/m)','Hx (kN/m)','Hy (kN/m)','Mx (kNm/m)','My (kNm/m)','Mz (kNm/m)'])
    if result.project.kind=='strip' and not result.project.core_line_cases:
        for c in result.project.line_cases:
            append('Reações por metro',[result.project.line_source_id or 'Corrida',result.project.L,c.case,c.kind,c.N_per_m,c.Hx_per_m,c.Hy_per_m,c.Mx_per_m,c.My_per_m,c.Mz_per_m])
    if result.project.core_line_cases:
        for wall in result.project.walls:
            if wall.source_id and wall.source_id in result.project.core_line_cases:
                length=math.hypot(wall.x2-wall.x1,wall.y2-wall.y1)
                for c in result.project.core_line_cases[wall.source_id]:
                    append('Reações por metro',[wall.source_id,length,c.case,c.kind,c.N_per_m,c.Hx_per_m,c.Hy_per_m,c.Mx_per_m,c.My_per_m,c.Mz_per_m])
    append('Momentos da viga',['Combinação','x (m)','V (kN)','M (kN.m)','Observação'])
    append('Advertências',['Descrição'])
    for x in result.warnings:append('Advertências',[x])
    append('Método',['Metodologia / âmbito'])
    for x in result.methods:append('Método',[x])
    for case in result.cases:
        a=case.resultant
        append('Ações',[case.case,case.kind]+[a[k] for k in ('N','Hx','Hy','Mx','My','Mz')])
        info=next(i for i in case_summary(result) if i['case']==case.case)
        append('Combinações',[case.case,case.kind,info['qmax'],info['nonconformities'],info['pending']])
        for obj in case.geo:
            c=obj['contact']
            append('Contacto',[case.case,c['label'],c['V'],c['Mx'],c['My'],c['a'],c['b'],c['c'],c['qmax'],c['qmin'],c['contact_area'],100*c['contact_ratio'],c['residual_N'],c['residual_Mx'],c['residual_My']])
            for b in obj['bearing']:
                append('GEO',[case.case,c['label'],b['condition'],b['Vd'],b['Rd'],b['utilization'],b['status'],json.dumps(b,ensure_ascii=False,default=str)])
        if case.longitudinal:
            for x,v,m in zip(case.longitudinal['x'],case.longitudinal['shear_kN'],case.longitudinal['moment_kNm']):
                append('Momentos da viga',[case.case,x,v,m,'Pré-análise por equilíbrio; não STR final'])
    for row,c in enumerate(result.checks,2):
        append('Verificações',[c.group,c.case,c.name,c.value,c.limit,c.unit,c.utilization,
                f'=IF(AND(ISNUMBER(D{row}),ISNUMBER(E{row}),E{row}>0),D{row}/E{row},"")',c.status,c.reference,c.note])
    body_font=Font(name="Courier New",size=9)
    for sh in wb.worksheets:
        sh.freeze_panes='A2';sh.auto_filter.ref=sh.dimensions
        for cell in sh[1]:
            cell.font=Font(name='Courier New',size=10,bold=True,color='FFFFFF')
            cell.fill=PatternFill('solid',fgColor='525E68')
            cell.alignment=Alignment(wrap_text=True,vertical='center')
        sh.row_dimensions[1].height=30
        widths={}
        for row in sh.iter_rows(min_row=2):
            for cell in row:
                cell.font=body_font
                if isinstance(cell.value,(int,float)):cell.number_format='#,##0.000'
                widths[cell.column_letter]=min(43,max(widths.get(cell.column_letter,11),len(str(cell.value or ''))+2))
        for col,width in widths.items():sh.column_dimensions[col].width=width
    wb.save(path)


def reference_examples():
    return {
      'combined':ExtendedProject(kind='combined',name='Sapata dupla P1+P2',B=4.0,L=1.8,h=.6,
        supports=[ColumnSupport('1',-1.2,0,.3,.4),ColumnSupport('2',1.2,0,.3,.4)]),
      'strip':ExtendedProject(kind='strip',name='Sapata corrida W1',B=1.6,L=6.0,h=.45,wall_x=0,wall_thickness=.25,
        line_cases=[LineCase('101','ELU',120,3,0,0,0),LineCase('301','ELS_C',90,2,0,0,0),LineCase('302','ELS_QP',80,1,0,0,0)]),
      'core':ExtendedProject(kind='core',name='Sapata núcleo N1',B=5,L=4,h=.75,global_node='1',
        walls=[WallSegment(-1,-1,1,-1,.25),WallSegment(-1,-1,-1,1,.25),WallSegment(1,-1,1,1,.25),WallSegment(-1,1,1,1,.25)])
    }


def run_extended_self_tests(engine: Any) -> None:
    """Regressões dos modelos de equilíbrio (não validação normativa independente)."""
    assert abs(parse_supports('1; -1,20; 0; 0,25; 0,40')[0].x + 1.2)<1e-12
    # Sapatas duplas: formatos novos e legados, e interseção real das secções.
    old=parse_supports('15087; -1; 0; 0.30; 0.30')[0]
    circ=parse_supports('15088; 1; 0; CIRC; 0,30')[0]
    assert old.shape=='rectangular' and circ.shape=='circular'
    assert circ.bx==circ.ly==.30
    assert ExtendedProject.from_dict(ExtendedProject(supports=[circ]).to_dict()).supports[0].shape=='circular'
    assert parse_supports(format_support(circ))[0]==circ
    assert not supports_intersect(ColumnSupport('a',0,0,.3,.3,'circular'),
                                  ColumnSupport('b',.3,0,.3,.3,'circular'))
    assert supports_intersect(ColumnSupport('a',0,0,.3,.3,'circular'),
                              ColumnSupport('b',.25,0,.3,.3,'circular'))
    assert not supports_intersect(ColumnSupport('a',0,0,.3,.3,'rectangular'),
                                  ColumnSupport('b',.3,.3,.3,.3,'circular'))
    assert supports_intersect(ColumnSupport('a',0,0,.3,.3,'rectangular'),
                              ColumnSupport('b',.2,.2,.3,.3,'circular'))
    pair=ExtendedProject(kind='combined',B=3,L=1,h=.5,D=1,supports=[old,circ])
    validate_extended(pair)
    assert len(parse_walls('-1; -1; 1; -1; 0,25'))==1
    assert parse_line_cases('101; ELU; 80,0; 0; 0; 0; 0; 0')[0].N_per_m==80
    p=engine.ProjectData()
    p.soil.geotechnical_input_mode='sigma_adm'
    p.soil.sigma_adm_kpa=300
    p.soil.sigma_adm_source='Exemplo de regressão apenas'
    p.reaction_table.fz_compression_sign='negative'
    p.reaction_table.sls_cases='301'
    p.reaction_table.rows=[engine.ReactionRow(node,case,FZ=-N) for node in ('1','2') for case,N in [('101',100),('301',75)]]
    m=ExtendedProject(kind='combined',name='Teste dupla',B=4,L=2,h=.5,
                      supports=[ColumnSupport('1',-1,0,.3,.4),ColumnSupport('2',1,0,.3,.4)])
    out=calculate_extended(m,p,engine)
    assert len(out.cases)==2 and out.cases[0].resultant['N']==200
    assert abs(out.cases[0].resultant['My'])<1e-9
    # forças e momentos de contacto devem satisfazer exactamente o equilíbrio
    for group in out.cases:
        for v in group.geo:
            c=v['contact']
            assert abs(c['residual_N'])<1e-5
            assert abs(c['residual_Mx'])<1e-5
            assert abs(c['residual_My'])<1e-5
    assert out.cases[0].longitudinal is not None
    assert abs(out.cases[0].longitudinal['end_shear_residual_kN'])<1e-3
    bad=ExtendedProject.from_dict(m.to_dict());bad.supports[1].node='8'
    try:calculate_extended(bad,p,engine)
    except (ExtendedInputError, engine.CalculationError):pass
    else:raise AssertionError('Nó inexistente não foi bloqueado')
    strip=reference_examples()['strip']
    rs=calculate_extended(strip,p,engine)
    assert rs.cases[0].resultant['N']==strip.L*strip.line_cases[0].N_per_m
    # O exemplo contém ações horizontais por metro. Não aceitar o seu corte
    # 1D como se fosse verificável: a transferência parede-base é região D.
    assert any(c.name.startswith('Transferência parede–base com ações 3D') and
               c.status == 'VERIFICAR' for c in rs.checks if c.group == 'EC2 STR')
    assert any(c.status=='VERIFICAR' for c in rs.checks if c.group=='EC2 STR')
    core=reference_examples()['core']
    rc=calculate_extended(core,p,engine)
    assert len(rc.cases)==2 and all(c.status!='OK' for c in rc.checks if c.group=='EC2 STR')


# API pública das tipologias adicionais, preservada por compatibilidade.
extended = SimpleNamespace(
    ExtendedInputError=ExtendedInputError,
    ColumnSupport=ColumnSupport,
    WallSegment=WallSegment,
    LineCase=LineCase,
    ExtendedProject=ExtendedProject,
    ExtendedCheck=ExtendedCheck,
    ExtendedCaseResult=ExtendedCaseResult,
    ExtendedResult=ExtendedResult,
    validate_extended=validate_extended,
    parse_supports=parse_supports,
    parse_walls=parse_walls,
    parse_line_cases=parse_line_cases,
    calculate_extended=calculate_extended,
    case_summary=case_summary,
    reference_examples=reference_examples,
    run_extended_self_tests=run_extended_self_tests,
    export_pdf=extended_export_pdf,
    export_xlsx=extended_export_xlsx,
    export_html=extended_export_html,
)


# -----------------------------------------------------------------------------
# Projetos com histórico de revisões: dados completos, gravação atómica.
# Os metadados não alteram a estrutura de ProjectData nem o motor de cálculo.
# -----------------------------------------------------------------------------

