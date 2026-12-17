"""FootingsEC7: módulo de vigas de equilíbrio (modelo integrado)."""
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
from .soil_limit import is_limit, is_sls_limit, is_uls_limit, is_estimated_elu, estimated_elu_limit, estimated_elu_note
from .data import tk, ttk, filedialog, messagebox, simpledialog

from . import calc as engine
from .data import ActionSet, Geometry, ProjectData, ReactionRow, VERSION
from .extended import ColumnSupport, ExtendedCheck, ExtendedInputError, ExtendedProject, _check, _reactions_by_case
from .calc import _conditions, bearing_resistance_ec7
from .reports import fmt
from .foundation import concrete_properties
from .inputs import parse_case_spec
from .beam_design import BeamPreDesign, clear_span_envelope, preliminary_beam_design
from .fem_ec2 import Beam3DEC2Review, review_beam_3d_ec2
from .joint_d_regions import review_joint_d_regions
from .stm_joint_domain import review_joint_stm_domain
from .pad_fem_ec2 import (PadShellEC2Review, review_pad_shell_ec2,
                          punching_geometry_preflight)
from .critical_sections import review_critical_sections
from .section_shear_review import screen_section_shear
from .ssi import SSIResult, solve_strap_ssi
from .opensees_integration import OpenSeesComparison, compare_with_opensees
from .opensees_3d import OpenSees3DResult, run_3d_optional
from .coupled_3d import solve_coupled_3d
from .contact_friction_3d import FrictionContact3D
from .spatial_audit import VerticalContactFeasibility, minimum_peak_pressure
from .geo_coupled import GeoCoupledAudit, audit_coupled_geo
from .da1_provenance import audit_da1_provenance
from .spatial_actions import ResultantWrench, resultant_3d, point_from_action, downward_weight

@dataclass
class StrapModel:
    name: str
    node_edge: str
    node_inner: str
    B_edge: float = 1.20
    L_edge: float = 1.20
    h_edge: float = .55
    B_inner: float = 1.60
    L_inner: float = 1.60
    h_inner: float = .55
    column_edge_bx: float = .30
    column_inner_bx: float = .30
    beam_b: float = .30
    beam_h: float = .65
    boundary_side: str = 'left'   # left/right relative to global X
    beam_soil_contact: bool = False
    ks_edge_kN_m3: float = 0.0  # opcional; fornecido pelo estudo geotécnico
    ks_inner_kN_m3: float = 0.0
    ssi_engine: str = "analitico"  # analitico | validacao_opensees | experimental_3d | experimental_3d_friction
    kt_edge_kN_m3: float = 0.0  # tangencial: exige caracterização e justificação
    kt_inner_kN_m3: float = 0.0
    mu_edge: float = 0.0  # tan(delta) da interface, NÃO tan(phi) assumido
    mu_inner: float = 0.0
    contact_source: str = ''  # referência geotécnica obrigatória no modo com atrito
    fem_elu_cases: str = ''  # ELU MEF 3D sob pedido (IDs, ex. '12 17-19'); vazio=desligado
    column_edge_ly: float = 0.0  # dimensão transversal; 0=compatibilidade: bx
    column_inner_ly: float = 0.0
    # Compatibilidade: modelos antigos mantêm sapatas alinhadas ao eixo s/t.
    # "original" preserva B/L, ex/ey e a direção global original, SEM projetar
    # o rectângulo para uma envolvente alinhada à viga.
    pad_edge_orientation: str = 'local'  # local | original
    pad_inner_orientation: str = 'local'
    pad_edge_original: Optional[Dict[str, Any]] = None
    pad_inner_original: Optional[Dict[str, Any]] = None

    def to_dict(self): return asdict(self)

    @staticmethod
    def from_dict(raw): return StrapModel(**raw)


@dataclass
class StrapCase:
    case: str
    kind: str
    combination: str
    R_edge: float
    R_inner: float
    q_edge_kpa: Optional[float]
    q_inner_kpa: Optional[float]
    M_beam_kNm: Optional[float]
    V_beam_kN: Optional[float]
    As_beam_bottom_mm2: Optional[float]
    As_beam_top_mm2: Optional[float]
    checks: List[ExtendedCheck]
    closure_N_kN: float
    closure_M_kNm: float
    beam_design: Optional[BeamPreDesign] = None
    ssi: Optional[SSIResult] = None
    opensees_comparison: Optional[OpenSeesComparison] = None
    opensees_3d: Optional[OpenSees3DResult] = None
    out_of_plane: Optional[Dict[str,float]] = None
    vertical_contact_3d: Optional[VerticalContactFeasibility] = None
    spatial_loads: Optional[ResultantWrench] = None
    beam_design_3d: Optional[Beam3DEC2Review] = None
    # Sapatas da análise integrada: 0 bordo, 1 interior. Somente casos ELU MEF.
    pad_design_3d: tuple[PadShellEC2Review, ...] = ()
    geo_review_3d: Optional[GeoCoupledAudit] = None


@dataclass
class StrapResult:
    model: StrapModel
    cases: List[StrapCase]
    warnings: List[str]
    references: List[str]
    da1_provenance_audit: Any | None = None
    calculated_at: str = field(default_factory=lambda: __import__("datetime").datetime.now().astimezone().isoformat(timespec="seconds"))

    @property
    def status(self):
        # VERIFICAR é o melhor estado possível, porque EC2 das duas sapatas,
        # ligações e comportamento 3D ainda não estão integralmente verificados.
        if any(c.status=='NÃO OK' for z in self.cases for c in z.checks):return 'NÃO OK'
        return 'VERIFICAR'

    @property
    def release_audit(self):
        from .release_audit import audit_strap_release
        return audit_strap_release(self)

    @property
    def assembly_diagnostic(self) -> Dict[str,Any]:
        """Diagnóstico do CONJUNTO, nunca aprovação da viga isoladamente."""
        failures=[(z.case,z.combination,c.name) for z in self.cases for c in z.checks
                  if c.status=='NÃO OK']
        pending=[(z.case,z.combination,c.name) for z in self.cases for c in z.checks
                 if c.status=='VERIFICAR']
        return {
            'status':self.status,
            'foundation_edge':'EC2 local PENDENTE',
            'foundation_inner':'EC2 local PENDENTE',
            'beam':'EC2 parcial; ligações e 3D PENDENTES',
            'geotechnical':'NÃO OK' if any(x[2].startswith(('Equilíbrio espacial','Pressão','Capacidade')) for x in failures)
                           else 'VERIFICAR',
            'failures':failures,
            'pending':pending,
        }


def _integral_ramp(x: float, left: float, right: float) -> float:
    """Integral de F(x) para carga uniforme total unitária sobre [left,right]."""
    if x<=left:return 0.
    if x>=right:return x-(left+right)/2
    return (x-left)**2/(2*(right-left))


def _strap_reactions_geometry(model: StrapModel, coords: Dict[str, Dict[str,float]]) -> Dict[str,float]:
    """Geometria rigorosa no referencial local da ligação, independentemente do azimute.

    Origem: nó do pilar de bordo. +s: direção do nó interior.
    +t: perpendicular esquerda a +s. A sapata tem B paralela a s e L a t.
    Em ``boundary_side`` left/right referem-se aos lados s-/s+ do elemento,
    nunca ao X global. As faces das fundações devem estar separadas.
    """
    for node in (model.node_edge, model.node_inner):
        if node not in coords:
            raise ExtendedInputError(f'Viga de equilíbrio: nó {node} sem coordenadas importadas.')
    xedge = float(coords[model.node_edge]['x'])
    yedge = float(coords[model.node_edge]['y'])
    xinner = float(coords[model.node_inner]['x'])
    yinner = float(coords[model.node_inner]['y'])
    if not all(math.isfinite(z) for z in (xedge,yedge,xinner,yinner)):
        raise ExtendedInputError('Coordenadas dos nós não finitas.')
    dx, dy = xinner-xedge, yinner-yedge
    distance = math.hypot(dx,dy)
    if distance < 0.10:
        raise ExtendedInputError('Os nós da viga são coincidentes ou estão separados menos de 0,10 m.')
    ux, uy = dx/distance, dy/distance
    tx, ty = -uy, ux
    if model.boundary_side not in ('left','right'):
        raise ExtendedInputError('Face do pilar: selecione lado exterior (left) ou lado interior (right).')
    for key in ('B_edge','L_edge','h_edge','B_inner','L_inner','h_inner',
                'column_edge_bx','column_inner_bx','beam_b','beam_h'):
        val = float(getattr(model,key))
        if not math.isfinite(val) or val<=0:
            raise ExtendedInputError(f'Viga de equilíbrio: {key} deve ser positivo e finito.')
    if (model.ks_edge_kN_m3<0 or model.ks_inner_kN_m3<0 or
        not all(math.isfinite(v) for v in (model.ks_edge_kN_m3,model.ks_inner_kN_m3))):
        raise ExtendedInputError('Módulos ks devem ser finitos e não negativos.')
    if (model.ks_edge_kN_m3>0) != (model.ks_inner_kN_m3>0):
        raise ExtendedInputError('Preencha ambos os módulos ks, ou deixe ambos a zero.')
    if model.ssi_engine not in ("analitico","validacao_opensees","experimental_3d","experimental_3d_friction"):
        raise ExtendedInputError("Motor SSI desconhecido; selecione Analítico, Validação 2D ou MEF 3D experimental.")
    if model.ssi_engine=='experimental_3d_friction':
        if not (model.ks_edge_kN_m3>0 and model.ks_inner_kN_m3>0):
            raise ExtendedInputError('Contacto 3D: ks normal positivo obrigatório nas duas sapatas.')
        try:
            FrictionContact3D(model.kt_edge_kN_m3,model.kt_inner_kN_m3,
                              model.mu_edge,model.mu_inner,model.contact_source).validate()
            from .interface_estimate import check_strap_estimated_reference
            check_strap_estimated_reference(model)
        except (ValueError,TypeError) as exc:
            raise ExtendedInputError(str(exc)) from exc
    if model.beam_soil_contact:
        raise ExtendedInputError('A viga apoiada no solo exige interação solo-estrutura; não é suportada pelo modelo sem contacto.')
    ly_e = model.column_edge_ly or model.column_edge_bx
    ly_i = model.column_inner_ly or model.column_inner_bx
    if not all(math.isfinite(z) and z > 0 for z in (ly_e, ly_i)):
        raise ExtendedInputError('As dimensões transversais dos pilares devem ser positivas.')
    for which in ('edge','inner'):
        if getattr(model,'pad_'+which+'_orientation')=='local':
            B=getattr(model,'B_'+which);L=getattr(model,'L_'+which)
            bx=getattr(model,'column_'+which+'_bx')
            ly=getattr(model,'column_'+which+'_ly') or bx
            if B < bx or L < ly:
                raise ExtendedInputError('A sapata deve alojar integralmente o pilar correspondente, nos eixos locais s/t.')
    offset = (model.B_edge-model.column_edge_bx)/2
    cedge = offset if model.boundary_side=='left' else -offset
    cinner = distance
    centers = {}
    spans = {}
    transverse = {}
    for which, axis_center, width, depth in (
        ('edge',cedge,model.B_edge,model.L_edge),
        ('inner',cinner,model.B_inner,model.L_inner)):
        mode=getattr(model,'pad_'+which+'_orientation')
        if mode not in ('local','original'):
            raise ExtendedInputError('Orientação da sapata deve ser local ou original.')
        original=getattr(model,'pad_'+which+'_original')
        if mode=='original':
            if not isinstance(original,dict):
                raise ExtendedInputError('Não existe geometria original da sapata '+which+'. Reimporte do cadastro.')
            geo=Geometry(**original)
            if abs(float(geo.B)-width)>1e-7 or abs(float(geo.L)-depth)>1e-7:
                # Geometrias originais são representadas integralmente, incluindo B e L.
                raise ExtendedInputError('As dimensões da sapata '+which+' foram alteradas; recupere novamente do cadastro para preservar a geometria exata.')
            bx,ly=geo.bx,geo.ly if geo.column_shape=='rectangular' else geo.bx
            if abs(geo.column_offset_x)+bx/2>width/2+1e-8 or abs(geo.column_offset_y)+ly/2>depth/2+1e-8:
                raise ExtendedInputError('Pilar exterior aos limites da sapata original '+which+'.')
            node_x=xedge if which=='edge' else xinner
            node_y=yedge if which=='edge' else yinner
            cx=node_x-geo.column_offset_x
            cy=node_y-geo.column_offset_y
            ds=(cx-xedge)*ux+(cy-yedge)*uy
            dt=(cx-xedge)*tx+(cy-yedge)*ty
            # Interseção EXATA do eixo da viga (t=0) com o retângulo global.
            # Projetar os quatro cantos sobre s não equivale à linha de
            # contacto da viga com a sapata, particularmente para vigas oblíquas.
            smin,smax=-float('inf'),float('inf')
            for p0,direction,c,half in ((xedge,ux,cx,width/2),(yedge,uy,cy,depth/2)):
                low,high=c-half,c+half
                if abs(direction)<1e-12:
                    if p0<low-1e-9 or p0>high+1e-9:
                        raise ExtendedInputError('O eixo da viga não atravessa a sapata original '+which+'.')
                    continue
                t1,t2=(low-p0)/direction,(high-p0)/direction
                smin=max(smin,min(t1,t2));smax=min(smax,max(t1,t2))
            if smax-smin<1e-5:
                raise ExtendedInputError('A viga não intercepta a sapata original '+which+' com extensão suficiente.')
            spans[which]=(smin,smax)
            centers[which]=ds
            transverse[which]=dt
        else:
            spans[which]=(axis_center-width/2,axis_center+width/2)
            centers[which]=axis_center
            transverse[which]=0.0
    cedge,cinner=centers['edge'],centers['inner']
    left1,right1=spans['edge'];left2,right2=spans['inner']
    gap=left2-right1
    if gap<=0.05:
        raise ExtendedInputError('Os contornos projetados das sapatas sobrepõem-se, ou o vão livre é insuficiente; considere uma sapata dupla.')
    if model.beam_b>min(model.L_edge,model.L_inner):
        raise ExtendedInputError('A largura da viga excede a dimensão transversal nominal de uma sapata.')
    if cinner-cedge <= 1e-5:
        raise ExtendedInputError('Os centros das fundações coincidem ao longo do eixo da viga.')
    return {'x_edge':0.,'x_inner':distance,'c_edge':cedge,'c_inner':cinner,
            'pad1_left':left1,'pad1_right':right1,
            'pad2_left':left2,'pad2_right':right2,
            'pad1_t':transverse['edge'],'pad2_t':transverse['inner'],
            'preserved_original':(model.pad_edge_orientation=='original' or model.pad_inner_orientation=='original'),
            'clear_span':gap,'x_beam_mid':(right1+left2)/2,
            'center_distance':cinner-cedge,'column_distance':distance,
            'origin_x':xedge,'origin_y':yedge,
            'axis_s_x':ux,'axis_s_y':uy,'axis_t_x':tx,'axis_t_y':ty,
            'azimuth_deg':math.degrees(math.atan2(uy,ux))}


def _strap_xy(g: Dict[str,float], s:float, t:float=0.) -> Tuple[float,float]:
    """Coordenadas locais da ligação -> globais XY (m)."""
    return (g['origin_x']+s*g['axis_s_x']+t*g['axis_t_x'],
            g['origin_y']+s*g['axis_s_y']+t*g['axis_t_y'])


def _strap_pad_corners(g: Dict[str,float], center_s:float, B:float, L:float):
    return [_strap_xy(g,center_s-B/2,-L/2),
            _strap_xy(g,center_s+B/2,-L/2),
            _strap_xy(g,center_s+B/2,L/2),
            _strap_xy(g,center_s-B/2,L/2)]



def strap_footprint_polygon(model: StrapModel, geometry: Dict[str,float], which: str) -> List[Tuple[float,float]]:
    """Contorno real da sapata; nunca substituir um retângulo oblíquo pela sua envolvente."""
    if which not in ('edge','inner'):
        raise ValueError('Fundação desconhecida.')
    if getattr(model,'pad_'+which+'_orientation')=='original':
        original=getattr(model,'pad_'+which+'_original')
        if not original:
            raise ValueError('Falta a geometria original.')
        raw=Geometry(**original)
        nx=geometry['origin_x']+(geometry['column_distance'] if which=='inner' else 0)*geometry['axis_s_x']
        ny=geometry['origin_y']+(geometry['column_distance'] if which=='inner' else 0)*geometry['axis_s_y']
        cx=nx-raw.column_offset_x
        cy=ny-raw.column_offset_y
        return [(cx+sx*raw.B/2,cy+sy*raw.L/2) for sx,sy in ((-1,-1),(1,-1),(1,1),(-1,1))]
    center=geometry['c_edge'] if which=='edge' else geometry['c_inner']
    return _strap_pad_corners(geometry,center,getattr(model,'B_'+which),getattr(model,'L_'+which))

def build_strap_site_mesh(model: StrapModel, geometry: Dict[str,float], *,
                          nx:int=6, ny:int=4):
    """Malha XY real, para inspeção VTK e análise ELS experimental conjunta.

    Em modo 'original', B/L permanecem alinhados a X/Y globais e o
    centro geométrico conserva os desvios do pilar. Os nós de ligação
    situam-se nos pilares, não nos centros geométricos. A malha não
    prova validade do comportamento solo-viga-placa nem substitui EC2/EC7.
    """
    from .opensees_3d import Pad3D, build_mesh_3d, check_mesh
    g=geometry
    pads=[]
    for which,title,ss,tt in (("edge","Bordo",g['c_edge'],g['pad1_t']),
                               ("inner","Interior",g['c_inner'],g['pad2_t'])):
        orig=getattr(model,'pad_'+which+'_orientation')=='original'
        pads.append(Pad3D(title,ss,getattr(model,'B_'+which),getattr(model,'L_'+which),
                          getattr(model,'h_'+which),
                          getattr(model,'ks_'+which+'_kN_m3') or 1.,
                          center_t=tt,rotation_deg=0. if orig else None))
    pts=((0.,0.),(g['column_distance']*g['axis_s_x'],
                    g['column_distance']*g['axis_s_y']))
    mesh=build_mesh_3d(tuple(pads),azimuth_deg=g['azimuth_deg'],nx=nx,ny=ny,
                       beam_line_xy=pts)
    check_mesh(mesh)
    return mesh


def _strap_local_actions(a:ActionSet,g:Dict[str,float],height:float):
    """Transformação vetorial para o eixo longitudinal s e transversal t.

    Momento longitudinal no plano vertical = componente do vetor momento
    global no eixo t + H_s*z, preservando a convenção XZ existente.
    Ação transversal H_t, momento sobre s e torsão Mz não são resolvidas.
    """
    ux,uy,tx,ty=g['axis_s_x'],g['axis_s_y'],g['axis_t_x'],g['axis_t_y']
    hs=ux*a.Hx+uy*a.Hy
    ht=tx*a.Hx+ty*a.Hy
    m_about_s=ux*a.Mx+uy*a.My
    m_about_t=tx*a.Mx+ty*a.My
    return {'Hs':hs,'Ht':ht,'Ms':m_about_s,'Mt':m_about_t,
            'Mz':a.Mz,'Mlong':m_about_t+hs*height}


def calculate_strap(model:StrapModel,base:ProjectData, *,
                    only_case:tuple[str,str]|None=None,
                    postprocess_callback:Callable[[Any],None]|None=None)->StrapResult:
    """Modelo inicial de equilíbrio no plano XZ com pressões uniformes impostas.

    * Inclui as ações verticais dos dois nós, My, Hx·z e pesos de fundações/viga.
    * Não resolve rigidez real, compatibilidade de assentamentos, contacto 3D nem
      amarrações; essas verificações continuam pendentes de validação independente.
    """
    g=_strap_reactions_geometry(model,base.node_coordinates)
    fem_elu_selected=parse_case_spec(model.fem_elu_cases)
    if fem_elu_selected and model.ssi_engine not in ('experimental_3d','experimental_3d_friction'):
        raise ExtendedInputError('ELU MEF selecionado: ative primeiro o motor OpenSeesPy 3D no editor.')
    # As sapatas originais e o cadastro têm de descrever a MESMA geometria.
    # Alterações posteriores à S31/S23 invalidam os dados guardados na viga.
    for which, node in (("edge", model.node_edge), ("inner", model.node_inner)):
        if getattr(model, 'pad_'+which+'_orientation') != 'original':
            continue
        snapshot=getattr(model, 'pad_'+which+'_original')
        current=[e for e in getattr(base,'foundation_registry',[])
                 if e.get('kind')=='isolated' and [str(x) for x in e.get('nodes',[])]==[str(node)]]
        if snapshot is None or not current:
            continue
        geo_current=current[0].get('geometry') or {}
        keys=('B','L','h','bx','ly','column_shape','column_offset_x','column_offset_y')
        def equivalent(key):
            lhs,rhs=snapshot.get(key),geo_current.get(key)
            try:return abs(float(lhs)-float(rhs)) < 1.e-7
            except (ValueError,TypeError):return lhs==rhs
        if any(not equivalent(k) for k in keys):
            raise ExtendedInputError(
                f'Sapata {current[0].get("name",node)} (nó {node}) foi alterada depois de configurar '
                f'a viga {model.name}. Abra a viga, selecione «Reutilizar dimensões das sapatas '
                'existentes» e guarde novamente antes de calcular o CONJUNTO.')
    if model.beam_h>base.geometry.D:
        raise ExtendedInputError('A espessura da viga excede a profundidade de fundação D; confirme o corte vertical.')
    if base.soil.water_table_depth<base.geometry.D-1e-8:
        raise ExtendedInputError('Há pressão hidrostática na base. O modelo preliminar da viga de equilíbrio ainda não trata UPL/nível freático; utilize análise de interação solo-estrutura.')
    if not base.reaction_table.rows:raise ExtendedInputError('Importe as reações dos dois nós.')
    supports=[ColumnSupport(model.node_edge,0,0,model.column_edge_bx,model.column_edge_ly or model.column_edge_bx),
              ColumnSupport(model.node_inner,1,0,model.column_inner_bx,model.column_inner_ly or model.column_inner_bx)]
    pseudo=ExtendedProject(kind='combined',supports=supports)
    reactions=_reactions_by_case(pseudo,base,engine)
    da1_input_audit=audit_da1_provenance(base.reaction_table,(model.node_edge,model.node_inner))
    z=base.geometry.action_height_above_base
    gamma_c=base.geometry.gamma_concrete
    gamma_b=base.geometry.gamma_backfill
    area1=model.B_edge*model.L_edge;area2=model.B_inner*model.L_inner
    gamma1=(gamma_c*model.h_edge+gamma_b*max(0,base.geometry.D-model.h_edge))*area1
    gamma2=(gamma_c*model.h_inner+gamma_b*max(0,base.geometry.D-model.h_inner))*area2
    # Peso da viga apenas no vão livre: não duplicar o betão nas sapatas.
    gamma_beam=gamma_c*model.beam_b*model.beam_h*g['clear_span']
    out=[]
    for case,kind,actions in reactions:
        if only_case is not None and str(case)!=str(only_case[0]):
            continue
        a1,a2=actions[model.node_edge],actions[model.node_inner]
        l1=_strap_local_actions(a1,g,z)
        l2=_strap_local_actions(a2,g,z)
        # Subproblema longitudinal 1D é calculável, mesmo quando existe uma
        # componente transversal. A análise ESPACIAL continua PENDENTE e NÃO
        # se pode atribuir conformidade global às duas sapatas.
        out_plane={
            'Ht_edge_kN':l1['Ht'],'Ht_inner_kN':l2['Ht'],
            'Ms_edge_kNm':l1['Ms'],'Ms_inner_kNm':l2['Ms'],
            'Mz_edge_kNm':l1['Mz'],'Mz_inner_kNm':l2['Mz'],
            'Ht_total_kN':l1['Ht']+l2['Ht'],
            'M_roll_est_kNm':l1['Ms']+l2['Ms']+(l1['Ht']+l2['Ht'])*z,
            'Mz_total_kNm':l1['Mz']+l2['Mz']}
        out_plane['pad_edge_t_m']=g['pad1_t']
        out_plane['pad_inner_t_m']=g['pad2_t']
        has_out_plane=any(abs(v)>1e-7 for v in out_plane.values())
        if g['preserved_original']:
            # 1D projeta reações nos eixos locais. Não resolve a flexão espacial
            # das sapatas globais, nem a torção transmitida por excentricidade transversal.
            has_out_plane=True
        combos=['ELS'] if kind.startswith('ELS') else ['C1','C2'] if base.reaction_table.ec7_mode=='all_both' else []
        if kind=='ELU' and not combos:
            c1=parse_case_spec(base.reaction_table.c1_cases)
            c2=parse_case_spec(base.reaction_table.c2_cases)
            if base.reaction_table.ec7_mode=='separate_c2' and not c1 and case not in c2:
                c1={case}
            if (case in c1)==(case in c2):raise ExtendedInputError(f'Combinação {case}: classificação DA1 ambígua.')
            combos=['C1' if case in c1 else 'C2']
        for combo in combos:
            if only_case is not None and combo!=only_case[1]:
                continue
            gf=1.35 if combo=='C1' else 1.0
            w1,w2,wb=gamma1*gf,gamma2*gf,gamma_beam*gf
            # My compatível com a transferência de resultantes no motor existente.
            m1=l1['Mlong'];m2=l2['Mlong']
            # Guardar as SEIS componentes e respetivos braços em XY global,
            # sem as reduzir à projeção longitudinal do modelo 1D.
            p1=_strap_xy(g,g['x_edge'])
            p2=_strap_xy(g,g['x_inner'])
            c1=_strap_xy(g,g['c_edge'],g['pad1_t'])
            c2=_strap_xy(g,g['c_inner'],g['pad2_t'])
            cb=_strap_xy(g,g['x_beam_mid'])
            spatial_loads=resultant_3d((
                point_from_action(model.node_edge,a1,p1,z),
                point_from_action(model.node_inner,a2,p2,z),
                downward_weight('Peso sapata bordo',w1,c1),
                downward_weight('Peso sapata interior',w2,c2),
                downward_weight('Peso viga (resultante)',wb,cb),
            ),origin_m=(g['origin_x'],g['origin_y'],0.))
            netV=a1.N+a2.N+w1+w2+wb
            if abs(spatial_loads.force_kN[2]+netV)>1e-7*max(1.,netV):
                raise ExtendedInputError(f'Combinação {case}: passaporte espacial não fecha a força Z.')
            sumM=(a1.N*g['x_edge']+a2.N*g['x_inner']+m1+m2+
                  w1*g['c_edge']+w2*g['c_inner']+wb*g['x_beam_mid'])
            Rinner=(sumM-netV*g['c_edge'])/g['center_distance']
            Redge=netV-Rinner
            label=f'{case} {combo}'
            checks=[]
            if kind=='ELU':
                checks.append(ExtendedCheck('EC7 DA1 — ORIGEM',
                    'Identificação das combinações A1/M1 e A2/M2',label,
                    None,None,None,'VERIFICAR','',
                    'NP EN 1997-1:2010 §2.4.7.3.4.2, Anexo A',
                    da1_input_audit.status+': '+da1_input_audit.details))
            if g['preserved_original']:
                checks.append(ExtendedCheck('MODELO ESPACIAL',
                    'Sapatas na orientação original — análise espacial pendente',label,
                    None,None,None,'VERIFICAR','','NP EN 1992-1-1 §9.8.3; NP EN 1997-1 §6.5',
                    f'Centros fora do eixo local: t1={g["pad1_t"]:.3f} m; t2={g["pad2_t"]:.3f} m. '
                    'O submodelo longitudinal não verifica torção, pressões espaciais ou ligações.'))
            if has_out_plane:
                checks.append(ExtendedCheck(
                    'MODELO ESPACIAL','Ações transversais/torção NÃO verificadas',label,
                    abs(out_plane['Ht_total_kN']),None,None,'VERIFICAR','kN',
                    'Equilíbrio 3D / NP EN 1997-1 §6.5 / NP EN 1992-1-1 §6',
                    f'Ht1={l1["Ht"]:.3f} kN; Ht2={l2["Ht"]:.3f} kN; '
                    f'Ms+Ht·z={out_plane["M_roll_est_kNm"]:.3f} kNm; '
                    f'Mz={out_plane["Mz_total_kNm"]:.3f} kNm. '
                    'As reações verticais/pressões apresentadas pertencem SÓ ao '
                    'submodelo longitudinal; não resolvem as ações espaciais. '
                    'É obrigatória análise espacial independente antes de aprovação.'))
            if netV>0 and min(Redge,Rinner)<0:
                along = [(x-g['origin_x'])*g['axis_s_x']+(y-g['origin_y'])*g['axis_s_y']
                         for side in ('edge','inner')
                         for x,y in strap_footprint_polygon(model,g,side)]
                position = sumM/netV
                if position < min(along)-1e-8 or position > max(along)+1e-8:
                    checks.append(ExtendedCheck('EC7 EQU','Resultante fora das duas sapatas',label,
                        position,None,None,'NÃO OK','m','Equilíbrio',
                        f'Posição longitudinal {position:.3f} m, apoios entre {min(along):.3f} e {max(along):.3f} m.'))
            for title,R,area in [('Bordo',Redge,area1),('Interior',Rinner,area2)]:
                if R<=0:
                    checks.append(ExtendedCheck('EC7 EQU','Fundação '+title+' sem compressão no modelo uniforme',label,R,0,None,
                        'NÃO OK' if netV<=0 else 'VERIFICAR','kN','NP EN 1997-1 §6.5',
                        'Reação algébrica do modelo centrado. Avaliar o contacto unilateral e a transferência pela viga.'))
            q1=Redge/area1;q2=Rinner/area2
            contact_audit=None
            if kind.startswith('ELS'):
                # Condição NECESSÁRIA independente da rigidez: equilíbrio espacial
                # com q>=0 sobre os contornos verdadeiros das fundações.
                # Mantém a convenção de sinais de _strap_local_actions:
                # sum(R*s)=sum(N*s)+sum(M_t)+sum(H_s*z)
                # sum(R*t)=sum(N*t)-sum(M_s)+sum(H_t*z)
                target_t=(w1*g['pad1_t']+w2*g['pad2_t']
                          -l1['Ms']-l2['Ms']+z*(l1['Ht']+l2['Ht']))
                try:
                    gross_limit=(base.soil.sigma_adm_kpa
                                 if is_sls_limit(base.soil) and
                                 base.soil.sigma_adm_type=='gross' and base.soil.sigma_adm_kpa>0 else None)
                    contact_audit=minimum_peak_pressure(
                        [strap_footprint_polygon(model,g,'edge'),
                         strap_footprint_polygon(model,g,'inner')],
                        origin=(g['origin_x'],g['origin_y']),
                        axis_s=(g['axis_s_x'],g['axis_s_y']),
                        required_N_kN=netV,required_Ns_kNm=sumM,
                        required_Nt_kNm=target_t,pressure_limit_kpa=gross_limit)
                    impossible=contact_audit.status in ('SEM COMPRESSÃO','LIMITE IMPOSSÍVEL — CERTIFICADO')
                    checks.append(ExtendedCheck(
                        'EC7 ELS — CONDIÇÃO NECESSÁRIA',
                        'Equilíbrio espacial sem tração — limite inferior de qmax',label,
                        contact_audit.q_min_peak_kpa,gross_limit,None,
                        'NÃO OK' if impossible else 'VERIFICAR','kPa',
                        'Equilíbrio estático espacial; NÃO substitui EC7 §6.5/§6.6',
                        contact_audit.detail+' Verificar proveniência de σadm e modelo deformável.'))
                except (ValueError,ArithmeticError) as exc:
                    checks.append(ExtendedCheck(
                        'EC7 ELS — CONDIÇÃO NECESSÁRIA','Auditoria espacial não concluída',label,
                        None,None,None,'VERIFICAR','','Equilíbrio estático',str(exc)))
            if min(Redge,Rinner)<0 or netV<=0:
                checks.append(ExtendedCheck('Modelo longitudinal','Pressões e esforços da viga por reações uniformes',label,None,None,None,'VERIFICAR','','Equilíbrio',
                    'Modelo uniforme incompatível com contacto unilateral. Consultar a análise de interação.'))
            elif kind.startswith('ELS'):
                qlimit=base.soil.sigma_adm_kpa if is_sls_limit(base.soil) else base.soil.q_sls_limit if base.soil.geotechnical_input_mode=='parameters' else 0.0
                if qlimit>0:
                    is_net=(is_sls_limit(base.soil) and base.soil.sigma_adm_type=='net')
                    if is_net and base.soil.sigma0_reference_kpa<0:
                        raise ExtendedInputError('σadm líquida: falta a tensão geostática de referência σv0 para a comparação.')
                    for title,q in [('Bordo',q1),('Interior',q2)]:
                        if q<=0:
                            continue  # O modelo uniforme exige tração no terreno.
                        q_compare=q-base.soil.sigma0_reference_kpa if is_net else q
                        ch=_check('EC7 ELS','Pressão '+title,label,q_compare,qlimit,'kPa','Critério de projeto / EC7 §6.6')
                        if g['preserved_original'] and ch.status=='OK':
                            ch.status='VERIFICAR'
                            ch.note='Pressão MÉDIA longitudinal; verificar qmax espacial nas sapatas XY preservadas.'
                        checks.append(ch)
                else:
                    checks.append(ExtendedCheck('EC7 ELS','Pressão sem critério fornecido',label,max(q1,q2),None,None,'VERIFICAR','kPa','EC7 §6.6'))
            else:
                if is_limit(base.soil):
                    checks.append(ExtendedCheck('EC7 GEO','Resistência sem parâmetros geotécnicos',label,max(q1,q2),None,None,'VERIFICAR','kPa','NP EN 1997-1 §6.5'))
                    if is_estimated_elu(base.soil):
                        checks.append(ExtendedCheck("EC7 GEO — qRd estimado",
                            "Estimativa exige resultante e área efetiva XY",label,None,estimated_elu_limit(base.soil),
                            None,"VERIFICAR","kPa","Hipótese do projetista; EC7 6.5.2",
                            estimated_elu_note(base.soil)+" Modelo longitudinal não determina a área efetiva XY."))
                    elif is_uls_limit(base.soil):
                        checks.append(ExtendedCheck('EC7 GEO — qRd fornecido',
                            'Resistência qRd requer área efetiva de cada sapata',label,None,base.soil.q_rd_kpa,
                            None,'VERIFICAR','kPa','EC7 6.5.2',
                            'Modelo longitudinal não determina qEd na área efetiva XY de cada sapata; não aprovar GEO.'))
                else:
                    # Reutiliza o motor do EC7 com geometrias individuais,
                    # incluindo pesos próprios. A força transferida pela viga é
                    # aplicada à base como força axial equivalente centrada.
                    for title,B,L,h,R,W in [('Bordo',model.B_edge,model.L_edge,model.h_edge,Redge,w1),
                                           ('Interior',model.B_inner,model.L_inner,model.h_inner,Rinner,w2)]:
                        geo=Geometry(**{**asdict(base.geometry),'B':B,'L':L,'h':h,'column_offset_x':0.,'column_offset_y':0.,'action_height_above_base':0.})
                        equiv=ActionSet(name=f'Acao equivalente GEO - {title}',N=R-W,Hx=0.,Hy=0.,Mx=0.,My=0.,Mz=0.)
                        for cond in _conditions(base.soil):
                            try:
                                bearing=bearing_resistance_ec7(equiv,geo,base.soil,combo,cond,dead_factor=gf)
                            except engine.CalculationError as exc:
                                checks.append(ExtendedCheck('EC7 GEO','Capacidade '+title+' ('+cond+')',label,
                                    None,None,None,'VERIFICAR','kN','EC7 §6.5.2',str(exc)))
                                continue
                            chk=_check('EC7 GEO',f'Capacidade {title} ({cond})',label,bearing['Vd'],bearing['Rd'],'kN','EC7 §6.5 / Anexo D')
                            # Nunca APROVAR uma capacidade GEO do conjunto com uma
                            # força vertical equivalente CENTRADA e H=0.
                            # O modelo não contém os momentos/forças individuais 3D.
                            original_status=chk.status
                            chk.status='VERIFICAR'
                            chk.note=(f'TRIAGEM 1D com resultado {original_status}; ' 
                                      'modelo longitudinal centrado; desconsidera excentricidades '
                                      'transversais, ações horizontais e efeitos de interação; '
                                      'não comprova GEO EC7 3D. ' + (chk.note or ''))
                            checks.append(chk)
            # Solução exata do vão livre de viga. Reações do terreno são
            # uniformes APENAS nas sapatas. Entre faces não existe contacto.
            xleft,xright=g['pad1_right'],g['pad2_left']
            vleft=Redge-w1-a1.N
            mleft=((Redge-w1)*(xleft-g['c_edge'])
                   -a1.N*(xleft-g['x_edge'])+m1)
            uniform_contact = min(Redge,Rinner)>=0 and netV>0
            beam = mmr = vr = asflex_bottom = asflex_top = None
            if uniform_contact:
                span=clear_span_envelope(xleft,xright,mleft,vleft,wb/g['clear_span'])
                # A estrutura BeamPreDesign é conservada para compatibilidade,
                # mas nenhuma proposta EC2 é exibida ou validada em ELS.
                beam=preliminary_beam_design(span,model.beam_b,model.beam_h,
                                            base.geometry.c_nom,base.materials)
                vr=span.v_abs_max
                mmr=max(abs(span.m_max),abs(span.m_min))
                asflex_bottom=beam.bottom.as_required_mm2 if kind=="ELU" else 0.
                asflex_top=beam.top.as_required_mm2 if kind=="ELU" else 0.
            if abs(l1['Hs'])+abs(l2['Hs'])>1e-9:
                checks.append(ExtendedCheck('EC7 GEO','Deslizamento global e transferência horizontal entre sapatas',label,
                    abs(l1['Hs']+l2['Hs']),None,None,'VERIFICAR','kN','NP EN 1997-1 §6.5.3',
                    'O equilíbrio longitudinal calcula My devido a Hx, mas não verifica o deslizamento ou as ligações horizontais.'))
            if kind=='ELU' and beam is not None:
                for face in (beam.bottom,beam.top):
                    # Resistência EC2 em ELU; não se reprova a capacidade com ações ELS.
                    status=('VERIFICAR' if face.feasible else 'NÃO OK')
                    checks.append(ExtendedCheck(
                        'EC2 STR',f'Flexão da viga — armadura {face.face}',label,
                        face.m_ed_kNm,face.m_rd_kNm,
                        None,status,'kN.m','NP EN 1992-1-1 §6.1, §9.2.1',
                        f'As,req={face.as_required_mm2:.1f} mm²; '
                        f'proposta={face.bars}Ø{face.diameter_mm} '
                        f'(As={face.as_provided_mm2:.1f} mm²); {face.reason}'))
                sh=beam.shear
                if g['clear_span']/model.beam_h<4.0:
                    checks.append(ExtendedCheck('EC2 STR','Região D / comportamento de viga-parede',label,
                        g['clear_span']/model.beam_h,4.0,None,'VERIFICAR','Llivre/h',
                        'NP EN 1992-1-1 §6.5 / §9.7',
                        'Vão curto: a hipótese de viga esbelta poderá não ser adequada; modelo de escoras e tirantes necessário.'))
                checks.append(ExtendedCheck('EC2 STR','Corte da viga — limite da escora',label,
                    sh.ved_kN,sh.vrdmax_kN,None,
                    'VERIFICAR' if sh.ved_kN<=sh.vrdmax_kN else 'NÃO OK',
                    'kN','NP EN 1992-1-1 §6.2.3 (6.9)',
                    'Modelo de treliça θ com cot θ=2,0; obrigatória verificação de regiões D e interfaces.'))
                checks.append(ExtendedCheck('EC2 STR','Corte da viga — estribos propostos',label,
                    sh.ved_kN,sh.vrd_s_kN,None,
                    'VERIFICAR' if sh.feasible else 'NÃO OK',
                    'kN','NP EN 1992-1-1 §6.2.3 e §9.2.2',
                    f'VRd,c={sh.vrdc_kN:.1f} kN; estribos {sh.legs}ramos '
                    f'Ø{sh.diameter_mm}/{sh.spacing_mm} mm; {sh.reason}'))
            checks.append(ExtendedCheck('EC2 STR','Flexão/punçoamento/ancoragens de ambas as sapatas',label,None,None,None,'VERIFICAR','','NP EN 1992-1-1 §6 e §9.8'))
            ssi=None
            comparison=None
            mef_3d=None
            if kind.startswith('ELS') and model.ks_edge_kN_m3>0:
                # Carga e momentos no referencial da viga; viga só no vão livre.
                try:
                    ssi_arguments=dict(
                        center_distance=g['center_distance'], beam_b=model.beam_b,
                        beam_h=model.beam_h,Ecm_MPa=concrete_properties(base.materials)['Ecm'],
                        ks_edge=model.ks_edge_kN_m3,ks_inner=model.ks_inner_kN_m3,
                        B_edge=model.B_edge,L_edge=model.L_edge,
                        B_inner=model.B_inner,L_inner=model.L_inner,
                        N_edge=a1.N,N_inner=a2.N,W_edge=w1,W_inner=w2,
                        M_edge=m1,M_inner=m2+a2.N*(g['x_inner']-g['c_inner']),
                        edge_column_offset=g['x_edge']-g['c_edge'],
                        beam_weight=wb,
                        beam_weight_position=g['x_beam_mid']-g['c_edge'])
                    try:
                        ssi=solve_strap_ssi(**ssi_arguments)
                    except (ValueError,ArithmeticError) as exc:
                        ssi=None
                        checks.append(ExtendedCheck('EC7 ELS',
                            'Submodelo Winkler 1D — análise não concluída',label,
                            None,None,None,'VERIFICAR','','Winkler 1D',
                            f'Submodelo separado sem resultados: {exc}. '
                            'A análise espacial 3D é tentada independentemente.'))
                    # Novo motor conjunto 3D: placa XY original de cada sapata,
                    # viga conectada aos nós reais dos pilares, pesos distribuídos
                    # pelas sapatas e força da viga na posição correspondente.
                    # Só é válido para Fz/Mx/My: solo Winkler NÃO pode reagir
                    # a Fx/Fy/Mz. Bloquear mesmo cargas horizontais opostas.
                    if model.ssi_engine in ('experimental_3d','experimental_3d_friction'):
                        unsupported_3d=any(abs(v)>1e-9 for a in (a1,a2)
                                           for v in (a.Hx,a.Hy,a.Mz))
                        if unsupported_3d and model.ssi_engine=='experimental_3d':
                            mef_3d=OpenSees3DResult('NÃO APLICÁVEL',
                                'Há Hx/Hy ou Mz em pelo menos um dos pilares. '
                                'O contacto vertical unilateral não modela reação '
                                'horizontal, atrito ou resistência à torção do solo. '
                                'O passaporte espacial continua disponível.')
                        else:
                            try:
                                mesh=build_strap_site_mesh(model,g)
                                origin=(g['origin_x'],g['origin_y'])
                                point1=(p1[0]-origin[0],p1[1]-origin[1])
                                point2=(p2[0]-origin[0],p2[1]-origin[1])
                                beam_weight_xy=(cb[0]-origin[0],cb[1]-origin[1])
                                mef_3d=solve_coupled_3d(mesh,
                                    column_actions=(
                                        point_from_action(model.node_edge,a1,point1,z),
                                        point_from_action(model.node_inner,a2,point2,z)),
                                    Ecm_MPa=ssi_arguments['Ecm_MPa'],
                                    beam_b=model.beam_b,beam_h=model.beam_h,
                                    pad_weight_kN=(w1,w2),beam_weight_kN=wb,
                                    beam_weight_xy=beam_weight_xy,
                                    friction_contact=(FrictionContact3D(
                                        model.kt_edge_kN_m3,model.kt_inner_kN_m3,
                                        model.mu_edge,model.mu_inner,model.contact_source)
                                        if model.ssi_engine=='experimental_3d_friction' else None),
                                    postprocess_callback=postprocess_callback)
                            except Exception as exc:
                                # Nunca aprovar se solver/carga/malha falhar.
                                mef_3d=OpenSees3DResult('ERRO',
                                    f'Análise conjunta MEF 3D não concluída: {exc}')
                    if model.ssi_engine in ('experimental_3d','experimental_3d_friction'):
                        checks.append(ExtendedCheck(
                            'EC7 ELS','MEF 3D experimental — domínio de aplicação',label,
                            mef_3d.max_pressure_edge_kpa if mef_3d.executed else None,
                            None,None,'VERIFICAR','kPa',
                            'OpenSeesPy ShellMITC4 / ENT ou ASDimplex / elasticBeamColumn',
                            f'{mef_3d.status}: {mef_3d.detail} '
                            'Não é verificação EC7/EC2; requer validação 3D independente.'))
                    if model.ssi_engine == 'validacao_opensees' and ssi is not None:
                        comparison=compare_with_opensees(ssi,**ssi_arguments)
                        status_map={'COINCIDENTE':'INFORMATIVO',
                                    'DIVERGÊNCIA':'VERIFICAR',
                                    'INDISPONÍVEL':'VERIFICAR',
                                    'NÃO APLICÁVEL':'VERIFICAR',
                                    'ERRO':'VERIFICAR'}
                        checks.append(ExtendedCheck(
                            'EC7 ELS','Validação cruzada OpenSeesPy (2D longitudinal)',label,
                            comparison.relative_error_max,None,None,
                            status_map[comparison.status],'-',
                            'OpenSeesPy / viga elástica e contacto Winkler',
                            f'{comparison.status}: {comparison.detail}'))
                except (ValueError, ArithmeticError) as exc:
                    checks.append(ExtendedCheck('EC7 ELS',
                        'Interação unilateral — análise não concluída', label,
                        None,None,None,'VERIFICAR','','Modelo Winkler unilateral',
                        f'Sem resultados de deslocamentos/pressões: {exc}'))
                else:
                    if ssi is not None:
                        checks.append(ExtendedCheck('EC7 ELS','Interação Winkler — assentamento diferencial',label,
                        abs(ssi.differential_mm),None,None,'VERIFICAR','mm','EC7 §6.6 / hipótese Winkler',
                        f'Bordo={ssi.w_edge_mm:.3f} mm, interior={ssi.w_inner_mm:.3f} mm; '+ssi.note))
                        checks.append(ExtendedCheck('EC7 ELS','Interação unilateral — pressão máxima (indicativa)',label,
                        max(ssi.q_edge_max_kpa,ssi.q_inner_max_kpa),None,None,
                        'INFORMATIVO' if ssi.full_contact else 'VERIFICAR','kPa',
                        'Hipótese Winkler / EC7 §6.6; não é resistência EC7',ssi.note))
                        checks.append(ExtendedCheck('EC7 ELS','Interação unilateral — fração de contacto mínima',label,
                        100*min(ssi.contact_edge_ratio,ssi.contact_inner_ratio),None,None,
                        'INFORMATIVO' if ssi.full_contact else 'VERIFICAR','%',
                        'Hipótese Winkler de molas sem tração',
                        f'Bordo={100*ssi.contact_edge_ratio:.1f}%; interior={100*ssi.contact_inner_ratio:.1f}%; '
                        f'{ssi.iterations} iterações; equilíbrio ΔV={ssi.force_error_kN:.3g} kN, '
                        f'ΔM={ssi.moment_error_kNm:.3g} kNm.'))
            else:
                checks.append(ExtendedCheck('EC7 ELS','Rigidez relativa, assentamento diferencial e rotação',label,None,None,None,'VERIFICAR','','NP EN 1997-1 §6.6',
                    'Para ensaio de rigidez ELS, forneça ks das duas sapatas em kN/m³; σadm isolada não determina ks.'))
            # ANÁLISE ELU SELETIVA: explicitamente solicitada pelo projetista.
            # Nunca executar dezenas de combinações em segundo plano por defeito.
            # A geometria, a caracterização do solo e o solver continuam sujeitos
            # à validação independente. O estado do conjunto permanece VERIFICAR.
            beam_review_3d=None
            pad_reviews_3d=()
            geo_review_3d=None
            if kind=='ELU' and str(case) in fem_elu_selected:
                mesh_elu=None
                if min(model.ks_edge_kN_m3,model.ks_inner_kN_m3)<=0:
                    mef_3d=OpenSees3DResult('NÃO APLICÁVEL',
                        'ELU MEF: ks de ambas as sapatas em falta; não inferir ks de sigma_adm.')
                else:
                    try:
                        mesh=build_strap_site_mesh(model,g)
                        mesh_elu=mesh
                        origin=(g['origin_x'],g['origin_y'])
                        point1=(p1[0]-origin[0],p1[1]-origin[1])
                        point2=(p2[0]-origin[0],p2[1]-origin[1])
                        beam_weight_xy=(cb[0]-origin[0],cb[1]-origin[1])
                        material=concrete_properties(base.materials)
                        contact=(FrictionContact3D(model.kt_edge_kN_m3,model.kt_inner_kN_m3,
                                    model.mu_edge,model.mu_inner,model.contact_source)
                                 if model.ssi_engine=='experimental_3d_friction' else None)
                        mef_3d=solve_coupled_3d(mesh,
                            column_actions=(point_from_action(model.node_edge,a1,point1,z),
                                            point_from_action(model.node_inner,a2,point2,z)),
                            Ecm_MPa=material['Ecm'],beam_b=model.beam_b,
                            beam_h=model.beam_h,pad_weight_kN=(w1,w2),
                            beam_weight_kN=wb,beam_weight_xy=beam_weight_xy,
                            friction_contact=contact,
                            postprocess_callback=postprocess_callback)
                    except Exception as exc:
                        mef_3d=OpenSees3DResult('ERRO',
                            f'Análise MEF 3D ELU não concluída: {type(exc).__name__}: {exc}')
                # Transferência pilar–viga–sapata auditada no domínio OpenSees.
                # É procura de ligação, NÃO resistência de ancoragens/regiões D.
                transfer=getattr(mef_3d,'joint_transfer_audit',None)
                if transfer is not None and transfer.joints:
                    for joint in transfer.joints:
                        which='Bordo' if joint.pad_index==0 else 'Interior'
                        Fx,Fy,Fz=joint.pad_joint_force_kN
                        Mx,My,Mz=joint.pad_joint_moment_kNm
                        checks.append(ExtendedCheck(
                            'EC2 STR — LIGAÇÕES',
                            f'Sapata {which} — transferência nodal 3D', label,
                            abs(Fz),None,None,'VERIFICAR','kN',
                            'NP EN 1992-1-1 §§6.5,8,9.8.3',
                            f'{transfer.status}; ação efetiva no nó da placa: '
                            f'Fx={Fx:.3f}, Fy={Fy:.3f}, Fz={Fz:.3f} kN; '
                            f'Mx={Mx:.3f}, My={My:.3f}, Mz={Mz:.3f} kNm. '
                            'NÃO constitui cálculo de escoras, armaduras ou interface EC2.'))
                else:
                    checks.append(ExtendedCheck(
                        'EC2 STR — LIGAÇÕES','Viga–sapatas — ações nodais 3D',label,
                        None,None,None,'VERIFICAR','',
                        'NP EN 1992-1-1 §§6.5,8,9.8.3',
                        'Auditoria de ligação não disponível: '+
                        (transfer.detail if transfer else 'sem extração global/local completa.')))
                beam_review_3d=review_beam_3d_ec2(mef_3d,
                    combination=f'ELU {case} {combo}',beam_b_m=model.beam_b,
                    beam_h_m=model.beam_h,cover_m=base.geometry.c_nom,
                    materials=base.materials)
                # v1.40: avaliar ações fora do plano antes de propor um STM 2D.
                # Não gerar automaticamente topologias resistentes com apoios
                # artificiais; qualquer STM requer nós/escoras/tirantes explícitos.
                if mesh_elu is not None and transfer is not None and transfer.joints:
                    from dataclasses import replace as _replace_stm
                    try:
                        domain=review_joint_stm_domain(mesh_elu,transfer)
                        mef_3d=_replace_stm(mef_3d,stm_domain_reviews=domain)
                        for st in domain:
                            which='Bordo' if st.pad_index==0 else 'Interior'
                            checks.append(ExtendedCheck(
                                'EC2 STR — LIGAÇÕES',
                                f'Sapata {which} — admissibilidade de STM 2D',label,
                                st.outside_force_fraction,None,None,'VERIFICAR','—',
                                'NP EN 1992-1-1 §6.5 / modelo de equilíbrio 6D',
                                f'{st.status}; fração F fora do plano={st.outside_force_fraction:.3g}; '
                                f'fração M fora do plano={st.outside_moment_fraction:.3g}; '
                                f'{st.detail}'))
                    except (ValueError,ArithmeticError) as exc:
                        checks.append(ExtendedCheck(
                            'EC2 STR — LIGAÇÕES',
                            'Admissibilidade STM 2D — não calculada',label,
                            None,None,None,'VERIFICAR','',
                            'NP EN 1992-1-1 §6.5',str(exc)))
                # v1.31: regiões D / ancoragem reta das barras propostas da viga.
                # A folga geométrica NÃO substitui escoras/tirantes/ancoragem real.
                if mesh_elu is not None and transfer is not None and transfer.joints:
                    from dataclasses import replace as _replace_d
                    def _col_specs(which):
                        snap=getattr(model,'pad_'+which+'_original') or {}
                        orig=getattr(model,'pad_'+which+'_orientation')=='original'
                        cb=float(snap['bx'] if orig and 'bx' in snap
                                 else getattr(model,'column_'+which+'_bx'))
                        cl=float(snap['ly'] if orig and 'ly' in snap
                                 else (getattr(model,'column_'+which+'_ly') or cb))
                        shape=str(snap.get('column_shape','rectangular') if orig
                                  else 'rectangular').lower()
                        return (cb,cl),shape
                    try:
                        s0,shape0=_col_specs('edge');s1,shape1=_col_specs('inner')
                        bars=tuple(face.diameter_mm for face in
                                   (beam_review_3d.bottom,beam_review_3d.top)
                                   if face is not None and face.feasible
                                   and face.diameter_mm is not None)
                        bar_phi=max(bars) if len(bars)==2 else None
                        d_reviews=review_joint_d_regions(
                            mesh_elu,transfer,combination=f'ELU {case} {combo}',
                            column_sizes_m=(s0,s1),column_shapes=(shape0,shape1),
                            cover_m=base.geometry.c_nom,materials=base.materials,
                            bar_diameter_mm=bar_phi)
                        mef_3d=_replace_d(mef_3d,d_region_reviews=d_reviews)
                        for dr in d_reviews:
                            which='Bordo' if dr.pad_index==0 else 'Interior'
                            checks.append(ExtendedCheck(
                                'EC2 STR — LIGAÇÕES',
                                f'Sapata {which} — espaço para amarração reta da viga',label,
                                dr.usable_straight_length_mm,None,None,'VERIFICAR','mm',
                                'NP EN 1992-1-1 §§6.5,8.4,9.8.3',
                                f'{dr.status}; disponível={dr.usable_straight_length_mm}; '
                                f'necessário={dr.lb_screen_mm}; {dr.detail}'))
                    except (ValueError,ArithmeticError) as exc:
                        checks.append(ExtendedCheck(
                            'EC2 STR — LIGAÇÕES','Zona D — geometria / ancoragem não calculada',
                            label,None,None,None,'VERIFICAR','',
                            'NP EN 1992-1-1 §§6.5,8.4,9.8.3',
                            f'Análise de ancoragem indisponível: {exc}.'))
                checks.append(ExtendedCheck('EC2 STR — MEF 3D',
                    'Viga — pré-dimensionamento a partir dos esforços ELU 3D',label,
                    beam_review_3d.envelope.bending_y_kNm if beam_review_3d.envelope else None,
                    None,None,'VERIFICAR','kNm',
                    'NP EN 1992-1-1 §§6.1,6.2,6.3 e 9.8',
                    f'{beam_review_3d.status}: {beam_review_3d.detail} '
                    'A análise numérica NÃO substitui as verificações GEO/EC2 integrais.'))
                pad_review_list=[]
                for i,h in enumerate((model.h_edge,model.h_inner)):
                    review=review_pad_shell_ec2(
                        mef_3d,pad_index=i,combination=f'ELU {case} {combo}',
                        pad_h_m=h,cover_m=base.geometry.c_nom,materials=base.materials)
                    if mesh_elu is not None and review.B and review.L:
                        from dataclasses import replace as _dc_replace
                        which='edge' if i==0 else 'inner'
                        snapshot=getattr(model,'pad_'+which+'_original') or {}
                        if (getattr(model,'pad_'+which+'_orientation')=='original'
                              and str(snapshot.get('column_shape','rectangular')).lower()!='rectangular'):
                            pass  # Sem representação retangular comprovada: não criar perímetro falso.
                        else:
                            try:
                                geo=punching_geometry_preflight(
                                    mesh_elu,pad_index=i,
                                    column_b_m=float(snapshot['bx'] if
                                        getattr(model,'pad_'+which+'_orientation')=='original'
                                        and 'bx' in snapshot else getattr(model,'column_'+which+'_bx')),
                                    column_l_m=float(snapshot['ly'] if
                                        getattr(model,'pad_'+which+'_orientation')=='original'
                                        and 'ly' in snapshot else
                                        (getattr(model,'column_'+which+'_ly') or
                                         getattr(model,'column_'+which+'_bx'))),
                                    pad_h_m=h,cover_m=base.geometry.c_nom)
                            except (TypeError,ValueError,KeyError):
                                pass  # Diagnóstico fica indisponível; EC2 punçoamento sempre pendente.
                            else:
                                review=_dc_replace(review,punching_geometry=geo)
                    # v1.29: integrar pressões de contacto nas secções externas
                    # ao pilar; este controlo é INDEPENDENTE de QGauss.
                    # Só existe se se conhecem as dimensões e o peso próprio
                    # montado nesta combinação. Nunca aprovar EC2 com ele.
                    if mesh_elu is not None and review.B and review.L and review.punching_geometry:
                        gg=review.punching_geometry
                        depth_m=(review.B.effective_depth_mm or 0.)/1000.
                        try:
                            critical=review_critical_sections(
                                mesh_elu,mef_3d,pad_index=i,
                                column_b_m=gg.column_b_m,column_l_m=gg.column_l_m,
                                effective_depth_m=depth_m,
                                pad_weight_kN=(w1,w2)[i],
                                combination=f'ELU {case} {combo}',
                                beam_width_m=model.beam_b)
                        except (TypeError,ValueError,ArithmeticError) as exc:
                            checks.append(ExtendedCheck('EC2 STR — MEF 3D',
                                f'Sapata {"Bordo" if i==0 else "Interior"} — auditoria dos cortes',
                                label,None,None,None,'VERIFICAR','',
                                'NP EN 1992-1-1 §§6.1,6.2; equilíbrio por volume livre',
                                'Não foi possível integrar secções: '+str(exc)))
                        else:
                            review=_dc_replace(review,critical_sections=critical)
                            try:
                                section_shear=screen_section_shear(critical,
                                    B=review.B,L=review.L,materials=base.materials)
                            except (ValueError,ArithmeticError,TypeError) as exc:
                                checks.append(ExtendedCheck('EC2 STR — MEF 3D',
                                    f'Sapata {"Bordo" if i==0 else "Interior"} — corte em secções a d',
                                    label,None,None,None,'VERIFICAR','',
                                    'NP EN 1992-1-1 §6.2.2',f'Triagem não calculada: {exc}'))
                            else:
                                review=_dc_replace(review,section_shear=section_shear)
                    pad_review_list.append(review)
                pad_reviews_3d=tuple(pad_review_list)
                for i,padreview in enumerate(pad_reviews_3d):
                    name='Bordo' if i==0 else 'Interior'
                    data=padreview.B
                    checks.append(ExtendedCheck('EC2 STR — MEF 3D',
                        f'Sapata {name} — flexão bidirecional preliminar ShellMITC4',label,
                        data.m_env_kNm_m if data else None,
                        None,None,'VERIFICAR','kNm/m',
                        'NP EN 1992-1-1 §§6.1, 9.8.2.1; ShellMITC4 (4 Gauss)',
                        f'{padreview.status}: {padreview.detail}'))
                    if padreview.critical_sections is not None:
                        critical=padreview.critical_sections
                        checks.append(ExtendedCheck('EC2 STR — MEF 3D',
                            f'Sapata {name} — cortes de equilíbrio à face e a d',label,
                            critical.max_shear_kN_m,None,None,'VERIFICAR','kN/m',
                            'NP EN 1992-1-1 §§6.1,6.2; controlo por equilíbrio, não verificação',
                            f'{critical.status}: {critical.detail}'))
                    if padreview.section_shear is not None:
                        sc=padreview.section_shear
                        checks.append(ExtendedCheck('EC2 STR — MEF 3D',
                            f'Sapata {name} — corte a d em secções elegíveis (triagem)',label,
                            sc.max_ratio,None,None,'VERIFICAR','VEd/VRd,c (indicativo)',
                            'NP EN 1992-1-1 §6.2.2; VEd por equilíbrio de volume livre',
                            f'{sc.covered} secções avaliadas; {sc.excluded} excluídas; '
                            'As e ancoragens não comprovadas. Não constitui verificação STR definitiva.'))
                    if padreview.B and padreview.L:
                        maxratio=max(x.shear_ratio for x in (padreview.B,padreview.L)
                                     if x.shear_ratio is not None) if any(
                                         x.shear_ratio is not None for x in (padreview.B,padreview.L)) else None
                        checks.append(ExtendedCheck('EC2 STR — MEF 3D',
                            f'Sapata {name} — triagem de esforço transverso ShellMITC4',label,
                            maxratio,None,None,'VERIFICAR','V_Gauss / VRd,c',
                            'NP EN 1992-1-1 §6.2.2 (6.2.a,b), uso apenas diagnóstico',
                            'Q13/Q23 máximos de pontos Gauss NÃO representam secção crítica. '
                            'As resistente sem ancoragem verificada; requer corte por secção e integração da pressão do solo.'))
                        geo=padreview.punching_geometry
                        checks.append(ExtendedCheck('EC2 STR — MEF 3D',
                            f'Sapata {name} — pré-controlo geométrico do punçoamento',label,
                            min(geo.free_edge_m) if geo else None,
                            None,None,'VERIFICAR','m',
                            'NP EN 1992-1-1 §§6.4.2 e 6.4.4',
                            (geo.status+': '+geo.detail if geo else
                             'Sem geometria de pilar alinhado confirmada; não foi traçado o perímetro. '
                             'Verificação integral de punçoamento pendente.')))
            # EC7: auditoria independente das REAÇÕES de solo efetivas,
            # sem converter contacto elastoplástico em capacidade GEO.
            if mef_3d is not None and mef_3d.executed:
                try:
                    geo_mesh=mesh_elu if kind=='ELU' else build_strap_site_mesh(model,g)
                    geo_review_3d=audit_coupled_geo(
                        geo_mesh,mef_3d,base.soil,combination=combo,kind=kind,
                        da1_mode=base.reaction_table.ec7_mode,
                        contact_mu=(model.mu_edge,model.mu_inner) if
                            model.ssi_engine=='experimental_3d_friction' else None,
                        expected_normal_kN=netV,
                        embedment_m=base.geometry.D,
                        base_inclination_deg=base.geometry.base_inclination_deg,
                        da1_provenance=da1_input_audit)
                except (ValueError,TypeError,ArithmeticError) as exc:
                    geo_review_3d=GeoCoupledAudit('NÃO CALCULADO',
                                f'Auditoria GEO 3D indisponível: {type(exc).__name__}: {exc}')
                checks.append(ExtendedCheck('EC7 — CONJUNTO MEF 3D',
                    'Resultantes de contacto e excentricidade real por sapata',label,
                    geo_review_3d.total_contact_kN,None,None,'VERIFICAR','kN',
                    'NP EN 1997-1:2010 §§6.5.2,6.5.3 e 6.6 / Anexo D',
                    f'{geo_review_3d.status}: {geo_review_3d.detail} '
                    'Não é capacidade GEO, nem verificação de deslizamento.'))
                for item in geo_review_3d.bearing_screens:
                    name='Bordo' if item.pad_index==0 else 'Interior'
                    checks.append(ExtendedCheck('EC7 GEO — TRIAGEM',
                        f'Capacidade {name} {item.condition} H=0 (Anexo D)',label,
                        item.V_contact_kN,item.Rd_H0_kN,item.utilization_H0,
                        'VERIFICAR','kN','NP EN 1997-1:2010 §6.5.2 / Anexo D; DA1 M1/M2 R1',
                        item.status+': '+item.note))
                for item in geo_review_3d.inclined_bearing_screens:
                    name='Bordo' if item.pad_index==0 else 'Interior'
                    checks.append(ExtendedCheck('EC7 GEO — TRIAGEM',
                        f'Capacidade {name} {item.condition}, H individual',label,
                        item.V_contact_kN,item.Rd_inclined_kN,item.utilization_inclined,
                        'VERIFICAR','kN','NP EN 1997-1:2010 Anexo D (D.1/D.2); DA1 M1/M2 R1',
                        item.status+': '+item.note))
                for item in geo_review_3d.pad_sliding_screens:
                    name='Bordo' if item.pad_index==0 else 'Interior'
                    checks.append(ExtendedCheck('EC7 GEO — TRIAGEM',
                        f'Deslizamento {name} {item.condition}, H individual',label,
                        item.H_contact_kN,item.R_no_passive_kN,item.utilization,
                        'VERIFICAR','kN','NP EN 1997-1:2010 §6.5.3; DA1 M1/M2 R1',
                        item.status+': '+item.note))
                for item in geo_review_3d.sliding_screens:
                    checks.append(ExtendedCheck('EC7 GEO — TRIAGEM',
                        f'Deslizamento global {item.condition} sem passivo',label,
                        item.H_contact_kN,item.R_no_passive_kN,item.utilization,
                        'VERIFICAR','kN','NP EN 1997-1:2010 §6.5.3; DA1 M1/M2 R1',
                        item.status+': '+item.note))
                for item in geo_review_3d.sliding_torsion_screens:
                    which=('Conjunto' if item.pad_index is None
                           else ('Bordo' if item.pad_index==0 else 'Interior'))
                    ratios=[r for r in (item.eta_H_lower_bound,item.eta_Mz_lower_bound)
                            if r is not None]
                    checks.append(ExtendedCheck('EC7 GEO — H–Mz NECESSÁRIO',
                        f'{which} — limites H–Mz, {item.condition}',label,
                        max(ratios) if ratios else None,None,None,'VERIFICAR','adim.',
                        'NP EN 1997-1:2010 §6.5.3 (limites de atrito indicativos)',
                        f'{item.status}: H={item.shear_kN:.3f} kN, '
                        f'|Mz|={abs(item.torsion_kNm):.3f} kNm, '
                        f'limites H={item.friction_upper_kN:.3f} kN, '
                        f'Mz={item.torsion_upper_kNm:.3f} kNm. '
                        'Rácios <=1 são necessários, não suficientes. '
                        +('Interação H–Mz [λexterior, λinterior] = '
                          +f'[{item.interaction.lambda_outer:.4f}, {item.interaction.lambda_inner:.4f}]; '
                          +item.interaction.status+'. '
                          if item.interaction is not None and item.interaction.lambda_outer is not None
                             and item.interaction.lambda_inner is not None
                          else 'Interação H–Mz não calculada. ')
                        +item.note))
                if geo_review_3d.sls_exceedances:
                    checks.append(ExtendedCheck('EC7 ELS — CONJUNTO 3D',
                        'Pressão máxima MEF excede critério ELS fornecido',label,
                        max(v.q_max_kPa for v in geo_review_3d.pads),
                        geo_review_3d.q_sls_limit_kPa,None,'NÃO OK','kPa',
                        'Critério de projeto ELS / NP EN 1997-1 §6.6',
                        '; '.join(geo_review_3d.sls_exceedances)+
                        ' Modelo MEF experimental; confirmar parâmetros e critérios.'))
                if geo_review_3d.status=='INCONSISTENTE':
                    checks.append(ExtendedCheck('EC7 — CONJUNTO MEF 3D',
                        'Contactos 3D inconsistentes — cálculo bloqueado',label,
                        None,None,None,'NÃO OK','',
                        'Equilíbrio do modelo numérico',geo_review_3d.detail))
            nres=Redge+Rinner-netV
            mres=Redge*g['c_edge']+Rinner*g['c_inner']-sumM
            if abs(nres)>1e-6 or abs(mres)>1e-6*max(abs(sumM),1):
                raise ExtendedInputError(f'Combinação {case}: não houve fecho de equilíbrio ({nres}, {mres}).')
            # Fecho independente do diagrama ao final da segunda sapata.
            xfinal=g['pad2_right']
            vend=(Redge-w1)+(Rinner-w2)-wb-a1.N-a2.N
            mend=((Redge-w1)*(xfinal-g['c_edge'])+
                  (Rinner-w2)*(xfinal-g['c_inner'])-
                  wb*(xfinal-g['x_beam_mid'])-
                  a1.N*(xfinal-g['x_edge'])-
                  a2.N*(xfinal-g['x_inner'])+m1+m2)
            if abs(vend)>1e-5 or abs(mend)>1e-4:
                raise ExtendedInputError(f'Combinação {case}: diagrama não fecha; V={vend}, M={mend}.')
            out.append(StrapCase(case,kind,combo,Redge,Rinner,q1 if uniform_contact else None,
                                 q2 if uniform_contact else None,mmr,vr,
                                 asflex_bottom,asflex_top,checks,nres,mres,beam,ssi,comparison,mef_3d,
                                 out_plane if has_out_plane else None,contact_audit,spatial_loads,beam_review_3d,
                                 pad_reviews_3d,geo_review_3d))

    if only_case is not None and not out:
        raise ExtendedInputError(f'Combinação inexistente: {only_case[0]}/{only_case[1]}.')
    result=StrapResult(model,out,[
        f'Eixo local longitudinal: azimute {g["azimuth_deg"]:.3f}° desde X global, distância entre nós {g["column_distance"]:.3f} m. B/L são paralelos à viga APENAS nas sapatas em modo local; a orientação original XY mantém dimensões e excentricidades globais.',
        'A posição e orientação das sapatas preservadas não são alteradas pelo modelo da viga; os seus centros podem ficar fora do eixo da viga. Uma análise espacial das ações e ligações é obrigatória.',
        'PRÉ-ANÁLISE: modelo bidimensional sem apoio da viga no solo; pressão uniforme centrada em cada sapata é uma hipótese de rigidez, não uma consequência de compatibilidade calculada.',
        'Quando existe H transversal/torção, apenas se calcula a projeção LONGITUDINAL. As reações q e os resultados 1D não são verificação espacial e permanecem explicitamente pendentes.',
        'Cargas ELU genéricas não substituem combinações DA1 C1/C2 específicas.',
        'Ensaio ELS opcional: molas Winkler independentes SEM TRAÇÃO e sapatas rígidas; a zona comprimida é resolvida iterativamente. Requer ks fornecido e não é cálculo de assentamento EC7 completo.',
        'Validação OpenSeesPy 2D: contacto integral ou parcial com molas unilaterais. Em ELU, MEF 3D é executado apenas nas combinações explicitamente selecionadas. Modos MEF 3D EXPERIMENTAIS: ENT vertical bloqueia Fx/Fy/Mz; ASDimplex com atrito admite a sua montagem APENAS com rigidezes normais e tangenciais, μ e fonte geotécnica documentada, e audita forças/momentos 6D. Nunca constitui aprovação EC2/EC7.',
        'O pré-dimensionamento EC2 da viga apresenta esforços extremos ANALÍTICOS no vão livre, armaduras por face e estribos propostos; NÃO verifica regiões D, ligações, ancoragens, fissuração ou flechas. Mesmo quando se calcula a rigidez elástica ELS com ks fornecido, a verificação de assentamentos permanece pendente. Aplicação em projeto exige validação independente.'
    ],[
        'NP EN 1997-1:2010, §6.5 e §6.6, Anexo D (GEO/ELS)',
        'NP EN 1992-1-1:2010 + A1:2019, §§6.1, 6.2.2, 6.2.3, 9.2.1, 9.2.2 e 9.8 (STR, requisitos condicionados)',
        'JRC (2013), Eurocode 7: Geotechnical Design – Worked Examples, doi:10.2788/3398; https://publications.jrc.ec.europa.eu/repository/handle/JRC85029',
        'ASCE, Farouk & Farouk (2015), Soil, Foundation, and Superstructure Interaction (II): Superstructure and Foundations Tie Beams Analyses; https://doi.org/10.1061/9780784479087.006',
        'Nobili (2013), Superposition Principle for the Tensionless Contact of a Beam Resting on a Winkler or a Pasternak Foundation, Journal of Engineering Mechanics 139(10), doi:10.1061/(ASCE)EM.1943-7889.0000555',
        'OpenSeesPy Documentation, ShellMITC4, ElasticMembranePlateSection, elasticBeamColumn, zeroLength e ENT; https://openseespydoc.readthedocs.io/en/latest/',
        'IIT Gandhinagar (2015), Foundation Concepts and Foundation Alternatives, Strap Combined Footing; https://events.iitgn.ac.in/2015/gise2015/lecture-handouts/Lec8_Foundation%20Concepts%20and%20Foundation%20Alternatives.pdf'
    ])
    result.da1_provenance_audit=da1_input_audit
    if is_limit(base.soil):
        source=((base.soil.sigma_adm_source if is_sls_limit(base.soil) else base.soil.q_rd_source) or '').strip()
        if not source or source.lower().startswith('por definir'):
            result.warnings.append(
                'CRITÉRIO GEOTÉCNICO NÃO DOCUMENTADO: tensão limite sem origem verificável; '
                'a comparação ELS/ELU é CONDICIONADA e NÃO equivale a qualificação integral EC7. '
                'Solicitar estudo geotécnico/declaração técnica aplicável antes de aprovação.')
    return result


def strap_result_to_html(r:StrapResult)->str:
    esc=html.escape
    model=r.model
    rows=''.join('<tr>'+''.join(f'<td>{esc(str(v))}</td>' for v in
        (c.case,c.kind,c.combination,f'{c.R_edge:.3f}',f'{c.R_inner:.3f}',
         f'{fmt(c.q_edge_kpa,3)}',f'{fmt(c.q_inner_kpa,3)}',f'{fmt(c.M_beam_kNm,3)}',f'{fmt(c.V_beam_kN,3)}'))+'</tr>' for c in r.cases)
    checks=''.join('<tr>'+''.join(f'<td>{esc(str(v))}</td>' for v in
       (q.case,q.group,q.name,q.status,'—' if q.value is None else f'{q.value:.3f}',q.unit,q.reference,q.note))+'</tr>'
       for c in r.cases for q in c.checks)
    doc='''<!doctype html><html lang="pt"><head><meta charset="utf-8"><title>FootingsEC7 - Relatorio preliminar</title>
        <style>body{font:13px 'Courier New',monospace;max-width:1200px;margin:auto;padding:32px;color:#162c3b}
        h1,h2{color:#123c5a}table{border-collapse:collapse;width:100%;margin:14px 0 24px}
        td,th{border:1px solid #c5d2dd;padding:7px;vertical-align:top}th{background:#e6eef4}
        .warning{border-left:4px solid #ad5419;background:#fff8ee;padding:14px}</style></head><body>'''
    doc+=f'<h1>{esc(model.name)} — Viga de equilíbrio</h1><p><b>FootingsEC7 {VERSION}</b> · {esc(datetime.now().isoformat(timespec="minutes"))}</p>'
    doc+=f'<p>Nó de bordo: {esc(model.node_edge)} · nó interior: {esc(model.node_inner)} · '
    doc+=f'Sapata de bordo {model.B_edge:.3f} × {model.L_edge:.3f} × {model.h_edge:.3f} m · '
    doc+=f'Sapata interior {model.B_inner:.3f} × {model.L_inner:.3f} × {model.h_inner:.3f} m · '
    doc+=f'Viga {model.beam_b:.3f} × {model.beam_h:.3f} m · pilares (s/t) {model.column_edge_bx:.2f} × {(model.column_edge_ly or model.column_edge_bx):.2f} / {model.column_inner_bx:.2f} × {(model.column_inner_ly or model.column_inner_bx):.2f} m</p>'
    diag=r.assembly_diagnostic
    doc+='<h2>Estado do conjunto de fundações</h2>'
    doc+=('<p><b>ESTADO GLOBAL: '+esc(diag['status'])+'</b>. Os cálculos autónomos das sapatas '
          'utilizam reações ORIGINAIS e não devem ser interpretados como as verificações das '
          'sapatas incorporadas neste conjunto; a viga REDISTRIBUI as reações.</p>')
    doc+='<table><tr><th>Componente</th><th>Diagnóstico</th></tr>'
    for title,key in [('Sapata de bordo','foundation_edge'),('Viga de equilíbrio','beam'),
                      ('Sapata interior','foundation_inner'),('Geotecnia do conjunto','geotechnical')]:
        doc+='<tr><td>'+title+'</td><td>'+esc(diag[key])+'</td></tr>'
    doc+='</table>'
    gate=r.release_audit
    doc+='<h2>Auditoria de prontidão para projeto — sem certificação normativa</h2>'
    doc+='<p><b>'+esc(gate.status)+'</b> · '+esc(gate.scope)+'. '          'CONSISTENTE significa apenas coerência numérica dos campos auditados.</p>'
    doc+='<table><tr><th>Área</th><th>Combinação</th><th>Estado</th><th>Evidência</th><th>Ação necessária</th></tr>'
    for e in gate.evidence:
        doc+='<tr>'+''.join('<td>'+esc(str(v))+'</td>' for v in             (e.area,e.case,e.status,e.evidence,e.next_step))+'</tr>'
    doc+='</table>'
    if diag['failures']:
        doc+='<p><b>Falhas detectadas (primeiras cinco):</b> '+esc('; '.join(
            f'{a}/{b}: {c}' for a,b,c in diag['failures'][:5]))+'</p>'
    doc+='<h2>Orientação geométrica adotada</h2>' 
    for which,title in [('edge','Bordo'),('inner','Interior')]:
        mode=getattr(model,'pad_'+which+'_orientation')
        raw=getattr(model,'pad_'+which+'_original')
        if mode=='original' and raw:
            doc+=f'<p>{title}: planta original XY global, B={float(raw["B"]):.3f} m, L={float(raw["L"]):.3f} m, '+(
                f'eX={float(raw["column_offset_x"]):.3f} m, eY={float(raw["column_offset_y"]):.3f} m; sem rotação automática.</p>')
        else:
            doc+=f'<p>{title}: B/L alinhados ao eixo local da viga (s/t).</p>'
    doc+='<div class="warning"><b>PRÉ-ANÁLISE — NÃO UTILIZAR COMO DIMENSIONAMENTO FINAL.</b><ul>' 
    doc+=''.join('<li>'+esc(w)+'</li>' for w in r.warnings)+'</ul></div>'
    if any(c.out_of_plane for c in r.cases):
        doc+='<h2>Ações espaciais NÃO verificadas</h2><p>O modelo 1D calcula somente o subproblema longitudinal. A pressão q e as resistências das fundações não representam aprovação global. Não omitir estas ações em projeto.</p>'
        doc+='<table><tr><th>Caso</th><th>DA1/ELS</th><th>Ht bordo (kN)</th><th>Ht interior (kN)</th><th>ΣHt (kN)</th><th>Ms+Ht·z (kNm)</th><th>ΣMz (kNm)</th></tr>'
        for cc in r.cases:
            o=cc.out_of_plane
            if o:
                vals=(cc.case,cc.combination,*[f'{o[k]:.3f}' for k in ('Ht_edge_kN','Ht_inner_kN','Ht_total_kN','M_roll_est_kNm','Mz_total_kNm')])
                doc+='<tr>'+''.join('<td>'+esc(str(z))+'</td>' for z in vals)+'</tr>'
        doc+='</table>'
    doc+='<h2>Passaporte vetorial das ações — seis componentes globais</h2>'
    doc+=('<p><b>Auditoria de ações (não análise MEF).</b> Origem: nó do pilar de bordo na cota da base. '
          'Forças em kN; momentos em kNm; Z positivo ascendente e N descendente. '
          'Inclui os pesos próprios atribuídos ao conjunto na combinação correspondente; '
          'não implica resistência horizontal do solo nem verificação EC2/EC7.</p>')
    doc+='<table><tr><th>Caso</th><th>Combinação</th><th>FX</th><th>FY</th><th>FZ</th><th>MX</th><th>MY</th><th>MZ</th></tr>'
    for cc in r.cases:
        w=cc.spatial_loads
        if w is None:continue
        vals=(cc.case,cc.combination,*[f'{v:.3f}' for v in (*w.force_kN,*w.moment_kNm)])
        doc+='<tr>'+''.join('<td>'+esc(str(z))+'</td>' for z in vals)+'</tr>'
    doc+='</table>'
    doc+='<h2>Equilíbrio e envolventes</h2><table><tr><th>Caso</th><th>Tipo</th><th>DA1</th><th>R1 (kN)</th><th>R2 (kN)</th><th>q1 (kPa)</th><th>q2 (kPa)</th><th>Mmax (kNm)</th><th>Vmax (kN)</th></tr>'+rows+'</table>'
    doc+='<h2>Pré-dimensionamento estrutural EC2 da viga — vão livre</h2>'
    doc+='<p>Esforços obtidos por solução analítica das cargas e reações uniformes. '
    doc+='As posições críticas incluem as faces das sapatas e os pontos em que V=0. '
    doc+='Propostas preliminares, sem aprovação final; comparar resistências só em ELU.</p>'
    doc+='<table><tr><th>Caso/DA1</th><th>Vão livre (m)</th><th>M+ (kNm)</th><th>M− (kNm)</th>'
    doc+='<th>As,inf req/prov (mm²)</th><th>As,sup req/prov (mm²)</th><th>Estribos</th><th>VRd,max (kN)</th></tr>'
    for case in r.cases:
        if not case.kind.upper().startswith("ELU"):continue
        b=case.beam_design
        if b is None:continue
        doc+=('<tr><td>'+esc(case.case+' / '+case.combination)+'</td>'
              +f'<td>{b.span.x_right-b.span.x_left:.3f}</td>'
              +f'<td>{b.span.m_max:.3f}</td><td>{b.span.m_min:.3f}</td>'
              +f'<td>{b.bottom.as_required_mm2:.1f}/{b.bottom.as_provided_mm2:.1f} '
              +esc(f'({b.bottom.bars}Ø{b.bottom.diameter_mm})')+'</td>'
              +f'<td>{b.top.as_required_mm2:.1f}/{b.top.as_provided_mm2:.1f} '
              +esc(f'({b.top.bars}Ø{b.top.diameter_mm})')+'</td>'
              +esc(f'{b.shear.legs} ramos Ø{b.shear.diameter_mm}/{b.shear.spacing_mm} mm')+'</td>'
              +f'<td>{b.shear.vrdmax_kN:.2f}</td></tr>')
    doc+='</table>'
    doc+='<h2>Interação solo–viga–sapatas (ELS e ELU MEF selecionados)</h2>'
    if model.ks_edge_kN_m3>0:
        doc+=(f'<p>ks,bordo={model.ks_edge_kN_m3:.1f} kN/m³; '
              f'ks,interior={model.ks_inner_kN_m3:.1f} kN/m³. '
              'O quadro seguinte é EXCLUSIVAMENTE o submodelo 1D Winkler com '
              'sapatas rígidas e viga Euler-Bernoulli entre centros. O módulo ks '
              'NÃO é calculado a partir de σadm.</p>')
        doc+='<table><tr><th>Caso</th><th>s bordo (mm)</th><th>s interior (mm)</th><th>Δs (mm)</th><th>Rot. bordo (mrad)</th><th>Rot. interior (mrad)</th><th>qmin bordo (kPa)</th><th>qmax bordo (kPa)</th><th>qmin interior (kPa)</th><th>qmax interior (kPa)</th><th>Contacto bordo (%)</th><th>Contacto interior (%)</th><th>Iterações</th><th>Erro ΔV / ΔM</th><th>Hipótese válida?</th></tr>'
        for c in r.cases:
            t=c.ssi
            if t is None:continue
            vals=(c.case, f'{t.w_edge_mm:.3f}',f'{t.w_inner_mm:.3f}',
                  f'{t.differential_mm:.3f}',f'{t.rotation_edge_mrad:.3f}',
                  f'{t.rotation_inner_mrad:.3f}',f'{t.q_edge_min_kpa:.2f}',
                  f'{t.q_edge_max_kpa:.2f}',f'{t.q_inner_min_kpa:.2f}',
                  f'{t.q_inner_max_kpa:.2f}',
                  f'{100*t.contact_edge_ratio:.1f}',f'{100*t.contact_inner_ratio:.1f}',
                  str(t.iterations),f'{t.force_error_kN:.2g} / {t.moment_error_kNm:.2g}',
                  'Contacto integral' if t.full_contact else 'Contacto parcial — verificar')
            doc+='<tr>'+''.join('<td>'+esc(str(v))+'</td>' for v in vals)+'</tr>'
        doc+='</table>'
        doc+='<h3>MEF 3D — resultado experimental (se solicitado)</h3>'
        if model.ssi_engine in ('experimental_3d','experimental_3d_friction'):
            if model.ssi_engine=='experimental_3d_friction':
                doc+='<p>Contacto 3D com atrito: ks_bordo/interior = '+esc(f'{model.ks_edge_kN_m3:g}/{model.ks_inner_kN_m3:g}')+' kN/m³; '
                doc+='kt = '+esc(f'{model.kt_edge_kN_m3:g}/{model.kt_inner_kN_m3:g}')+' kN/m³; '
                doc+='μ = '+esc(f'{model.mu_edge:g}/{model.mu_inner:g}')+'; referência: '+esc(model.contact_source)+'.</p>'
            doc+='<p><b>NÃO É DIMENSIONAMENTO FINAL:</b> placa elástica não fendilhada, contacto ENT ou ASDimplex, viga espacial. '
            doc+='Comparação analítica é entre hipóteses distintas. É obrigatória validação independente de malha e referência externa.</p>'
            doc+='<table><tr><th>Caso</th><th>Estado</th><th>Executado</th><th>Malha</th><th>qmax bordo (kPa)</th><th>qmax interior (kPa)</th><th>Contacto bordo (%)</th><th>Contacto interior (%)</th><th>Erro força (kN)</th><th>Erro momento longitudinal (kNm)</th><th>Erro momento transversal (kNm)</th><th>Nota</th></tr>'
            for c in r.cases:
                z=c.opensees_3d
                if z is None:continue
                def _v(v):return '—' if v is None else f'{v:.3g}'
                vals=(c.case,z.status,'Sim' if z.executed else 'Não',
                    f'{z.mesh_nodes} nós / {z.mesh_shells} placas',
                    _v(z.max_pressure_edge_kpa),_v(z.max_pressure_inner_kpa),
                    _v(z.contact_edge_percent),_v(z.contact_inner_percent),
                    _v(z.force_error_kN),_v(z.moment_error_kNm),
                    _v(z.transverse_moment_error_kNm),z.detail)
                doc+='<tr>'+''.join('<td>'+esc(str(v))+'</td>' for v in vals)+'</tr>'
            doc+='</table>'
            if model.ssi_engine=='experimental_3d_friction':
                doc+='<h4>Equilíbrio horizontal e atrito (auditoria ELS numérica)</h4>'
                doc+='<table><tr><th>Caso</th><th>ΣRx [kN]</th><th>ΣRy [kN]</th><th>Fração pico de atrito</th><th>ΔFx/Fy/Fz [kN]</th><th>ΔMx/My/Mz [kNm]</th></tr>'
                for c in r.cases:
                    z=c.opensees_3d
                    if z is None:continue
                    sxy=z.shear_reactions_kN
                    vals=(c.case,
                          '—' if sxy is None else f'{sxy[0]:.4g}',
                          '—' if sxy is None else f'{sxy[1]:.4g}',
                          '—' if z.friction_ratio_peak is None else f'{z.friction_ratio_peak:.4g}',
                          '—' if z.global_force_error_kN is None else ', '.join(f'{v:.4g}' for v in z.global_force_error_kN),
                          '—' if z.global_moment_error_kNm is None else ', '.join(f'{v:.4g}' for v in z.global_moment_error_kNm))
                    doc+='<tr>'+''.join('<td>'+esc(str(v))+'</td>' for v in vals)+'</tr>'
                doc+='</table><p>Estes parâmetros são controlo do modelo MEF e não comprovação de resistência por deslizamento (EC7 GEO).</p>'
            # Forças ELÁSTICAS locais nos dois extremos dos elementos 3D:
            # não são ainda esforços regulamentares para dimensionamento EC2.
            if any(c.opensees_3d and c.opensees_3d.beam_forces_local for c in r.cases):
                doc+='<h4>Esforços locais elásticos da viga — inspecionar sentidos e eixos</h4>'
                doc+='<p>Ordem: Ni, Vyi, Vzi, Ti, Myi, Mzi; Nj, Vyj, Vzj, Tj, Myj, Mzj. '
                doc+='Forças em kN e momentos em kNm; esforços internos de elemento, '
                doc+='não são dimensionamento EC2 nem detalhamento das ligações.</p>'
                doc+='<table><tr><th>Caso</th><th>Elemento</th><th>Extremo</th><th>N (kN)</th><th>Vy (kN)</th><th>Vz (kN)</th><th>T (kNm)</th><th>My (kNm)</th><th>Mz (kNm)</th></tr>'
                for c in r.cases:
                    z=c.opensees_3d
                    if z is None or not z.executed:continue
                    for tag,forces in z.beam_forces_local:
                        for end,k in (('i',0),('j',6)):
                            doc+='<tr>'+''.join('<td>'+esc(str(v))+'</td>' for v in
                                (c.case,tag,end,*(f'{f:.3f}' for f in forces[k:k+6])))+'</tr>'
                doc+='</table>'
        else:
            doc+='<p>Não solicitado.</p>'
        doc+='<h3>Validação cruzada independente com OpenSeesPy</h3>'
        if model.ssi_engine != 'validacao_opensees':
            doc+='<p>Não solicitada: motor analítico unilateral.</p>'
        else:
            doc+='<table><tr><th>Caso</th><th>Estado</th><th>Executou OpenSees?</th><th>Erro máximo</th><th>Diagnóstico</th></tr>'
            for c in r.cases:
                t=c.opensees_comparison
                if t is None:continue
                err='—' if t.relative_error_max is None else f'{t.relative_error_max:.3g}'
                doc+='<tr>'+''.join('<td>'+esc(str(v))+'</td>' for v in (
                    c.case,t.status,'Sim' if t.executed else 'Não',err,t.detail))+'</tr>'
            doc+='</table>'
        doc+='<p><b>Não utilizar como assentamento EC7 definitivo.</b> ' 
        doc+='A pressão é truncada a zero fora da zona comprimida; contacto parcial '
        doc+='não equivale a aprovação ELS. Falta verificação de admissibilidade '
        doc+='do assentamento e da distorção pelo projetista.</p>'
    else:
        doc+='<p>Não calculada: os dois coeficientes ks não foram fornecidos.</p>'
    doc+='<h2>EC7 GEO — triagem de capacidade e deslizamento (ELU 3D)</h2>'
    da1_audit=getattr(r,'da1_provenance_audit',None)
    doc+='<p><b>Origem das combinações DA1:</b> '+esc(da1_audit.status+': '+da1_audit.details if da1_audit is not None else 'Não disponível')+'</p>'
    doc+='<p><b>NÃO É APROVAÇÃO GEO.</b> H–Mz apresenta limites superiores de '
    doc+='resistência obtidos da distribuição nodal de compressão. Os rácios '
    doc+='individuais H/RH e |Mz|/RMz são condições NECESSÁRIAS, NÃO suficientes '
    doc+='para resistência combinada; a pressão MEF não certifica resistência GEO.</p>'
    doc+='<p><b>NÃO É APROVAÇÃO GEO.</b> A capacidade Rd(H=0) é calculada na hipótese otimista '
    doc+='de forças horizontais nulas por sapata, com as dimensões efetivas do contacto MEF. '
    doc+='O rácio desfavorável é um alerta; o favorável não demonstra capacidade final. '
    doc+='O deslizamento GLOBAL é sem resistência passiva e sem interação H–Mz; '
    doc+='depende de parâmetros geotécnicos e de ações DA1 independentes. '
    doc+='As triagens individuais com H utilizam o contacto real ASDimplex, apenas onde disponível; '
    doc+='Não utilizar para fechar §6.5.2/§6.5.3.</p>'
    doc+='<table><tr><th>Caso</th><th>Âmbito</th><th>Condição</th><th>V ou H (kN)</th><th>Rd referência (kN)</th><th>Rácio</th><th>Diagnóstico</th></tr>'
    found_geo=False
    for c in r.cases:
        gr=c.geo_review_3d
        if gr is None:continue
        for item in gr.bearing_screens:
            found_geo=True
            vals=(f'{c.case}/{c.combination}',
                  'Sapata bordo' if item.pad_index==0 else 'Sapata interior',item.condition,
                  f'{item.V_contact_kN:.2f}',
                  f'{item.Rd_H0_kN:.2f}' if item.Rd_H0_kN is not None else '—',
                  f'{item.utilization_H0:.3f}' if item.utilization_H0 is not None else '—',item.status)
            doc+='<tr>'+''.join('<td>'+esc(str(v))+'</td>' for v in vals)+'</tr>'
        for item in gr.inclined_bearing_screens:
            found_geo=True
            vals=(f'{c.case}/{c.combination}',
                  'H individual bordo' if item.pad_index==0 else 'H individual interior',item.condition,
                  f'{item.V_contact_kN:.2f}',
                  f'{item.Rd_inclined_kN:.2f}' if item.Rd_inclined_kN is not None else '—',
                  f'{item.utilization_inclined:.3f}' if item.utilization_inclined is not None else '—',
                  item.status+'; H='+f'{item.horizontal_kN:.2f}'+' kN')
            doc+='<tr>'+''.join('<td>'+esc(str(v))+'</td>' for v in vals)+'</tr>'
        for item in gr.pad_sliding_screens:
            found_geo=True
            vals=(f'{c.case}/{c.combination}',
                  'Deslizamento bordo' if item.pad_index==0 else 'Deslizamento interior',item.condition,
                  f'{item.H_contact_kN:.2f}',
                  f'{item.R_no_passive_kN:.2f}' if item.R_no_passive_kN is not None else '—',
                  f'{item.utilization:.3f}' if item.utilization is not None else '—',item.status)
            doc+='<tr>'+''.join('<td>'+esc(str(v))+'</td>' for v in vals)+'</tr>'
        for item in gr.sliding_screens:
            found_geo=True
            vals=(f'{c.case}/{c.combination}','Deslizamento global',item.condition,
                  f'{item.H_contact_kN:.2f}' if item.H_contact_kN==item.H_contact_kN else '—',
                  f'{item.R_no_passive_kN:.2f}' if item.R_no_passive_kN is not None else '—',
                  f'{item.utilization:.3f}' if item.utilization is not None else '—',item.status)
            doc+='<tr>'+''.join('<td>'+esc(str(v))+'</td>' for v in vals)+'</tr>'
        for item in gr.sliding_torsion_screens:
            found_geo=True
            which=('Conjunto H–Mz' if item.pad_index is None
                   else 'H–Mz bordo' if item.pad_index==0 else 'H–Mz interior')
            h_ratio=(f'{item.eta_H_lower_bound:.3f}' if item.eta_H_lower_bound is not None else '—')
            mz_ratio=(f'{item.eta_Mz_lower_bound:.3f}' if item.eta_Mz_lower_bound is not None else '—')
            vals=(f'{c.case}/{c.combination}',which,item.condition,
                  f'{item.shear_kN:.2f}',f'{item.friction_upper_kN:.2f}',
                  h_ratio,item.status+f'; |Mz|={abs(item.torsion_kNm):.2f} kNm; '
                  f'limite Mz={item.torsion_upper_kNm:.2f} kNm; '
                  f'|Mz|/limite={mz_ratio}. NECESSÁRIO, NÃO SUFICIENTE. '
                  +(f'Interação conjunta λ ∈ [{item.interaction.lambda_outer:.4f}, '
                    f'{item.interaction.lambda_inner:.4f}]; {item.interaction.status}. '
                    if item.interaction is not None and item.interaction.lambda_outer is not None
                       and item.interaction.lambda_inner is not None
                    else 'Interação conjunta NÃO CALCULADA. ')
                  +'Hipótese de atrito nodal, não aprovação EC7.')
            doc+='<tr>'+''.join('<td>'+esc(str(v))+'</td>' for v in vals)+'</tr>'
    if not found_geo:doc+='<tr><td colspan="7">Sem ELU 3D auditado com parâmetros suficientes.</td></tr>'
    doc+='</table>'
    # v1.30: ações nodais recebidas pelas duas sapatas, com controlo dos eixos
    # locais/globais e equilíbrio independente da viga espacial.
    doc+='<h2>Transferência pilar–viga–sapata — auditoria nodal 3D</h2>'
    doc+='<p><b>DIAGNÓSTICO, NÃO VERIFICAÇÃO EC2.</b> ' \
    'Força efetiva no nó da placa = ação do pilar − força resistente nodal da viga. ' \
    'Referencial global XY/Z na superfície média. Não inclui peso distribuído ' \
    'da sapata nesta tabela; este está aplicado aos restantes nós da malha. ' \
    'A ligação real requer verificação de escoras e tirantes, armaduras, ' \
    'ancoragens e difusão de esforços em volume de betão.</p>'
    doc+='<table><tr><th>Caso/Combinação</th><th>Sapata</th><th>Estado</th>' \
    '<th>Fx efet. (kN)</th><th>Fy efet. (kN)</th><th>Fz efet. (kN)</th>' \
    '<th>Mx efet. (kNm)</th><th>My efet. (kNm)</th><th>Mz efet. (kNm)</th>' \
    '<th>ΔF viga (kN)</th><th>ΔM viga (kNm)</th></tr>'
    found=False
    for c in r.cases:
        z=c.opensees_3d
        if z is None or not z.executed:continue
        a=getattr(z,'joint_transfer_audit',None)
        if a is None or not a.joints:
            doc+='<tr>'+''.join('<td>'+esc(str(v))+'</td>' for v in
                (f'{c.case} {c.combination}','—',
                 a.status if a else 'NÃO CALCULADO',*(['—']*8)))+'</tr>'
            found=True
            continue
        f_err=max(abs(q) for q in (a.beam_force_residual_kN or (float('nan'),)))
        m_err=max(abs(q) for q in (a.beam_moment_residual_kNm or (float('nan'),)))
        for j in a.joints:
            vals=(f'{c.case} {c.combination}',
                  'Bordo' if j.pad_index==0 else 'Interior',a.status,
                  *(f'{x:.3f}' for x in j.pad_joint_force_kN+j.pad_joint_moment_kNm),
                  f'{f_err:.2e}',f'{m_err:.2e}')
            doc+='<tr>'+''.join('<td>'+esc(str(v))+'</td>' for v in vals)+'</tr>'
            found=True
    if not found:doc+='<tr><td colspan="11">Sem análise MEF 3D executada para esta fundação.</td></tr>'
    doc+='</table>'
    doc+='<h2>Modelo de escoras e tirantes — adequação de redução 3D/2D</h2>'
    doc+='<p>Triagem dos esforços de cada ligação segundo o eixo real da viga. '
    doc+='Os limiares de 1% (com mínimos de 0,1 kN e 0,1 kNm) são apenas convenções '
    doc+='numéricas de rastreio, NÃO limites EC2. <b>O modelo STM NÃO foi automaticamente '
    doc+='definido nem dimensionado.</b> Topologias explícitas podem ser equilibradas '
    doc+='pelo módulo stm_equilibrium.py (2D) ou stm_spatial.py (3D). '
    doc+='A preparação de forças nodais 6D (`stm_joint_patch.py`) não define '
    doc+='bielas, tirantes, apoios nem resistências dos nós. Exportação JSON '
    doc+='disponível na aba OpenSeesPy 3D para combinação ELU realmente executada.</p>'
    doc+='<table><tr><th>Combinação</th><th>Sapata</th><th>Estado</th>'
    doc+='<th>Força transv. (kN)</th><th>Torção viga (kNm)</th>'
    doc+='<th>Momento vertical (kNm)</th><th>Fora plano — F</th>'
    doc+='<th>Fora plano — M</th></tr>'
    found_stm=False
    for c in r.cases:
        z=c.opensees_3d
        if z is None:continue
        for st in getattr(z,'stm_domain_reviews',()):
            found_stm=True
            vals=(f'{c.case} {c.combination}',
                  'Bordo' if st.pad_index==0 else 'Interior',st.status,
                  f'{st.normal_shear_kN:.3f}',f'{st.beam_torsion_kNm:.3f}',
                  f'{st.out_of_plane_bending_kNm:.3f}',
                  f'{st.outside_force_fraction:.4f}',f'{st.outside_moment_fraction:.4f}')
            doc+='<tr>'+''.join('<td>'+esc(str(v))+'</td>' for v in vals)+'</tr>'
    if not found_stm:doc+='<tr><td colspan="8">Sem triagem STM 3D/2D disponível.</td></tr>'
    doc+='</table>'
    doc+='<h2>Regiões D / extensão reta das armaduras da viga — EC2 §8.4 (diagnóstico)</h2>'
    doc+='<p>Extensão geométrica da posição do pilar até ao limite exterior da sapata, '
    doc+='menos a meia dimensão projetada do pilar e o recobrimento nominal. '
    doc+='Comprimento de referência para varão RETO em tração calculado com tensão fyd, '
    doc+='η1=0,7 e fatores α1..α5=1,0 (EC2 §8.4). '
    doc+='<b>NÃO é verificação de ancoragem nem de escoras e tirantes:</b> faltam '
    doc+='pormenorização real, âncoras/ganchos, compressão dos nós, transmissão '
    doc+='de momentos e modelo volumétrico da região D.</p>'
    doc+='<table><tr><th>Caso</th><th>Sapata</th><th>Estado</th>'
    doc+='<th>Ø viga (mm)</th><th>Prolongamento reto livre (mm)</th>'
    doc+='<th>lb,ref EC2 (mm)</th><th>Disponível/necessário</th>'
    doc+='<th>H longitudinal (kN)</th><th>H transversal (kN)</th></tr>'
    found_d=False
    for c in r.cases:
        z=c.opensees_3d
        if z is None:continue
        for d in getattr(z,'d_region_reviews',()):
            found_d=True
            vals=(f'{c.case} {c.combination}', 'Bordo' if d.pad_index==0 else 'Interior',
                 d.status,
                 f'{d.bar_diameter_mm:.0f}' if d.bar_diameter_mm is not None else '—',
                 f'{d.usable_straight_length_mm:.1f}' if d.usable_straight_length_mm is not None else '—',
                 f'{d.lb_screen_mm:.1f}' if d.lb_screen_mm is not None else '—',
                 f'{d.available_to_required_ratio:.2f}' if d.available_to_required_ratio is not None else '—',
                 f'{d.axial_beam_kN:.2f}' if d.axial_beam_kN is not None else '—',
                 f'{d.shear_transverse_kN:.2f}' if d.shear_transverse_kN is not None else '—')
            doc+='<tr>'+''.join('<td>'+esc(str(x))+'</td>' for x in vals)+'</tr>'
    if not found_d:doc+='<tr><td colspan="9">Sem auditoria geométrica de ligação ELU concluída.</td></tr>'
    doc+='</table>'
    doc+='<h2>Pré-dimensionamento EC2 a partir dos esforços MEF 3D — ELU selecionados</h2>'
    doc+='<p>As solicitações locais da viga podem ser usadas apenas nas combinações ELU '
    doc+='explicitamente pedidas. O módulo propõe armadura simétrica para |My| e estribos '
    doc+='para Vz, mas N–M, Mz/Vy, torção, regiões D e as duas sapatas permanecem pendentes. '
    doc+='Nunca interpretar uma proposta como conformidade EC2 ou EC7.</p>'
    doc+='<table><tr><th>Combinação</th><th>Estado MEF</th><th>Estado EC2</th>'
    doc+='<th>|My| [kNm]</th><th>|Vz| [kN]</th><th>|T| [kNm]</th>'
    doc+='<th>Armadura sup./inf.</th><th>Estribos</th><th>Diagnóstico</th></tr>'
    def _fmt_rebar(face):
        if face is None:return '—'
        return f'{face.bars}Ø{face.diameter_mm} (As={face.as_provided_mm2:.1f} mm²)'
    for c in r.cases:
        review=c.beam_design_3d
        if review is None:continue
        env=review.envelope
        sh=review.shear
        values=(f'{c.case} {c.combination}',
                c.opensees_3d.status if c.opensees_3d else '—',review.status,
                f'{env.bending_y_kNm:.3f}' if env else '—',
                f'{env.shear_z_kN:.3f}' if env else '—',
                f'{env.torsion_kNm:.3f}' if env else '—',
                _fmt_rebar(review.top)+' / '+_fmt_rebar(review.bottom),
                f'2r Ø{sh.diameter_mm}/{sh.spacing_mm} mm' if sh else '—',review.detail)
        doc+='<tr>'+''.join('<td>'+esc(str(x))+'</td>' for x in values)+'</tr>'
    doc+='</table>'
    doc+='<h2>Sapatas — proposta bidirecional EC2 baseada em ShellMITC4 (ELU)</h2>'
    doc+='<p><b>EXCLUSIVAMENTE ELU selecionados e executados.</b> Momentos de placa elástica '
    doc+='avaliados nos pontos de Gauss; a procura inclui |M12| por direção. '
    doc+='Propostas conservadoras simétricas nas duas faces, sem comprovação de punçoamento, '
    doc+='corte, ancoragens, regiões D, dimensionamento GEO e assentamentos ELS. '
    doc+='Os picos dependem da malha; comparar discretizações antes de aceitar valores.</p>'
    doc+='<table><tr><th>Combinação</th><th>Sapata</th><th>Estado</th><th>Direção</th>'
    doc+='<th>|M|+|M12| [kNm/m]</th><th>|V| [kN/m]</th><th>As,min [mm²/m]</th>'
    doc+='<th>As,req [mm²/m]</th><th>Armadura proposta (ambas as faces)</th><th>Placas</th></tr>'
    rows_found=False
    for c in r.cases:
        for review in c.pad_design_3d:
            rows_found=True
            for face in (review.B,review.L) if review.B and review.L else (None,):
                desc=('—' if face is None or face.diameter_mm is None
                      else f'Ø{face.diameter_mm}/{face.spacing_mm:g} mm; As,prov={face.as_provided_mm2_m:.1f} mm²/m')
                vals=(f'{c.case} {c.combination}',
                      'Bordo' if review.pad_index==0 else 'Interior',review.status,
                      face.direction if face else '—',
                      f'{face.m_env_kNm_m:.2f}' if face else '—',
                      f'{face.shear_env_kN_m:.2f}' if face else '—',
                      f'{face.as_min_mm2_m:.1f}' if face else '—',
                      f'{face.as_required_mm2_m:.1f}' if face else '—',desc,str(review.element_count))
                doc+='<tr>'+''.join('<td>'+esc(str(x))+'</td>' for x in vals)+'</tr>'
    if not rows_found:
        doc+='<tr><td colspan="10">Não solicitado ou sem resultados MEF 3D ELU disponíveis.</td></tr>'
    doc+='</table>'
    doc+='<h3>Secções reais das sapatas — equilíbrio de volume livre (NOVO, diagnóstico)</h3>'
    doc+='<p>Forças e momentos resultantes da pressão de contacto nodal e do peso próprio '
    doc+='no balanço além da face do pilar (flexão) ou a uma distância d (corte). '
    doc+='A parcela exterior é integrada em células tributárias. Quando a viga '
    doc+='atravessa a secção, falta a transferência de esforços da própria viga '
    doc+='e a solicitação é EXCLUÍDA da envolvente válida. A área e a força de contacto '
    doc+='na faixa física da viga são apenas indicadores de região D (NÃO são esforços na viga). '
    doc+='<b>Esta auditoria NÃO é VEd/MEd EC2 final nem é verificação de punçoamento.</b></p>'
    doc+='<table><tr><th>Combinação</th><th>Sapata</th><th>Direção</th><th>Lado</th>'
    doc+='<th>Secção</th><th>Folga (m)</th><th>Área exterior (m²)</th>'
    doc+='<th>V exterior (kN)</th><th>|V| / largura (kN/m)</th>'
    doc+='<th>M exterior (kNm)</th><th>|M| / largura (kNm/m)</th>'
    doc+='<th>Faixa viga A (m²)</th><th>Faixa viga V (kN)</th><th>Faixa viga M (kNm)</th>'
    doc+='<th>Estado</th></tr>'
    found=False
    for c in r.cases:
        for pr in c.pad_design_3d:
            data=pr.critical_sections
            if data is None:continue
            for z in data.cuts:
                found=True
                vals=(f'{c.case} {c.combination}', 'Bordo' if pr.pad_index==0 else 'Interior',
                    z.direction,z.side,z.reference,f'{z.cantilever_m:.3f}',
                    f'{z.outboard_area_m2:.3f}',
                    f'{z.net_vertical_kN:.3f}' if z.net_vertical_kN is not None else '—',
                    f'{z.demand_shear_kN_m:.3f}' if z.demand_shear_kN_m is not None else '—',
                    f'{z.moment_kNm:.3f}' if z.moment_kNm is not None else '—',
                    f'{z.demand_moment_kNm_m:.3f}' if z.demand_moment_kNm_m is not None else '—',
                    f'{z.beam_corridor.area_m2:.3f}' if z.beam_corridor else '—',
                    f'{z.beam_corridor.net_force_kN:.3f}' if z.beam_corridor else '—',
                    f'{z.beam_corridor.first_moment_kNm:.3f}' if z.beam_corridor else '—',
                    z.status)
                doc+='<tr>'+''.join('<td>'+esc(str(v))+'</td>' for v in vals)+'</tr>'
    if not found:
        doc+='<tr><td colspan="15">Sem integrações de secções EC2 elegíveis e auditadas.</td></tr>'
    doc+='</table>'
    doc+='<h3>Corte nas secções a d — triagem por equilíbrio, NÃO aprovação EC2</h3>'
    doc+='<p>VEd é a resultante externa no balanço livre, por largura unitária. '
    doc+='VRd,c (§6.2.2) utiliza a armadura preliminar não ancorada. As secções '
    doc+='interferidas pela viga e os bordos são excluídos. Ratios inferiores a 1 '
    doc+='NÃO demonstram segurança; falta punçoamento e transferência local.</p>'
    doc+='<table><tr><th>Combinação</th><th>Sapata</th><th>Direção</th><th>Lado</th>'
    doc+='<th>VEd (kN/m)</th><th>VRd,c (kN/m)</th><th>VEd/VRd,c</th><th>Diagnóstico</th></tr>'
    any_shear=False
    for cc in r.cases:
        for pp in cc.pad_design_3d:
            scr=pp.section_shear
            if scr is None:continue
            for row in scr.rows:
                any_shear=True
                vals=(f'{cc.case} {cc.combination}', 'Bordo' if pp.pad_index==0 else 'Interior',
                      row.direction,row.side,
                      f'{row.v_ed_kN_m:.3f}' if row.v_ed_kN_m is not None else '—',
                      f'{row.v_rdc_kN_m:.3f}' if row.v_rdc_kN_m is not None else '—',
                      f'{row.utilisation:.3f}' if row.utilisation is not None else '—',row.status)
                doc+='<tr>'+''.join('<td>'+esc(str(v))+'</td>' for v in vals)+'</tr>'
    if not any_shear:doc+='<tr><td colspan="8">Sem cortes ELU avaliáveis.</td></tr>'
    doc+='</table>'
    doc+='<h3>Triagem de corte — NÃO constitui verificação EC2 na secção crítica</h3>' 
    doc+='<p>Q13 e Q23 são envolventes nos pontos Gauss; VRd,c é calculado por faixa de 1 m '
    doc+='pela expressão (6.2.a/b) da NP EN 1992-1-1 §6.2.2, com armadura proposta '
    doc+='ainda não ancorada. O quociente não é a utilização regulamentar de corte; '
    doc+='valores acima de 1 sinalizam necessidade de rever o modelo e a secção, '
    doc+='mas valores abaixo de 1 NÃO demonstram conformidade.</p>'
    doc+='<table><tr><th>Combinação</th><th>Sapata</th><th>Direção</th>'
    doc+='<th>d conservador (mm)</th><th>|QGauss|max (kN/m)</th><th>VRd,c indicativo (kN/m)</th>'
    doc+='<th>Q/VRd,c</th><th>Triagem</th></tr>'
    found=False
    for c in r.cases:
        for pr in c.pad_design_3d:
            for face in (pr.B,pr.L):
                if face is None: continue
                found=True
                vals=(f'{c.case} {c.combination}', 'Bordo' if pr.pad_index==0 else 'Interior',
                      face.direction,
                      f'{face.effective_depth_mm:.1f}' if face.effective_depth_mm is not None else '—',
                      f'{face.shear_env_kN_m:.2f}',
                      f'{face.shear_vrdc_kN_m:.2f}' if face.shear_vrdc_kN_m is not None else '—',
                      f'{face.shear_ratio:.3f}' if face.shear_ratio is not None else '—',
                      face.shear_screen)
                doc+='<tr>'+''.join('<td>'+esc(str(v))+'</td>' for v in vals)+'</tr>'
    if not found:
        doc+='<tr><td colspan="8">Sem resultados ELU MEF elegíveis.</td></tr>'
    doc+='</table>'
    doc+='<h3>Pré-controlo geométrico de punçoamento — perímetros NÃO calculados</h3>'
    doc+='<p>Afastamentos das faces do pilar aos bordos livres, nos eixos da sapata. '
    doc+='Comparação geométrica com 2d NÃO calcula a resistência ao punçoamento. '
    doc+='Faltam beta, VEd com dedução justificada do solo, perímetros completos e '
    doc+='efeitos da ligação da viga.</p>'
    doc+='<table><tr><th>Combinação</th><th>Sapata</th><th>Bordo mínimo (m)</th>'
    doc+='<th>2d (m)</th><th>Diagnóstico</th></tr>'
    found=False
    for c in r.cases:
        for pr in c.pad_design_3d:
            geom=pr.punching_geometry
            if geom is None:continue
            found=True
            vals=(f'{c.case} {c.combination}','Bordo' if pr.pad_index==0 else 'Interior',
                  f'{min(geom.free_edge_m):.3f}',f'{geom.two_d_m:.3f}',geom.status)
            doc+='<tr>'+''.join('<td>'+esc(str(v))+'</td>' for v in vals)+'</tr>'
    if not found:doc+='<tr><td colspan="5">Sem geometria de pilar verificada.</td></tr>'
    doc+='</table>'
    doc+='<h2>Verificações</h2><table><tr><th>Caso</th><th>Grupo</th><th>Verificação</th><th>Estado</th><th>Valor</th><th>Unidade</th><th>Referência</th><th>Nota</th></tr>'+checks+'</table>'
    doc+='<h2>Bibliografia</h2><ol>'+''.join('<li>'+esc(ref)+'</li>' for ref in r.references)+'</ol>'+__import__('footingsec7.report_geometry',fromlist=['footer_html']).footer_html(r)+'</body></html>'
    return doc


def run_strap_self_tests():
    p=ProjectData()
    p.node_coordinates={'100':{'x':0.,'y':0.,'z':0.},'200':{'x':4.,'y':0.,'z':0.}}
    p.reaction_table.rows=[ReactionRow(n,case,FZ=-N) for case in ('101','301')
                           for n,N in (('100',200.),('200',400.))]
    p.reaction_table.sls_cases='301'
    p.soil.geotechnical_input_mode='sigma_adm';p.soil.sigma_adm_kpa=350.
    model=StrapModel('VE_TEST','100','200')
    result=calculate_strap(model,p)
    assert len(result.cases)==3 and result.status in ('NÃO OK','VERIFICAR')
    assert all(abs(c.closure_N_kN)<1e-6 and abs(c.closure_M_kNm)<1e-6 for c in result.cases)
    assert all(c.M_beam_kNm>0 and c.V_beam_kN>0 for c in result.cases)
    assert 'PRÉ-ANÁLISE' in strap_result_to_html(result)
    # Momento de 50 kNm aumenta R2 em aproximadamente 50/a.
    for row in p.reaction_table.rows:
        if row.node=='100':row.MY=-50.0
    ref=calculate_strap(model,p)
    delta=ref.cases[0].R_inner-result.cases[0].R_inner
    g=_strap_reactions_geometry(model,p.node_coordinates)
    assert abs(delta-50./g['center_distance'])<1.e-7
    # Rotação em planta de 90 graus: rotação conjunta da carga de momento
    # físico (My sobre eixo transversal) deve conservar respostas.
    for row in p.reaction_table.rows:
        if row.node=='100':
            row.MX=50.0;row.MY=0.0
    p.node_coordinates['200']['x']=0.
    p.node_coordinates['200']['y']=4.
    vertical=calculate_strap(model,p)
    assert len(vertical.cases)==len(ref.cases)
    for a,b in zip(ref.cases,vertical.cases):
        assert abs(a.R_edge-b.R_edge)<1e-7 and abs(a.M_beam_kNm-b.M_beam_kNm)<1e-7
    p.node_coordinates['200']['x']=4/math.sqrt(2)
    p.node_coordinates['200']['y']=4/math.sqrt(2)
    for row in p.reaction_table.rows:
        if row.node=='100':
            row.MX=50/math.sqrt(2);row.MY=-50/math.sqrt(2)
    oblique=calculate_strap(model,p)
    for a,b in zip(ref.cases,oblique.cases):
        assert abs(a.R_edge-b.R_edge)<1e-7 and abs(a.M_beam_kNm-b.M_beam_kNm)<1e-7
    # Ação transversal real deve ser assinalada como PENDENTE,
    # mesmo em eixos oblíquos. O submodelo longitudinal permanece calculável.
    for row in p.reaction_table.rows:
        if row.node=='100': row.FX=4.
    transversal=calculate_strap(model,p)
    assert transversal.status=='VERIFICAR'
    assert any(c.out_of_plane for c in transversal.cases)
    assert any(q.group=='MODELO ESPACIAL' and q.status=='VERIFICAR'
               for c in transversal.cases for q in c.checks)
    for row in p.reaction_table.rows:
        if row.node=='100': row.FX=0.
    p.soil.water_table_depth=0.4
    try:calculate_strap(model,p)
    except ExtendedInputError:pass
    else:raise AssertionError('Pressão hidrostática não tratada não foi bloqueada')
    project=ProjectData()
    project.foundation_registry=[{'name':'VE_TEST','kind':'strap','nodes':['100','200'],'strap':model.to_dict()}]
    assert ProjectData.from_dict(project.to_dict()).foundation_registry[0]['strap']['name']=='VE_TEST'

