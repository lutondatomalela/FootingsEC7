"""FootingsEC7: módulo calc (v1.14.0)."""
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
from .soil_limit import is_limit, is_analytical, is_sls_limit, is_uls_limit, validate_limit, qrd_comparison, is_estimated_elu, estimated_elu_comparison, estimated_elu_note

from .data import ActionSet, CalculationError, CalculationResult, Check, ContactResult, EPS, Geometry, LONGITUDINAL_BAR_DIAMETERS_MM, Materials, ProjectData, ReactionRow, ReactionTableConfig, Reinforcement, STANDARD_REBAR_SPACINGS_MM, Soil, SoilLayer, TRANSVERSE_BAR_DIAMETERS_MM
from .inputs import _clip_polygon_halfplane, _rect_gauss_grid, _validate_positive, parse_case_spec, reaction_to_action, selected_reaction_rows
from .foundation import _column_faces, _horizontal_components_short_long, column_edge_distances, concrete_properties, punching_vrdmax, punching_u0, dead_factor_for_combination, effective_dimensions, effective_gamma_below_base, effective_overburden, foundation_distributed_load, shear_resistance_vrdc, total_overburden
from .reports import _unique_result_key
from .action_reference import base_moments, reference_height

@lru_cache(maxsize=24)
def _gauss_tensor_rule(order: int) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Regra tensorial normalizada de Gauss-Legendre, calculada uma única vez por ordem."""
    nodes, weights = np.polynomial.legendre.leggauss(int(order))
    xn, yn = np.meshgrid(nodes, nodes, indexing="xy")
    wn = np.outer(weights, weights)
    xn.setflags(write=False); yn.setflags(write=False); wn.setflags(write=False)
    return xn, yn, wn


def _fixed_rect_integral(func: Callable[[np.ndarray, np.ndarray], np.ndarray], xmin: float, xmax: float, ymin: float, ymax: float, order: int) -> float:
    if xmax <= xmin or ymax <= ymin:
        return 0.0
    xn, yn, wn = _gauss_tensor_rule(int(order))
    hx = (xmax - xmin) / 2.0; cx = (xmax + xmin) / 2.0
    hy = (ymax - ymin) / 2.0; cy = (ymax + ymin) / 2.0
    xg = cx + hx * xn
    yg = cy + hy * yn
    return float(np.sum(np.asarray(func(xg, yg), dtype=float) * wn) * hx * hy)


def integrate_rect(
    func: Callable[[np.ndarray, np.ndarray], np.ndarray],
    xmin: float,
    xmax: float,
    ymin: float,
    ymax: float,
    order: int = 16,
    adaptive: bool = True,
) -> float:
    """Integração de Gauss com controlo independente de convergência."""
    if not adaptive:
        return _fixed_rect_integral(func, xmin, xmax, ymin, ymax, order)
    previous = _fixed_rect_integral(func, xmin, xmax, ymin, ymax, max(8, order))
    for current_order in (max(12, order + 6), max(20, order + 14), max(30, order + 24)):
        current = _fixed_rect_integral(func, xmin, xmax, ymin, ymax, current_order)
        if abs(current - previous) <= max(1.0e-7, 2.0e-7 * max(abs(current), 1.0)):
            return current
        previous = current
    return previous



def _polygon_moments(poly: Sequence[Tuple[float, float]]) -> Dict[str, float]:
    """Momentos geométricos exactos de um polígono simples até grau 2."""
    if len(poly) < 3:
        return {k: 0.0 for k in ("A", "Ix", "Iy", "Ixx", "Iyy", "Ixy")}
    A2=Ix6=Iy6=Ixx12=Iyy12=Ixy24=0.0
    for i,(x0,y0) in enumerate(poly):
        x1,y1=poly[(i+1)%len(poly)]; cr=x0*y1-x1*y0
        A2+=cr; Ix6+=(x0+x1)*cr; Iy6+=(y0+y1)*cr
        Ixx12+=(x0*x0+x0*x1+x1*x1)*cr
        Iyy12+=(y0*y0+y0*y1+y1*y1)*cr
        Ixy24+=(2*x0*y0+x0*y1+x1*y0+2*x1*y1)*cr
    sign=1.0 if A2>=0 else -1.0
    return {"A":sign*A2/2,"Ix":sign*Ix6/6,"Iy":sign*Iy6/6,"Ixx":sign*Ixx12/12,"Iyy":sign*Iyy12/12,"Ixy":sign*Ixy24/24}

def _solve_contact_at_order(V: float, Mx: float, My: float, B: float, L: float, order: int = 0, initial: Optional[np.ndarray] = None) -> Tuple[np.ndarray, int, float]:
    rectangle=[(-B/2,-L/2),(B/2,-L/2),(B/2,L/2),(-B/2,L/2)]
    A=B*L
    coeff=np.array(initial if initial is not None else [V/A,12*My/(L*B**3),12*Mx/(B*L**3)],dtype=float)
    scale=np.array([max(V,1.0),max(abs(Mx),V*L,1.0),max(abs(My),V*B,1.0)])
    def residual_jac(cfs:np.ndarray):
        poly=_clip_polygon_halfplane(rectangle,float(cfs[0]),float(cfs[1]),float(cfs[2])); mo=_polygon_moments(poly)
        a,b,c=map(float,cfs)
        calc=np.array([a*mo['A']+b*mo['Ix']+c*mo['Iy'],a*mo['Iy']+b*mo['Ixy']+c*mo['Iyy'],a*mo['Ix']+b*mo['Ixx']+c*mo['Ixy']])
        r=calc-np.array([V,Mx,My])
        j=np.array([[mo['A'],mo['Ix'],mo['Iy']],[mo['Iy'],mo['Ixy'],mo['Iyy']],[mo['Ix'],mo['Ixx'],mo['Ixy']]])
        return r,j
    for it in range(1,101):
        r,j=residual_jac(coeff); norm=float(np.linalg.norm(r/scale))
        if norm<2e-12:return coeff,it,norm
        try:step=np.linalg.solve(j,-r)
        except np.linalg.LinAlgError:step=np.linalg.pinv(j,rcond=1e-13)@(-r)
        accepted=False
        for fac in (1,.5,.25,.125,.0625,.03125,.015625,.0078125):
            trial=coeff+fac*step; rt,_=residual_jac(trial)
            if np.linalg.norm(rt/scale)<norm:coeff=trial;accepted=True;break
        if not accepted:coeff+=.005*step
    r,_=residual_jac(coeff);return coeff,100,float(np.linalg.norm(r/scale))





def actions_at_base(action: ActionSet, geo: Geometry, include_dead_area: bool = True, dead_factor: float = 1.0, include_column_offset: bool = True) -> Dict[str,float]:
    A=geo.B*geo.L
    _,_,w_area=foundation_distributed_load(geo)
    V=action.N+(dead_factor*w_area*A if include_dead_area else 0.0)
    z=reference_height(geo.action_height_above_base)
    offset_mx=action.N*geo.column_offset_y if include_column_offset else 0.0
    offset_my=action.N*geo.column_offset_x if include_column_offset else 0.0
    mx,my=base_moments(action.Mx,action.My,action.Hx,action.Hy,z)
    Mx=mx+offset_mx
    My=my+offset_my
    return {"V":V,"Hx":action.Hx,"Hy":action.Hy,"H":math.hypot(action.Hx,action.Hy),"Mx":Mx,"My":My,"Mz":action.Mz,"z":z}


def _mean_radius_rectangle(B: float,L: float,order:int=32)->float:
    area=B*L
    return _fixed_rect_integral(lambda x,y:np.sqrt(x*x+y*y),-B/2,B/2,-L/2,L/2,order)/area




def rigidity_assessment(geo: Geometry, d_mm: float) -> Dict[str,Any]:
    faces=_column_faces(geo)
    projections={"left":faces["left"]+geo.B/2,"right":geo.B/2-faces["right"],"bottom":faces["bottom"]+geo.L/2,"top":geo.L/2-faces["top"]}
    ratios={k:v/max(d_mm/1000,EPS) for k,v in projections.items()}
    max_side=max(ratios,key=ratios.get)
    return {"projections_m":projections,"a_over_d":ratios,"governing_side":max_side,"max_a_over_d":ratios[max_side],"rigid":ratios[max_side]<=2.0}


def durability_assessment(geo: Geometry,mat:Materials,diameter_mm:float)->Dict[str,float]:
    cminb=diameter_mm
    required=max(cminb,mat.c_min_dur_mm)+mat.delta_c_dev_mm
    provided=geo.c_nom*1000
    return {"c_min_b_mm":cminb,"c_min_dur_mm":mat.c_min_dur_mm,"delta_c_dev_mm":mat.delta_c_dev_mm,"required_cnom_mm":required,"provided_cnom_mm":provided,"utilization":required/provided if provided>EPS else math.inf}


def uplift_check(action:ActionSet,geo:Geometry,soil:Soil)->Dict[str,float]:
    A=geo.B*geo.L
    w_foot,w_fill,_=foundation_distributed_load(geo)
    permanent=A*(w_foot+w_fill)
    hydro=soil.gamma_water*max(0.0,geo.D-soil.water_table_depth)*A
    destabilising=max(0.0,-action.N)+hydro
    stabilising=.9*permanent+max(0.0,action.N)
    util=destabilising/stabilising if stabilising>EPS else (0 if destabilising<=EPS else math.inf)
    return {"destabilising_kN":destabilising,"stabilising_kN":stabilising,"hydrostatic_kN":hydro,"utilization":util,"status":"OK" if util<=1 else "NÃO OK"}


def choose_reinforcement(
    As_required: float,
    max_spacing: float,
    min_clear_spacing: float = 20.0,
    diameters: Sequence[int] = LONGITUDINAL_BAR_DIAMETERS_MM,
    spacings: Sequence[int] = STANDARD_REBAR_SPACINGS_MM,
) -> Tuple[int, int, float]:
    """Seleciona uma solução discreta do catálogo de armaduras longitudinais.

    O catálogo de projeto é deliberadamente fechado para evitar resultados como
    Ø14 ou espaçamentos não utilizados nas peças desenhadas. A solução escolhida
    satisfaz simultaneamente a área necessária, o espaçamento máximo regulamentar
    e o espaçamento livre mínimo.
    """
    candidates=[]
    for dia in diameters:
        area=math.pi*dia**2/4
        for spacing in spacings:
            if spacing>max_spacing+1e-9 or spacing-dia<max(min_clear_spacing,dia):
                continue
            As=area*1000/spacing
            if As+1e-9>=As_required:
                candidates.append((As,dia,spacing))
    if not candidates:
        dia_text=", ".join(f"Ø{d}" for d in diameters)
        spacing_text=", ".join(f"{s/10:g}" for s in spacings)
        raise CalculationError(
            "Sem solução de armadura longitudinal no catálogo adotado "
            f"({dia_text}; espaçamentos {spacing_text} cm) que satisfaça área, "
            "espaçamento máximo e espaçamento livre. Aumentar a espessura ou rever a geometria."
        )
    candidates.sort(key=lambda x:(x[0],x[1],-x[2]))
    As,dia,spacing=candidates[0]
    return dia,spacing,As


def choose_punching_reinforcement(
    Asw_required_mm2_per_perimeter: float,
    perimeter_m: float,
    d_mm: float,
    governing_a_m: float,
) -> Dict[str, Any]:
    """Propõe armadura transversal de punçoamento a partir do catálogo fechado.

    A proposta usa apenas Ø10, Ø12 e Ø16 e espaçamentos nominais de 10, 12,5,
    15, 17,5 ou 20 cm. O espaçamento tangencial é limitado a 1,5d e o radial
    a 0,75d. O resultado continua sujeito à confirmação de uout,ef e à
    pormenorização completa dos perímetros.
    """
    if Asw_required_mm2_per_perimeter <= EPS:
        return {
            "required": False,
            "standard_solution_available": True,
            "diameter_mm": 0,
            "tangential_spacing_mm": 0,
            "actual_tangential_spacing_mm": 0.0,
            "radial_spacing_mm": 0,
            "bars_per_perimeter": 0,
            "number_of_perimeters": 0,
            "Asw_required_mm2_per_perimeter": 0.0,
            "Asw_provided_mm2_per_perimeter": 0.0,
            "utilization": 0.0,
        }

    max_tangential = 1.5*d_mm
    max_radial = 0.75*d_mm
    tangential_options = [s for s in STANDARD_REBAR_SPACINGS_MM if s <= max_tangential + 1e-9]
    radial_options = [s for s in STANDARD_REBAR_SPACINGS_MM if s <= max_radial + 1e-9]
    if not tangential_options or not radial_options or perimeter_m <= EPS:
        return {
            "required": True,
            "standard_solution_available": False,
            "reason": "A altura útil não permite aplicar os espaçamentos normalizados dentro dos limites 1,5d e 0,75d.",
            "Asw_required_mm2_per_perimeter": Asw_required_mm2_per_perimeter,
        }

    candidates=[]
    perimeter_mm=perimeter_m*1000.0
    for dia in TRANSVERSE_BAR_DIAMETERS_MM:
        area=math.pi*dia**2/4
        for spacing in tangential_options:
            bars=max(2,int(math.ceil(perimeter_mm/spacing)))
            actual_spacing=perimeter_mm/bars
            Asw_provided=bars*area
            if Asw_provided+1e-9>=Asw_required_mm2_per_perimeter:
                candidates.append((Asw_provided,dia,spacing,bars,actual_spacing))

    if not candidates:
        strongest_dia=max(TRANSVERSE_BAR_DIAMETERS_MM)
        strongest_spacing=min(tangential_options)
        bars=max(2,int(math.ceil(perimeter_mm/strongest_spacing)))
        actual_spacing=perimeter_mm/bars
        Asw_provided=bars*math.pi*strongest_dia**2/4
        return {
            "required": True,
            "standard_solution_available": False,
            "reason": "Nenhuma disposição do catálogo transversal fornece a área necessária por perímetro.",
            "diameter_mm": strongest_dia,
            "tangential_spacing_mm": strongest_spacing,
            "actual_tangential_spacing_mm": actual_spacing,
            "radial_spacing_mm": max(radial_options),
            "bars_per_perimeter": bars,
            "Asw_required_mm2_per_perimeter": Asw_required_mm2_per_perimeter,
            "Asw_provided_mm2_per_perimeter": Asw_provided,
            "utilization": Asw_required_mm2_per_perimeter/max(Asw_provided,EPS),
        }

    candidates.sort(key=lambda x:(x[0],x[1],-x[2]))
    Asw_provided,dia,spacing,bars,actual_spacing=candidates[0]
    radial_spacing=max(radial_options)
    remaining=max(0.0,2.0*d_mm/1000.0-governing_a_m)
    nper=max(2,int(math.ceil(remaining/(radial_spacing/1000.0)))+1)
    return {
        "required": True,
        "standard_solution_available": True,
        "diameter_mm": dia,
        "tangential_spacing_mm": spacing,
        "actual_tangential_spacing_mm": actual_spacing,
        "radial_spacing_mm": radial_spacing,
        "bars_per_perimeter": bars,
        "number_of_perimeters": nper,
        "Asw_required_mm2_per_perimeter": Asw_required_mm2_per_perimeter,
        "Asw_provided_mm2_per_perimeter": Asw_provided,
        "utilization": Asw_required_mm2_per_perimeter/max(Asw_provided,EPS),
    }


def design_flexural_reinforcement(MEd_kNm_m:float,geo:Geometry,mat:Materials,direction:str,lower_bar_diameter_mm:Optional[float]=None,face:str="bottom")->Reinforcement:
    props=concrete_properties(mat); b=1000.0; M=max(0.0,MEd_kNm_m)*1e6
    fcd,fyd,lam,eta=props["fcd"],props["fyd"],props["lambda"],props["eta"]
    trial=max(float(min(LONGITUDINAL_BAR_DIAMETERS_MM)),geo.nominal_bar_diameter_mm); selected=None
    for _ in range(8):
        if face=="bottom":
            if direction=="x": d=geo.h*1000-geo.c_nom*1000-trial/2
            else: d=geo.h*1000-geo.c_nom*1000-max(float(min(LONGITUDINAL_BAR_DIAMETERS_MM)),lower_bar_diameter_mm or geo.nominal_bar_diameter_mm)-trial/2
        else:
            # camada superior; y fica abaixo de x por convenção de pormenorização
            if direction=="x": d=geo.h*1000-geo.c_nom*1000-trial/2
            else: d=geo.h*1000-geo.c_nom*1000-max(float(min(LONGITUDINAL_BAR_DIAMETERS_MM)),lower_bar_diameter_mm or geo.nominal_bar_diameter_mm)-trial/2
        if d<=0: raise CalculationError("Altura útil não positiva.")
        Acoef=.5*eta*fcd*b*lam**2; Bcoef=-eta*fcd*b*lam*d; disc=Bcoef**2-4*Acoef*M
        if disc<-1e-6: raise CalculationError(f"Flexão {direction}/{face}: secção comprimida insuficiente; aumentar h.")
        x=0 if M<=EPS else (-Bcoef-math.sqrt(max(0,disc)))/(2*Acoef)
        if x>0.45*d: raise CalculationError(f"Flexão {direction}/{face}: x/d={x/d:.3f} excessivo; aumentar h.")
        z=d-.5*lam*x
        As_req=0 if M<=EPS else M/(fyd*z)
        As_min=max(.26*props["fctm"]/mat.fyk,.0013)*b*d
        As_design=max(As_req,As_min)
        As_max=.04*b*geo.h*1000
        if As_design>As_max: raise CalculationError(f"Flexão {direction}/{face}: As excede 4% da secção bruta.")
        max_spacing=min(3*geo.h*1000,400.0)
        min_clear=max(20.0,mat.max_aggregate_mm+5.0)
        dia,spacing,As_prov=choose_reinforcement(As_design,max_spacing,min_clear)
        selected=(dia,spacing,As_prov,d,z,x,As_req,As_min,As_design,max_spacing)
        if abs(dia-trial)<.1: break
        trial=float(dia)
    dia,spacing,As_prov,d,z,x,As_req,As_min,As_design,max_spacing=selected
    return Reinforcement(f"{direction}_{face}",MEd_kNm_m,As_req,As_min,As_design,dia,spacing,As_prov,d,z,x,max_spacing)






def _column_position(geo:Geometry,d:float)->Tuple[str,List[float]]:
    width_y=geo.bx if geo.column_shape=="circular" else geo.ly
    clear=[geo.column_offset_x-geo.bx/2+geo.B/2,geo.B/2-geo.column_offset_x-geo.bx/2,geo.column_offset_y-width_y/2+geo.L/2,geo.L/2-geo.column_offset_y-width_y/2]
    near=[i for i,c in enumerate(clear) if c<2*d-1e-9]
    if not near:return 'interior',clear
    if len(near)==1:return 'edge',clear
    adjacent=any(set((i,j)) in ({0,2},{0,3},{1,2},{1,3}) for i in near for j in near if i<j)
    return ('corner' if adjacent else 'edge'),clear




def _anchorage_lbd_for_stress(phi: float, sigma_sd: float, mat: Materials) -> Tuple[float,float]:
    """Comprimento de amarração de cálculo para varão recto, em boas condições de aderência.

    A função utiliza a tensão efectiva do aço proveniente do modelo específico de sapatas
    (EC2 9.8.2.2) e os requisitos gerais de 8.4. O relatório identifica esta hipótese.
    """
    props=concrete_properties(mat)
    eta1=1.0  # boas condições de aderência; hipótese explícita do modelo actual
    eta2=1.0 if phi<=32 else (132-phi)/100
    fbd=2.25*eta1*eta2*props['fctd']
    lb_rqd=phi*max(0.0,sigma_sd)/(4*fbd) if fbd>EPS else math.inf
    # Sem reduções alpha1..alpha5 enquanto não forem fornecidos dados de gancho/confinamento.
    lbd=max(lb_rqd,0.3*lb_rqd,10*phi,100.0)
    return lbd,fbd


def _net_pressure_rect_resultants(contact: ContactResult, uniform_kpa: float, xa: float, xb: float, ya: float, yb: float) -> Dict[str,float]:
    """Resultante e primeiros momentos da pressão líquida numa sub-área rectangular."""
    if xb<=xa or yb<=ya:
        return {"R":0.0,"Qx":0.0,"Qy":0.0,"A":0.0}
    rect=[(xa,ya),(xb,ya),(xb,yb),(xa,yb)]
    inter=_convex_clip(contact.contact_polygon,rect)
    mo=_polygon_moments(inter)
    R_contact=contact.a*mo['A']+contact.b*mo['Ix']+contact.c*mo['Iy']
    Qx_contact=contact.a*mo['Ix']+contact.b*mo['Ixx']+contact.c*mo['Ixy']
    Qy_contact=contact.a*mo['Iy']+contact.b*mo['Ixy']+contact.c*mo['Iyy']
    A=(xb-xa)*(yb-ya)
    Ix=A*(xa+xb)/2.0
    Iy=A*(ya+yb)/2.0
    return {
        "R":R_contact+uniform_kpa*A,
        "Qx":Qx_contact+uniform_kpa*Ix,
        "Qy":Qy_contact+uniform_kpa*Iy,
        "A":A,
    }


def anchorage_bar_area(rebar,geo,width):
    """Distribuição discreta conservadora; não credita área fora do recobrimento."""
    span=width*1000-2*geo.c_nom*1000-rebar.diameter_mm
    if span<0 or rebar.spacing_mm<=0:raise CalculationError("Não cabe armadura na largura disponível.")
    n=max(1,int(math.floor(span/rebar.spacing_mm+1e-9))+1)
    return n,min(n*math.pi*rebar.diameter_mm**2/4,rebar.As_provided_mm2_per_m*width)


def anchorage_check_ec2_footing(
    contact: ContactResult,
    rebar: Reinforcement,
    geo: Geometry,
    mat: Materials,
    direction: str,
    dead_factor: float = 1.0,
    water_pressure_kpa: float = 0.0,
) -> Dict[str,Any]:
    """Verificação de amarração específica de sapatas segundo EC2 9.8.2.2.

    Para varões rectos é pesquisada a força Fs=R ze/zi ao longo de cada consola.
    A secção mínima x=h/2 é medida a partir do bordo da base, inclusive
    quando se encontra dentro do apoio; a região D permanece a confirmar.
    """
    _,_,dead=foundation_distributed_load(geo)
    uniform=water_pressure_kpa-dead_factor*dead
    faces=_column_faces(geo); xmin,xmax=-geo.B/2,geo.B/2; ymin,ymax=-geo.L/2,geo.L/2
    d=rebar.d_mm/1000.0; zi=.9*d; rows=[]; notes=[]
    sides=('left','right') if direction=='x' else ('bottom','top')
    props=concrete_properties(mat)

    for side in sides:
        if direction=='x':
            edge=xmin if side=='left' else xmax; face=faces[side]; projection=abs(face-edge); width=geo.L; sign=1 if side=='left' else -1
            column_dim=geo.bx; column_center=geo.column_offset_x
        else:
            edge=ymin if side=='bottom' else ymax; face=faces[side]; projection=abs(face-edge); width=geo.B; sign=1 if side=='bottom' else -1
            column_dim=geo.bx if geo.column_shape=="circular" else geo.ly; column_center=geo.column_offset_y

        # x é medido do bordo da sapata, não da face do pilar. Para uma
        # consola curta a secção h/2 pode situar-se dentro do apoio.
        full_length=geo.B if direction=='x' else geo.L
        xmin_code=geo.h/2.0
        if xmin_code>=full_length:
            rows.append({'side':side,'utilization':math.inf,'lbd_mm':math.inf,'available_mm':0.0,
                         'reason':'Domínio de amarração h/2 fora da base; modelo específico não aplicável.'})
            continue
        eval_positions=np.linspace(xmin_code,max(xmin_code,projection),25) if projection>xmin_code else [xmin_code]
        if xmin_code>projection:
            notes.append(f"{side}: secção h/2 dentro do apoio; confirmar região D e ligação local.")

        for xdist in eval_positions:
            section=edge+sign*xdist
            if direction=='x':
                xa,xb=(edge,section) if edge<section else (section,edge)
                res=_net_pressure_rect_resultants(contact,uniform,xa,xb,ymin,ymax)
                R=res['R']; centroid=res['Qx']/R if abs(R)>EPS else section
            else:
                ya,yb=(edge,section) if edge<section else (section,edge)
                res=_net_pressure_rect_resultants(contact,uniform,xmin,xmax,ya,yb)
                R=res['R']; centroid=res['Qy']/R if abs(R)>EPS else section
            # Pressões descendentes líquidas não geram a força de tirante do mecanismo em análise.
            R_signed=R
            R=max(0.0,R)
            ze=max(0.0,sign*(column_center-centroid)-0.15*column_dim)
            Fs=R*ze/max(zi,EPS)
            n_bars, As_total=anchorage_bar_area(rebar,geo,width)
            sigma=Fs*1000/max(As_total,EPS)
            lbd,fbd=_anchorage_lbd_for_stress(rebar.diameter_mm,sigma,mat)
            if Fs<=EPS: lbd=0.0
            available=max(0.0,xdist*1000.0-geo.c_nom*1000.0)
            util=lbd/max(available,EPS) if lbd>EPS else 0.0
            rows.append({'side':side,'x_m':float(xdist),'R_kN':R,'ze_m':ze,'zi_m':zi,'Fs_kN':Fs,
                         'sigma_sd_MPa':sigma,'lbd_mm':lbd,'available_mm':available,'fbd_MPa':fbd,
                         'R_signed_kN':R_signed,'bar_count':n_bars,'As_total_mm2':As_total,
                         'shortfall_mm':max(0.,lbd-available),'end_detail':('Varão reto' if lbd<=available else 'Rever armadura ou estudar dobra/dispositivo de extremidade (8.3, 8.4 e 9.8.2.2); não creditado'),
                         'utilization':util,'steel_utilization':sigma/max(props['fyd'],EPS)})

    if not rows:
        return {'direction':direction,'governing':{},'rows':[],'lbd_mm':math.inf,'available_mm':0.0,'utilization':math.inf,
                'method':'EC2 9.8.2.2','note':'Não foi possível definir uma secção de amarração.'}
    gov=max(rows,key=lambda r:r.get('utilization',math.inf))
    return {
        'direction':direction,'governing':gov,'rows':rows,
        'governing_steel':max(rows,key=lambda r:r.get('steel_utilization',0.0)),
        'lbd_mm':gov.get('lbd_mm',math.inf),'available_mm':gov.get('available_mm',0.0),
        'utilization':gov.get('utilization',math.inf),
        'method':'EC2 9.8.2.2: Fs=R·ze/zi; zi=0,9d; pesquisa a partir de xmin≈h/2 quando geometricamente aplicável; amarração geral segundo 8.4.',
        'note':' '.join(dict.fromkeys(notes)),
        'bond_assumption':'Boas condições de aderência; varões rectos sem redução por confinamento ou dispositivos de extremidade.',
    }


def _effective_stress_at_depth(soil:Soil,z:float)->float:
    zw=soil.water_table_depth
    if z<=max(zw,0): return soil.gamma_unsat*z
    if zw<=0:return (soil.gamma_sat-soil.gamma_water)*z
    return soil.gamma_unsat*zw+(soil.gamma_sat-soil.gamma_water)*(z-zw)






def _common_warnings(p:ProjectData,rebar_x:Reinforcement,rebar_y:Reinforcement)->Tuple[List[str],List[Check],Dict[str,Any]]:
    g,m=p.geometry,p.materials; warnings=[]; checks=[]; rig=rigidity_assessment(g,min(rebar_x.d_mm,rebar_y.d_mm)); dur=durability_assessment(g,m,max(rebar_x.diameter_mm,rebar_y.diameter_mm))
    if not rig['rigid']:warnings.append(f"Critério de sapata rígida não satisfeito: a/d={rig['max_a_over_d']:.2f} em {rig['governing_side']}. Usar laje sobre meio contínuo/MEF para forças internas.")
    checks.append(Check('Modelo estrutural','Rigidez da sapata',rig['max_a_over_d'],2.0,'a/d',rig['max_a_over_d']/2,'OK' if rig['rigid'] else 'VERIFICAR','EC7 6.8; modelo de base rígida'))
    checks.append(Check('EC2 - Durabilidade','Recobrimento nominal',dur['required_cnom_mm'],dur['provided_cnom_mm'],'mm',dur['utilization'],'OK' if dur['utilization']<=1 else 'NÃO OK','EC2 4.4.1'))
    # estratificação por contraste de rigidez
    mods=[l.oedometric_modulus_mpa for l in p.layers if l.oedometric_modulus_mpa>0]
    if any(max(a,b)/min(a,b)>4 for a,b in zip(mods,mods[1:])):warnings.append('Contraste de rigidez entre camadas superior a 4; a capacidade de carga do Anexo D homogéneo pode não representar o mecanismo crítico.')
    return warnings,checks,{'rigidity':rig,'durability':dur}


def _conditions(soil:Soil)->List[str]:return ['drained'] if soil.analysis_mode=='drained' else ['undrained'] if soil.analysis_mode=='undrained' else ['drained','undrained']


def _append_sls_checks(checks:List[Check],warnings:List[str],soil:Soil,label:str,contact:ContactResult,settlement:Dict[str,Any], foundation_depth: float = 0.0)->None:
    # Uma pressão-limite em serviço só é verificada quando foi explicitamente
    # definida pelo projecto/relatório geotécnico; não é tratada como valor EC7 universal.
    if is_sls_limit(soil):
        # qmax já é a pressão total de contacto; a conversão líquida considera
        # a tensão inicial de recobrimento indicada no projeto.
        q0 = soil.sigma0_reference_kpa if soil.sigma_adm_type == "net" else 0.0
        # A pressão do solver é efectiva; para σadm bruta usa-se qtotal=q′+u.
        u_base = max(0.0, foundation_depth - soil.water_table_depth)*soil.gamma_water
        q_check = contact.q_max + u_base - q0
        u = max(0.0, q_check) / soil.sigma_adm_kpa
        sigma_source = bool(soil.sigma_adm_source.strip())
        note=("Comparação com σadm fornecida pelo utilizador. "
              + (f"Pressão líquida: q′max+u−σv0 = {contact.q_max:.2f}+{u_base:.2f}−{q0:.2f} kPa. " if soil.sigma_adm_type=="net" else f"Pressão bruta: q′max+u = {contact.q_max:.2f}+{u_base:.2f} kPa. ")
              + "Não substitui o cálculo de assentamentos nem a caracterização geotécnica.")
        checks.append(Check('Geotecnia por σadm',f'Pressão em serviço — {label}',q_check,soil.sigma_adm_kpa,'kPa',u,'OK' if u<=1 else 'NÃO OK','Critério σadm introduzido',note + (' Origem: '+soil.sigma_adm_source if sigma_source else ' Origem documental não indicada; critério fornecido pelo projetista.')))
    elif is_analytical(soil) and soil.q_sls_limit>0:
        u=contact.q_max/soil.q_sls_limit
        checks.append(Check('EC7 - ELS',f'Pressão máxima — {label}',contact.q_max,soil.q_sls_limit,'kPa',u,'OK' if u<=1 else 'NÃO OK','EC7 6.6','Critério de pressão em serviço definido pelo projecto/geotecnia.'))
    elif is_uls_limit(soil):
        checks.append(Check('EC7 - ELS',f'Pressão máxima — {label}',contact.q_max,0,'kPa',math.inf,'VERIFICAR',
            'EC7 6.6','qRd é resistência ELU e não define limite de pressão ELS.'))
    else:
        checks.append(Check('EC7 - ELS',f'Pressão máxima — {label}',contact.q_max,0,'kPa',0,'INFORMATIVO','EC7 6.6','Sem limite de pressão em serviço explicitamente definido; o valor é apenas reportado.'))

    contact_pct=contact.contact_ratio*100.0
    if soil.min_contact_ratio_sls_pct>0:
        lim=soil.min_contact_ratio_sls_pct
        util=lim/max(contact_pct,EPS)
        checks.append(Check('EC7 - ELS',f'Área em contacto — {label}',contact_pct,lim,'%',util,'OK' if contact_pct+1e-9>=lim else 'NÃO OK','EC7 6.6','Critério mínimo de contacto definido pelo projecto.'))
    else:
        checks.append(Check('EC7 - ELS',f'Área em contacto — {label}',contact_pct,0,'%',0,'INFORMATIVO','EC7 6.6','O EC7 não estabelece, nesta verificação, um requisito geral de 100% de contacto. Avaliar excentricidade, pressões e movimentos.'))

    if is_limit(soil) and not settlement.get('computed'):
        checks.append(Check('EC7 - ELS',f'Assentamentos — {label}',0,0,'mm',math.inf,'VERIFICAR','EC7 6.6.2',"Não avaliável apenas com σadm; necessário estudo geotécnico e parâmetros de deformabilidade."))
    if settlement.get('computed'):
        u=settlement['maximum_mm']/soil.settlement_limit_mm
        checks.append(Check('EC7 - ELS',f'Assentamento máximo — {label}',settlement['maximum_mm'],soil.settlement_limit_mm,'mm',u,'OK' if u<=1 else 'NÃO OK','EC7 6.6.2; Anexo F'))
        ud=settlement['differential_mm']/soil.differential_settlement_limit_mm
        checks.append(Check('EC7 - ELS',f'Assentamento diferencial — {label}',settlement['differential_mm'],soil.differential_settlement_limit_mm,'mm',ud,'OK' if ud<=1 else 'NÃO OK','EC7 6.6.2'))
        ratio=settlement['angular_distortion_ratio']; util=soil.angular_distortion_limit_ratio/max(ratio,EPS) if math.isfinite(ratio) else 0
        checks.append(Check('EC7 - ELS',f'Distorção angular — {label}',0 if not math.isfinite(ratio) else 1/ratio,1/soil.angular_distortion_limit_ratio,'rad',util,'OK' if util<=1 else 'NÃO OK','EC7 6.6.1(9)'))
        if not settlement.get('depth_criterion_reached',True):
            warning=f'{label}: camadas fornecidas não atingem o critério Δσv≤20%σ′v0; aumentar profundidade do perfil de assentamentos.'
            warnings.append(warning)
            checks.append(Check('EC7 - ELS',f'Profundidade de influência — {label}',0,0,'',math.inf,
                                'VERIFICAR','EC7 6.6.2; Anexo F',warning))


def _design_rebars_from_cases(cases,g,m,service=()):
    """Joint catalogue search of ELU bending, ELS, and straight bottom anchorage.
    No hook credit or automatic changes to foundation geometry.
    """
    from .network_rebar_search import candidates
    from .calculation_progress import checkpoint
    from dataclasses import replace
    gov={k:max(cases,key=lambda i:i['moments'][k+'_governing']) for k in ('x','y','x_top','y_top')}
    reb={}; cp=concrete_properties(m)
    profile={}
    for direction in ('x','y'):
        trial=design_flexural_reinforcement(gov[direction]['moments'][direction+'_governing'],g,m,direction)
        rows=[]
        for item in cases:
            checkpoint()
            a=anchorage_check_ec2_footing(item['contact'],trial,g,m,direction,item.get('dead_factor',dead_factor_for_combination(item['comb'])),item.get('water_pressure_kpa',0.))
            rows.extend((v.get('Fs_kN',math.inf)*trial.d_mm,v['available_mm']) for v in a['rows'])
        profile[direction]=np.asarray(rows,dtype=float)
    def options(direction,face,lower=None):
        key=direction+('_top' if face=='top' else ''); moment_key=key+'_governing'
        M=gov[key]['moments'][moment_key]
        qp=max((v['moments'][moment_key] for v in service if v['kind']=='quase permanente' or v.get('manual')),default=0.)
        ms=max((v['moments'][moment_key] for v in service),default=0.)
        out=[]
        for r,detail in candidates(M,qp,ms,g,m,direction,lower):
            r=replace(r,direction=direction+'_'+face)
            u=max(detail['screen_utilization'],detail['cover_utilization'])
            if face=='bottom':
                width=g.L if direction=='x' else g.B
                _,area=anchorage_bar_area(r,g,width)
                data=profile[direction]; sig=data[:,0]*1000/(r.d_mm*max(area,EPS))
                fbd=2.25*cp['fctd']
                lb=np.where(sig>EPS,np.maximum.reduce([r.diameter_mm*sig/(4*fbd),np.full(len(sig),10*r.diameter_mm),np.full(len(sig),100.)]),0.)
                u=max(u,float(np.max(lb/np.maximum(data[:,1],EPS))),float(np.max(sig/cp['fyd'])))
            out.append((r,u))
        return out
    for face in ('bottom','top'):
        if face=='top' and not any(gov[k]['moments'][k+'_governing']>1e-6 or any(v['moments'][k+'_governing']>1e-6 for v in service) for k in ('x_top','y_top')):continue
        xs=options('x',face); ys={}; best=None
        for x,ux in xs:
            if x.diameter_mm not in ys:ys[x.diameter_mm]=options('y',face,x.diameter_mm)
            for y,uy in ys[x.diameter_mm]:
                if g.h*1000-2*(g.c_nom*1000+x.diameter_mm+y.diameter_mm)<max(20.,m.max_aggregate_mm+5.,x.diameter_mm,y.diameter_mm):continue
                u=max(ux,uy); key=(u>1+1e-9,u if u>1+1e-9 else 0.,x.As_provided_mm2_per_m+y.As_provided_mm2_per_m,x.diameter_mm+y.diameter_mm)
                if best is None or key<best[0]:best=(key,x,y)
        if best is None:raise CalculationError('Sem par de armaduras geometricamente admissível no catálogo para '+face+'.')
        _,x,y=best
        reb['x'+('_top' if face=='top' else '')]=x
        reb['y'+('_top' if face=='top' else '')]=y
    return reb,gov


# Solver de contacto consolidado com integração poligonal exacta

def _contact_polygon(B: float, L: float, a: float, b: float, c: float) -> List[Tuple[float, float]]:
    rectangle = [(-B/2.0, -L/2.0), (B/2.0, -L/2.0), (B/2.0, L/2.0), (-B/2.0, L/2.0)]
    return _clip_polygon_halfplane(rectangle, a, b, c)


def _contact_resultants_exact(coeff: np.ndarray, B: float, L: float) -> Tuple[np.ndarray, np.ndarray, List[Tuple[float,float]], Dict[str,float]]:
    a, b, c = map(float, coeff)
    poly = _contact_polygon(B, L, a, b, c)
    mo = _polygon_moments(poly)
    calc = np.array([
        a*mo["A"] + b*mo["Ix"] + c*mo["Iy"],
        a*mo["Iy"] + b*mo["Ixy"] + c*mo["Iyy"],
        a*mo["Ix"] + b*mo["Ixx"] + c*mo["Ixy"],
    ], dtype=float)
    jac = np.array([
        [mo["A"], mo["Ix"], mo["Iy"]],
        [mo["Iy"], mo["Ixy"], mo["Iyy"]],
        [mo["Ix"], mo["Ixx"], mo["Ixy"]],
    ], dtype=float)
    return calc, jac, poly, mo


def _solve_contact_exact(V: float, Mx: float, My: float, B: float, L: float, initial: Optional[np.ndarray] = None) -> Tuple[np.ndarray, int, float]:
    target = np.array([V, Mx, My], dtype=float)
    A = B*L
    coeff = np.array(initial if initial is not None else [V/A, 12.0*My/(L*B**3), 12.0*Mx/(B*L**3)], dtype=float)
    scale = np.array([max(V,1.0), max(abs(Mx),V*L,1.0), max(abs(My),V*B,1.0)], dtype=float)
    best = coeff.copy(); best_norm = math.inf
    for iteration in range(1, 121):
        calc, jac, _, _ = _contact_resultants_exact(coeff, B, L)
        residual = calc-target
        norm = float(np.linalg.norm(residual/scale))
        if norm < best_norm:
            best, best_norm = coeff.copy(), norm
        if norm <= 2.0e-12:
            return coeff, iteration, norm
        if np.linalg.matrix_rank(jac, tol=1.0e-14) < 3:
            step = np.linalg.pinv(jac, rcond=1.0e-13) @ (-residual)
        else:
            step = np.linalg.solve(jac, -residual)
        accepted = False
        for factor in (1.0, .5, .25, .125, .0625, .03125, .015625, .0078125, .00390625):
            trial = coeff + factor*step
            calc_t, _, poly_t, _ = _contact_resultants_exact(trial, B, L)
            if len(poly_t) < 3:
                continue
            norm_t = float(np.linalg.norm((calc_t-target)/scale))
            if norm_t < norm*(1.0-1.0e-5) or norm_t < 2.0e-12:
                coeff = trial; accepted = True; break
        if not accepted:
            coeff = coeff + 0.001*step
    return best, 120, best_norm


def solve_no_tension_contact(V: float, Mx: float, My: float, B: float, L: float, order: int = 24) -> ContactResult:
    """Distribuição linear numa base rígida, sem tracções, resolvida por integração poligonal exacta."""
    for name, value in (("V",V),("B",B),("L",L)):
        _validate_positive(name,value)
    if not all(math.isfinite(v) for v in (Mx,My)):
        raise CalculationError("Momentos de cálculo não finitos.")
    if abs(Mx) >= V*L/2.0-1.0e-12 or abs(My) >= V*B/2.0-1.0e-12:
        raise CalculationError("A resultante vertical encontra-se fora da base; não existe equilíbrio apenas por contacto de compressão.")
    A=B*L
    analytic=np.array([V/A,12.0*My/(L*B**3),12.0*Mx/(B*L**3)],dtype=float)
    raw_analytic=[analytic[0]+analytic[1]*x+analytic[2]*y for x in (-B/2,B/2) for y in (-L/2,L/2)]
    if min(raw_analytic)>=-max(1.0e-12,V/A*1.0e-12):
        coeff=analytic;iterations=0;solver_norm=0.0
    else:
        coeff,iterations,solver_norm=_solve_contact_exact(V,Mx,My,B,L,analytic)
    calc,_,poly,mo=_contact_resultants_exact(coeff,B,L)
    residual=calc-np.array([V,Mx,My],dtype=float)
    scale=np.array([max(V,1.0),max(abs(Mx),V*L,1.0),max(abs(My),V*B,1.0)])
    rel=float(np.max(np.abs(residual)/scale))
    if rel>2.0e-9:
        raise CalculationError(f"A solução de contacto não satisfaz o equilíbrio (erro relativo {rel:.2e}).")
    a,b,c=map(float,coeff)
    corners_xy={"(-B/2,-L/2)":(-B/2,-L/2),"(+B/2,-L/2)":(B/2,-L/2),"(+B/2,+L/2)":(B/2,L/2),"(-B/2,+L/2)":(-B/2,L/2)}
    raw={k:a+b*x+c*y for k,(x,y) in corners_xy.items()}
    qc={k:max(0.0,float(v)) for k,v in raw.items()}
    full=min(raw.values())>=-max(1.0e-10,V/A*1.0e-10)
    area=float(mo["A"])
    if area<=EPS:
        raise CalculationError("Área comprimida nula ou numericamente degenerada.")
    cx=float(calc[2]/calc[0]);cy=float(calc[1]/calc[0])
    # qmax de uma função afim num polígono ocorre num vértice
    qvertices=[max(0.0,a+b*x+c*y) for x,y in poly]
    qmax=max(qvertices) if qvertices else 0.0
    qmin=min(qvertices) if full and qvertices else 0.0
    return ContactResult(V,Mx,My,a,b,c,qmin,qmax,qc,full,area,area/A,iterations,max(rel,solver_norm),0,float(residual[0]),float(residual[1]),float(residual[2]),cx,cy,list(poly))


# -----------------------------------------------------------------------------
# Motor v1.4 — robustez de equilíbrio, água, DA1, punçoamento e ELS estrutural
# -----------------------------------------------------------------------------


def water_pressure_at_base(geo: Geometry, soil: Soil) -> float:
    """Pressão hidrostática uniforme sob a base [kPa]."""
    head = max(0.0, geo.D - soil.water_table_depth)
    return soil.gamma_water * head


def base_equilibrium(
    action: ActionSet,
    geo: Geometry,
    soil: Soil,
    dead_factor: float = 1.0,
    include_dead_area: bool = True,
    include_column_offset: bool = True,
) -> Dict[str, float]:
    """Equilíbrio na base distinguindo carga estrutural, água e carga efectiva."""
    base = actions_at_base(
        action,
        geo,
        include_dead_area=include_dead_area,
        dead_factor=dead_factor,
        include_column_offset=include_column_offset,
    )
    u = water_pressure_at_base(geo, soil)
    uplift = u * geo.B * geo.L
    veff = base["V"] - uplift
    return {
        **base,
        "V_structural": base["V"],
        "water_pressure_kPa": u,
        "uplift_kN": uplift,
        "V_effective": veff,
    }


def dead_factor_variants(combination: str) -> List[Tuple[str, float]]:
    """Envolve o peso próprio da fundação quando o seu efeito pode mudar de sinal."""
    if combination == "C1":
        return [("G_unf", 1.35), ("G_fav", 1.00)]
    if combination == "C2":
        return [("G_A2", 1.00)]
    return [("G_ELS", 1.00)]


def bearing_resistance_ec7(
    action: ActionSet,
    geo: Geometry,
    soil: Soil,
    combination: str,
    condition: str,
    dead_factor: Optional[float] = None,
    variant: str = "",
) -> Dict[str, Any]:
    if dead_factor is None:
        dead_factor = dead_factor_for_combination(combination)
    eq = base_equilibrium(action, geo, soil, dead_factor=dead_factor)
    if eq["V_effective"] <= EPS:
        raise CalculationError("Sem compressão vertical efectiva na base após a acção da água.")
    eff = effective_dimensions(eq["V_effective"], eq["Mx"], eq["My"], geo.B, geo.L)
    Bp, Lp, Aeff = eff["Bp"], eff["Lp"], eff["Aeff"]
    H = eq["H"]
    H_B, H_L = _horizontal_components_short_long(eq["Hx"], eq["Hy"], eff["swapped"])
    theta = math.atan2(H_B, H_L) if H > EPS else 0.0
    alpha = math.radians(abs(geo.base_inclination_deg))

    if combination == "C1":
        gamma_phi, gamma_c, gamma_cu, gamma_gamma, gamma_Rv = 1.0, 1.0, 1.0, 1.0, 1.0
    elif combination == "C2":
        gamma_phi, gamma_c, gamma_cu, gamma_gamma, gamma_Rv = 1.25, 1.25, 1.40, 1.0, 1.0
    else:
        raise CalculationError("Combinação EC7 desconhecida.")

    q_eff = effective_overburden(soil, geo.D) / gamma_gamma
    q_total = total_overburden(soil, geo.D)
    gamma_eff = effective_gamma_below_base(soil, geo.D, Bp) / gamma_gamma
    result: Dict[str, Any] = {
        "combination": combination,
        "condition": condition,
        "variant": variant,
        "dead_factor": dead_factor,
        "Vd": eq["V_effective"],
        "V_structural": eq["V_structural"],
        "uplift": eq["uplift_kN"],
        "Hd": H,
        **eff,
        "q_eff": q_eff,
        "gamma_eff": gamma_eff,
    }

    if condition == "drained":
        # EC7 Annex D, D.4: N_gamma = 2(Nq-1)tan(phi) requires delta >= phi/2.
        # An optimistic Rd must not be reported as verified for a smoother base.
        if not math.isfinite(soil.interface_delta_ratio) or soil.interface_delta_ratio < 0.5:
            raise CalculationError(
                "EC7 Anexo D, D.4: a expressão de Nγ pressupõe base rugosa "
                "(δ ≥ φ’/2). Para uma interface mais lisa, requer-se um "
                "modelo de capacidade resistente adequado; GEO não verificado."
            )
        phi_d = math.atan(math.tan(math.radians(soil.phi_k_deg)) / gamma_phi)
        c_d = soil.c_k / gamma_c
        if phi_d <= 1e-7:
            raise CalculationError("Para φ'≈0 utilize a verificação não drenada.")
        tan_phi = math.tan(phi_d)
        Nq = math.exp(math.pi * tan_phi) * math.tan(math.pi / 4.0 + phi_d / 2.0) ** 2
        Nc = (Nq - 1.0) / tan_phi
        Ngamma = 2.0 * (Nq - 1.0) * tan_phi
        bq = bgamma = max(0.0, (1.0 - alpha * tan_phi) ** 2)
        bc = bq - (1.0 - bq) / (Nc * tan_phi)
        sq = 1.0 + (Bp / Lp) * math.sin(phi_d)
        sgamma = max(0.0, 1.0 - 0.3 * (Bp / Lp))
        sc = (sq * Nq - 1.0) / (Nq - 1.0)
        denom = eq["V_effective"] + Aeff * c_d / tan_phi
        ratio = H / denom if denom > EPS else math.inf
        mB = (2.0 + Bp / Lp) / (1.0 + Bp / Lp)
        mL = (2.0 + Lp / Bp) / (1.0 + Lp / Bp)
        m = mL * math.cos(theta) ** 2 + mB * math.sin(theta) ** 2
        base_i = max(0.0, 1.0 - ratio)
        iq = base_i**m
        igamma = base_i ** (m + 1.0)
        ic = max(0.0, iq - (1.0 - iq) / (Nc * tan_phi))
        terms = {
            "cohesion": c_d * Nc * bc * sc * ic,
            "surcharge": q_eff * Nq * bq * sq * iq,
            "unit_weight": 0.5 * gamma_eff * Bp * Ngamma * bgamma * sgamma * igamma,
        }
        resistance_pressure = sum(terms.values())
        result.update({
            "phi_d_deg": math.degrees(phi_d), "c_d": c_d,
            "Nq": Nq, "Nc": Nc, "Ngamma": Ngamma,
            "bc": bc, "bq": bq, "bgamma": bgamma,
            "sc": sc, "sq": sq, "sgamma": sgamma,
            "ic": ic, "iq": iq, "igamma": igamma, "m": m,
            "terms": terms,
        })
    elif condition == "undrained":
        cu_d = soil.cu_k / gamma_cu
        bc = max(0.0, 1.0 - 2.0 * alpha / (math.pi + 2.0))
        sc = 1.0 + 0.2 * (Bp / Lp)
        if not math.isfinite(cu_d) or cu_d <= 0 or not math.isfinite(H) or H > Aeff * cu_d:
            raise CalculationError(
                "EC7, Anexo D.3 fora do domínio. Exige cu,d positivo e H ≤ A′ × cu,d. "
                "Capacidade resistente não demonstrada."
            )
        ratio = H / (Aeff * cu_d)
        ic = 0.5 * (1.0 + math.sqrt(max(0.0, 1.0 - ratio)))
        resistance_pressure = (math.pi + 2.0) * cu_d * bc * sc * ic + q_total
        result.update({
            "cu_d": cu_d, "bc": bc, "sc": sc, "ic": ic,
            "terms": {"cu": resistance_pressure - q_total, "surcharge": q_total},
        })
    else:
        raise CalculationError("Condição geotécnica desconhecida.")

    Rd = resistance_pressure * Aeff / gamma_Rv
    utilization = eq["V_effective"] / Rd if Rd > EPS else math.inf
    result.update({
        "resistance_pressure": resistance_pressure,
        "Rd": Rd,
        "utilization": utilization,
        "status": "OK" if utilization <= 1.0 else "NÃO OK",
    })
    return result


def sliding_resistance_ec7(
    action: ActionSet,
    geo: Geometry,
    soil: Soil,
    combination: str,
    condition: str,
) -> Dict[str, Any]:
    if combination not in ("C1","C2") or condition not in ("drained","undrained"):
        raise CalculationError("Combinação ou condição de drenagem EC7 desconhecida.")
    eq = base_equilibrium(action, geo, soil, dead_factor=1.0)
    H = eq["H"]
    if eq["V_effective"] <= EPS:
        return {
            "combination": combination, "condition": condition,
            "Hd": H, "Veff": max(0.0, eq["V_effective"]),
            "uplift": eq["uplift_kN"], "Rd": 0.0, "Rp_d": 0.0,
            "Rtotal": 0.0, "MRd": 0.0, "utilization": math.inf,
            "status": "NÃO OK", "note": "Sem compressão efectiva na interface.",
        }
    eff = effective_dimensions(eq["V_effective"], eq["Mx"], eq["My"], geo.B, geo.L)
    notes: List[str] = []
    if condition == "drained":
        gamma_phi = 1.0 if combination == "C1" else 1.25
        phi_d = math.atan(math.tan(math.radians(soil.phi_k_deg)) / gamma_phi)
        delta_d = min(phi_d, max(0.0, soil.interface_delta_ratio) * phi_d)
        Rd = eq["V_effective"] * math.tan(delta_d)
        detail = {"delta_d_deg": math.degrees(delta_d)}
    else:
        gamma_cu = 1.0 if combination == "C1" else 1.40
        cu_d = soil.cu_k / gamma_cu
        Rd = eff["Aeff"] * cu_d
        if soil.base_air_water_access:
            cap = 0.4 * eq["V_structural"]
            if Rd > cap:
                notes.append("Aplicado Rd≤0,4Vd por acesso possível de ar/água.")
            Rd = min(Rd, cap)
        detail = {"cu_d": cu_d}
    Rp = 0.0
    if soil.include_passive_resistance:
        mobil = max(0.0, min(1.0, soil.passive_mobilisation_factor))
        Rp = mobil * max(0.0, soil.passive_resistance_kN)
        notes.append("Resistência passiva incluída pelo valor explícito do utilizador; confirmar mobilização e permanência do terreno frontal.")
    Rtot = Rd + Rp
    trans_util = H / Rtot if Rtot > EPS else (0.0 if H <= EPS else math.inf)
    rmean = _mean_radius_rectangle(eff["Be_x"], eff["Le_y"])
    MRd = Rd * rmean
    tors_util = abs(action.Mz) / MRd if MRd > EPS else (0.0 if abs(action.Mz) <= EPS else math.inf)
    status = "OK" if trans_util <= 1.0 else "NÃO OK"
    if abs(action.Mz) > 1.0e-9:
        status = "VERIFICAR" if status == "OK" else status
        notes.append("Mz não é encerrado por uma interacção normativa H–Mz; a capacidade torsional apresentada é apenas informativa. Verificar por modelo de interface ou elementos finitos.")
    return {
        "combination": combination, "condition": condition,
        "Hd": H, "Mz_d": action.Mz, "Veff": eq["V_effective"],
        "uplift": eq["uplift_kN"], "Rd": Rd, "Rp_d": Rp,
        "Rtotal": Rtot, "MRd": MRd,
        "transverse_utilization": trans_util,
        "torsional_utilization": tors_util,
        "utilization": trans_util,
        "status": status, "note": " ".join(notes), **detail,
    }


def _convex_clip(subject: Sequence[Tuple[float, float]], clipper: Sequence[Tuple[float, float]]) -> List[Tuple[float, float]]:
    """Intersecção de polígonos convexos CCW por Sutherland–Hodgman."""
    output = list(subject)
    if len(output) < 3 or len(clipper) < 3:
        return []
    def inside(p, a, b):
        return (b[0]-a[0])*(p[1]-a[1]) - (b[1]-a[1])*(p[0]-a[0]) >= -1.0e-12
    def intersection(p, q, a, b):
        rx, ry = q[0]-p[0], q[1]-p[1]
        sx, sy = b[0]-a[0], b[1]-a[1]
        den = rx*sy - ry*sx
        if abs(den) < 1.0e-16:
            return q
        t = ((a[0]-p[0])*sy - (a[1]-p[1])*sx)/den
        return (p[0]+t*rx, p[1]+t*ry)
    for i, a in enumerate(clipper):
        b = clipper[(i+1) % len(clipper)]
        inp = output
        output = []
        if not inp:
            break
        prev = inp[-1]
        for cur in inp:
            ci, pi = inside(cur,a,b), inside(prev,a,b)
            if ci:
                if not pi:
                    output.append(intersection(prev,cur,a,b))
                output.append(cur)
            elif pi:
                output.append(intersection(prev,cur,a,b))
            prev = cur
    return output


def _clip_segment_rect(p0: Tuple[float,float], p1: Tuple[float,float], xmin: float, xmax: float, ymin: float, ymax: float) -> Optional[Tuple[Tuple[float,float],Tuple[float,float]]]:
    x0,y0=p0; x1,y1=p1; dx=x1-x0; dy=y1-y0
    t0,t1=0.0,1.0
    for p,q in ((-dx,x0-xmin),(dx,xmax-x0),(-dy,y0-ymin),(dy,ymax-y0)):
        if abs(p)<1e-16:
            if q<0:return None
        else:
            r=q/p
            if p<0:
                if r>t1:return None
                t0=max(t0,r)
            else:
                if r<t0:return None
                t1=min(t1,r)
    if t1<t0:return None
    return ((x0+t0*dx,y0+t0*dy),(x0+t1*dx,y0+t1*dy))


def _rounded_rect_polygon(x0: float, y0: float, bx: float, ly: float, a: float, n_arc: int = 16) -> List[Tuple[float,float]]:
    if a <= 1.0e-12:
        return [(x0-bx/2,y0-ly/2),(x0+bx/2,y0-ly/2),(x0+bx/2,y0+ly/2),(x0-bx/2,y0+ly/2)]
    pts: List[Tuple[float,float]]=[]
    centers=[(x0+bx/2,y0-ly/2,-math.pi/2,0),(x0+bx/2,y0+ly/2,0,math.pi/2),(x0-bx/2,y0+ly/2,math.pi/2,math.pi),(x0-bx/2,y0-ly/2,math.pi,3*math.pi/2)]
    for cx,cy,t0,t1 in centers:
        for t in np.linspace(t0,t1,n_arc,endpoint=False):
            pts.append((cx+a*math.cos(float(t)),cy+a*math.sin(float(t))))
    return pts


def _circle_polygon(x0: float, y0: float, radius: float, n: int = 160) -> List[Tuple[float,float]]:
    return [(x0+radius*math.cos(2*math.pi*i/n),y0+radius*math.sin(2*math.pi*i/n)) for i in range(n)]


def _control_geometry(geo: Geometry, a: float) -> Dict[str,Any]:
    x0,y0=geo.column_offset_x,geo.column_offset_y
    if geo.column_shape=="circular":
        poly=_circle_polygon(x0,y0,geo.bx/2+a)
    else:
        poly=_rounded_rect_polygon(x0,y0,geo.bx,geo.ly,a)
    base=[(-geo.B/2,-geo.L/2),(geo.B/2,-geo.L/2),(geo.B/2,geo.L/2),(-geo.B/2,geo.L/2)]
    area_poly=_convex_clip(poly,base)
    segments=[]
    for i,p0 in enumerate(poly):
        p1=poly[(i+1)%len(poly)]
        clipped=_clip_segment_rect(p0,p1,-geo.B/2,geo.B/2,-geo.L/2,geo.L/2)
        if clipped:
            q0,q1=clipped
            # A segment coincident with an actual free edge is not resistant.
            on_edge=any(abs(q0[j]-lim)<1e-10 and abs(q1[j]-lim)<1e-10
                        for j,lim in ((0,-geo.B/2),(0,geo.B/2),(1,-geo.L/2),(1,geo.L/2)))
            if not on_edge and math.hypot(q1[0]-q0[0],q1[1]-q0[1])>1e-10:
                segments.append((q0,q1))
    u=sum(math.hypot(p1[0]-p0[0],p1[1]-p0[1]) for p0,p1 in segments)
    ufull=sum(math.hypot(poly[(i+1)%len(poly)][0]-poly[i][0],poly[(i+1)%len(poly)][1]-poly[i][1]) for i in range(len(poly)))
    return {"poly":poly,"area_poly":area_poly,"segments":segments,"u_m":u,"u_full_m":ufull,"clipped":u<ufull*(1-1e-6)}


def _integrate_affine_contact_polygon(contact: ContactResult, poly: Sequence[Tuple[float,float]]) -> Dict[str,float]:
    if len(poly)<3:
        return {"R":0.0,"Mx":0.0,"My":0.0,"A":0.0}
    inter=_convex_clip(poly,contact.contact_polygon)
    mo=_polygon_moments(inter)
    R=contact.a*mo["A"]+contact.b*mo["Ix"]+contact.c*mo["Iy"]
    Mx=contact.a*mo["Iy"]+contact.b*mo["Ixy"]+contact.c*mo["Iyy"]
    My=contact.a*mo["Ix"]+contact.b*mo["Ixx"]+contact.c*mo["Ixy"]
    return {"R":R,"Mx":Mx,"My":My,"A":mo["A"]}


def _line_distribution(segments: Sequence[Tuple[Tuple[float,float],Tuple[float,float]]], d: float, x0: float, y0: float, V: float, Mx: float, My: float) -> Dict[str,float]:
    I0=Ix=Iy=Ixx=Iyy=Ixy=0.0
    endpoints=[]
    for p0,p1 in segments:
        xA,yA=p0[0]-x0,p0[1]-y0; xB,yB=p1[0]-x0,p1[1]-y0
        le=math.hypot(xB-xA,yB-yA)
        I0+=le; Ix+=le*(xA+xB)/2; Iy+=le*(yA+yB)/2
        Ixx+=le*(xA*xA+xA*xB+xB*xB)/3
        Iyy+=le*(yA*yA+yA*yB+yB*yB)/3
        Ixy+=le*(2*xA*yA+xA*yB+xB*yA+2*xB*yB)/6
        endpoints.extend(((xA,yA),(xB,yB)))
    mat=d*np.array([[I0,Ix,Iy],[Iy,Ixy,Iyy],[Ix,Ixx,Ixy]],dtype=float)
    target=np.array([V,Mx,My],dtype=float)
    if I0<=EPS:
        return {"vmax_MPa":math.inf,"beta":math.inf,"u_m":0.0,"rank":0}
    coeff=np.linalg.pinv(mat,rcond=1e-12)@target
    vals=[coeff[0]+coeff[1]*x+coeff[2]*y for x,y in endpoints]
    vmax=max(abs(float(v)) for v in vals)/1000 if vals else math.inf
    vavg=abs(V)/(I0*d)/1000 if I0*d>EPS else math.inf
    beta=vmax/vavg if vavg>EPS else 1.0
    residual=mat@coeff-target
    rel=float(np.linalg.norm(residual/np.array([max(abs(V),1),max(abs(Mx),1),max(abs(My),1)])))
    return {"vmax_MPa":vmax,"beta":beta,"u_m":I0,"rank":int(np.linalg.matrix_rank(mat)),"residual":rel,"coeff":coeff.tolist()}


def punching_check(
    contact: ContactResult,
    action: ActionSet,
    geo: Geometry,
    mat: Materials,
    rebar_x: Reinforcement,
    rebar_y: Reinforcement,
    dead_factor: float = 1.0,
    water_pressure_kpa: float = 0.0,
) -> Dict[str,Any]:
    props=concrete_properties(mat)
    dmm=.5*(rebar_x.d_mm+rebar_y.d_mm); d=dmm/1000
    _,_,dead=foundation_distributed_load(geo); dead*=dead_factor
    uniform=water_pressure_kpa-dead
    x0,y0=geo.column_offset_x,geo.column_offset_y
    rho_x=min(.02,rebar_x.As_provided_mm2_per_m/(1000*rebar_x.d_mm))
    rho_y=min(.02,rebar_y.As_provided_mm2_per_m/(1000*rebar_y.d_mm))
    rho=min(.02,math.sqrt(rho_x*rho_y))
    kfac=min(2.0,1+math.sqrt(200/dmm)); CRdc=.18/mat.gamma_c
    vmin=.035*kfac**1.5*math.sqrt(mat.fck)
    base=actions_at_base(action,geo,include_dead_area=False,include_column_offset=False)

    def reaction_inside(area_poly):
        mo=_polygon_moments(area_poly)
        eff=_integrate_affine_contact_polygon(contact,area_poly)
        R=eff["R"]+uniform*mo["A"]
        Mx=eff["Mx"]+uniform*mo["Iy"]-R*y0
        My=eff["My"]+uniform*mo["Ix"]-R*x0
        return R,Mx,My

    perimeters=[]
    discarded_perimeters=[]
    for a in np.linspace(max(.25*d,.01),2*d,32):
        geom=_control_geometry(geo,float(a))
        # Quando o contorno teórico já se encontra totalmente fora da base,
        # não existe comprimento resistente a verificar nesse afastamento.
        # Esse caso não pode ser convertido artificialmente em vEd = infinito.
        if geom["u_m"] <= max(1.0e-8, 1.0e-7*(geo.B+geo.L)) or not geom["segments"]:
            discarded_perimeters.append({"a_m":float(a),"reason":"contorno sem comprimento resistente dentro da base"})
            continue
        reaction,rxmx,rxmy=reaction_inside(geom["area_poly"])
        Vred=action.N-reaction  # equilíbrio assinado do volume de controlo
        Mxred=base["Mx"]-rxmx; Myred=base["My"]-rxmy
        dist=_line_distribution(geom["segments"],d,x0,y0,Vred,Mxred,Myred)
        vEd=dist["vmax_MPa"]
        factor=2*d/max(float(a),EPS)
        vRd=max(CRdc*kfac*(100*rho*mat.fck)**(1/3),vmin)*factor
        rank=dist.get("rank",0); residual=dist.get("residual",math.inf)
        valid_distribution=(math.isfinite(vEd) and rank>=3 and residual<=1.0e-6)
        perimeters.append({
            "a_m":float(a),"u_m":geom["u_m"],"Vred_kN":Vred,
            "Mx_red_kNm":Mxred,"My_red_kNm":Myred,"beta":dist["beta"],
            "vEd_MPa":vEd,"vRd_MPa":vRd,
            "utilization":vEd/max(vRd,EPS) if valid_distribution else math.inf,
            "clipped":geom["clipped"],"reverse_shear":Vred < -EPS,"Rsoil_net_kN":reaction,"distribution_rank":rank,
            "distribution_residual":residual,"distribution_valid":valid_distribution,
        })
    if not perimeters:
        raise CalculationError("Não existe perímetro de controlo de punçoamento com comprimento resistente dentro da sapata.")
    governing=max(perimeters,key=lambda r:r["utilization"])

    g0=_control_geometry(geo,0.0)
    # Gross action at the face, no favourable soil deduction in 6.53.
    V0=action.N
    d0=_line_distribution(g0["segments"],d,x0,y0,V0,base["Mx"],base["My"])
    position,gaps=_column_position(geo,d)
    u0=punching_u0(geo.bx,geo.ly,d,gaps,geo.column_shape,g0['u_m'])
    if u0>EPS:
        # Scale the stress diagnostic when EC2 6.53 limits the length further.
        d0['vmax_MPa']=max(d0['vmax_MPa']*g0['u_m']/u0,abs(V0)/(u0*dmm))
    else:
        d0['vmax_MPa']=math.inf
    vRdmax=punching_vrdmax(mat)
    util0=d0["vmax_MPa"]/max(vRdmax,EPS)
    kmax=1.5
    util=governing["utilization"]
    if util0>1.0 or governing["vEd_MPa"]>kmax*governing["vRd_MPa"]:
        status="NÃO OK"
    elif util<=1.0:
        status="OK"
    else:
        status="VERIFICAR"
    # Comprimento requerido do perímetro exterior sem armadura (EC2 6.4.5(4), Eq. 6.54).
    # A expressão devolve directamente metros com V em kN, v em MPa e d em mm.
    uout_eff_required=governing["vEd_MPa"]*governing["u_m"]/max(governing["vRd_MPa"],EPS)  # diagnóstico; não certifica o contorno exterior
    outer_candidates=[r for r in sorted(perimeters,key=lambda r:r["a_m"]) if r["a_m"]>=governing["a_m"]-1e-12 and r["utilization"]<=1.0 and r.get("distribution_valid",True)]
    outer_no_reinf=outer_candidates[0] if outer_candidates else None

    Asw=0.0
    nper=0
    transverse_reinforcement=choose_punching_reinforcement(0.0,governing["u_m"],dmm,governing["a_m"])
    if status=="VERIFICAR":
        fywd=min(props["fyd"],250.0+0.25*dmm)
        sr=.75*dmm
        numerator=(governing["vEd_MPa"]-.75*governing["vRd_MPa"])*governing["u_m"]*1000*dmm
        denominator=1.5*(dmm/sr)*fywd
        Asw=max(0.0,numerator/denominator)
        transverse_reinforcement=choose_punching_reinforcement(Asw,governing["u_m"],dmm,governing["a_m"])
        if transverse_reinforcement.get("standard_solution_available",False):
            # EC2 9.4.3: pelo menos dois perímetros, sr<=0,75d. O último perímetro
            # deve ficar no máximo 1,5d no interior do perímetro que já dispensa armadura.
            sr_m=transverse_reinforcement["radial_spacing_mm"]/1000.0
            first_a=min(0.5*d,sr_m)
            outer_a=(outer_no_reinf["a_m"] if outer_no_reinf else 2.0*d)
            target_last=max(first_a,outer_a-1.5*d)
            nper=max(2,int(math.ceil(max(0.0,target_last-first_a)/max(sr_m,EPS)))+1)
            transverse_reinforcement["number_of_perimeters"]=nper
            transverse_reinforcement["first_perimeter_a_m"]=first_a
            transverse_reinforcement["target_last_perimeter_a_m"]=target_last
            transverse_reinforcement["outer_no_reinforcement_a_m"]=outer_a
        else:
            nper=int(transverse_reinforcement.get("number_of_perimeters",0))
    clipped_any=any(r["clipped"] for r in perimeters)
    warning=""
    if governing.get("clipped"):
        warning=("O perímetro de controlo condicionante é recortado pelos bordos da sapata; "
                 "o cálculo considera apenas o comprimento resistente efetivamente existente.")
    if not governing.get("distribution_valid",True):
        if status!="NÃO OK":status="VERIFICAR"
        warning=(warning+" " if warning else "")+("A distribuição de tensões no perímetro não satisfez o controlo "
                 "de posto e equilíbrio; é necessária verificação independente.")
    # The affine equilibrium distribution is not an automatically validated
    # beta method for eccentric open contours or face contact at a free edge.
    eccentric=abs(geo.column_offset_x)+abs(geo.column_offset_y)+abs(base['Mx'])+abs(base['My'])>1e-8
    face_pending=(d0.get('rank',0)<3 or d0.get('residual',math.inf)>1e-6 or (position!='interior' and eccentric))
    if (face_pending or governing.get('reverse_shear')) and status=='OK':status='VERIFICAR'
    if governing.get("reverse_shear"):warning+=(" " if warning else "")+"Inversão do esforço transverso reduzido: verificar mecanismo e face tracionada."
    if face_pending:warning+=(" " if warning else "")+"Bordo/canto ou distribuição na face não qualificada; verificar beta e armadura de bordo."
    if Asw>EPS and not transverse_reinforcement.get("standard_solution_available",False):
        warning=(warning+" " if warning else "")+str(transverse_reinforcement.get(
            "reason","Não foi encontrada solução de armadura transversal no catálogo adotado."
        ))
    return {
        "status":status,"utilization":max(util,util0),"governing":governing,
        "perimeters":perimeters,"discarded_perimeters":discarded_perimeters,"rho":rho,"d_mm":dmm,
        "vEd0_MPa":d0["vmax_MPa"],"vRdmax_MPa":vRdmax,"utilization_u0":util0,"u0_m":u0,"face_pending":face_pending,
        "Asw_required_mm2_per_perimeter":Asw,
        "recommended_number_of_perimeters":nper,
        "uout_eff_required_m":uout_eff_required,
        "outer_no_reinforcement_perimeter":outer_no_reinf,
        "transverse_reinforcement":transverse_reinforcement,
        "shear_reinforcement_possible":status=="VERIFICAR" and bool(transverse_reinforcement.get("standard_solution_available",False)),
        "position":position,"warning":warning,
        "method":"Distribuição afim de tensões tangenciais no contorno, equilibrando V, Mx e My; contornos circulares/rectangulares e bordos livres tratados geometricamente.",
    }


def _positive_affine_moments_1d(p0: float, slope: float, lo: float, hi: float) -> Tuple[float,float,float]:
    """Integra exactamente max(0, p0+slope*t) vezes 1, t e t² em [lo, hi]."""
    if hi <= lo:
        return 0.0,0.0,0.0
    a,b=float(lo),float(hi)
    if abs(slope) <= 1.0e-14:
        if p0 <= 0.0:
            return 0.0,0.0,0.0
    else:
        root=-p0/slope
        if slope > 0.0:
            a=max(a,root)
        else:
            b=min(b,root)
        if b <= a:
            return 0.0,0.0,0.0
    I0=p0*(b-a)+0.5*slope*(b*b-a*a)
    I1=0.5*p0*(b*b-a*a)+(slope/3.0)*(b**3-a**3)
    I2=(p0/3.0)*(b**3-a**3)+0.25*slope*(b**4-a**4)
    return max(0.0,I0),I1,I2


def _net_line_moments(contact: ContactResult, uniform_kpa: float, axis: str, fixed: float, lo: float, hi: float) -> Tuple[float,float,float]:
    """Momentos 0/1/2 da pressão líquida ao longo de uma linha da sapata.

    A parcela de contacto é integrada exactamente considerando a fronteira p=0;
    a parcela uniforme (água - peso próprio distribuído) conserva o sinal físico.
    """
    if axis == "x":
        p0=contact.a+contact.c*fixed; slope=contact.b
    else:
        p0=contact.a+contact.b*fixed; slope=contact.c
    I0,I1,I2=_positive_affine_moments_1d(p0,slope,lo,hi)
    if hi > lo and abs(uniform_kpa)>EPS:
        I0 += uniform_kpa*(hi-lo)
        I1 += 0.5*uniform_kpa*(hi*hi-lo*lo)
        I2 += (uniform_kpa/3.0)*(hi**3-lo**3)
    return I0,I1,I2


def _line_flexural_profiles(contact: ContactResult, geo: Geometry, dead_factor: float, water_pressure_kpa: float, npoints: int) -> Dict[str,Any]:
    """Esforços de flexão por unidade de largura, usando integração 1D exacta."""
    _,_,dead=foundation_distributed_load(geo); uniform=water_pressure_kpa-dead_factor*dead
    f=_column_faces(geo); xmin,xmax=-geo.B/2,geo.B/2; ymin,ymax=-geo.L/2,geo.L/2
    profiles: Dict[str,List[Dict[str,float]]]={}

    ys=np.linspace(ymin,ymax,max(3,int(npoints)))
    xs=np.linspace(xmin,xmax,max(3,int(npoints)))

    def xside(name: str, face: float, left: bool) -> Tuple[float,float]:
        vals=[]
        lo,hi=(xmin,min(face,xmax)) if left else (max(face,xmin),xmax)
        for y in ys:
            I0,I1,_=_net_line_moments(contact,uniform,"x",float(y),lo,hi)
            m=face*I0-I1 if left else I1-face*I0
            vals.append({"coord_m":float(y),"moment_kNm_m":float(m)})
        profiles[name]=vals
        arr=[v["moment_kNm_m"] for v in vals]
        return max(arr,default=0.0),min(arr,default=0.0)

    def yside(name: str, face: float, bottom: bool) -> Tuple[float,float]:
        vals=[]
        lo,hi=(ymin,min(face,ymax)) if bottom else (max(face,ymin),ymax)
        for x in xs:
            I0,I1,_=_net_line_moments(contact,uniform,"y",float(x),lo,hi)
            m=face*I0-I1 if bottom else I1-face*I0
            vals.append({"coord_m":float(x),"moment_kNm_m":float(m)})
        profiles[name]=vals
        arr=[v["moment_kNm_m"] for v in vals]
        return max(arr,default=0.0),min(arr,default=0.0)

    xl=xside("x_left",f["left"],True); xr=xside("x_right",f["right"],False)
    yb=yside("y_bottom",f["bottom"],True); yt=yside("y_top",f["top"],False)
    return {
        "x_left":max(0.0,xl[0]),"x_right":max(0.0,xr[0]),
        "y_bottom":max(0.0,yb[0]),"y_top":max(0.0,yt[0]),
        "x_governing":max(0.0,xl[0],xr[0]),"y_governing":max(0.0,yb[0],yt[0]),
        "x_top_governing":max(0.0,-xl[1],-xr[1]),"y_top_governing":max(0.0,-yb[1],-yt[1]),
        "profiles":profiles,"npoints":int(npoints),"nstrip":int(npoints),
    }


def flexural_moments_from_pressure(contact: ContactResult, geo: Geometry, dead_factor: float = 1.0, water_pressure_kpa: float = 0.0) -> Dict[str,Any]:
    """Calcula máximos locais de flexão com refinamento automático e controlo de convergência."""
    keys=("x_governing","y_governing","x_top_governing","y_top_governing")
    levels=(65,129,257,513)
    previous=None; chosen=None; err=math.inf
    for n in levels:
        current=_line_flexural_profiles(contact,geo,dead_factor,water_pressure_kpa,n)
        if previous is not None:
            err=max(abs(current[k]-previous[k])/max(abs(current[k]),1.0) for k in keys)
            chosen=current
            if err<=0.0025:
                break
        else:
            chosen=current
        previous=current
    chosen["convergence_relative"]=float(err if math.isfinite(err) else 0.0)
    chosen["converged"]=bool(math.isfinite(err) and err<=0.0025)
    chosen["method"]=(
        f"Integração 1D exacta da pressão afim sem tracção, com pesquisa transversal em {chosen['npoints']} pontos; "
        f"erro relativo de refinamento {chosen['convergence_relative']:.2e}."
    )
    return chosen


def _reduced_shear_line(contact: ContactResult, uniform: float, axis: str, fixed: float, face: float, sign: int, d: float, bound_lo: float, bound_hi: float) -> Tuple[float,float]:
    """VEd reduzido e não reduzido por unidade de largura, integrados exactamente."""
    if sign < 0:
        lo,hi=bound_lo,min(face-d,bound_hi)
        if hi<=lo:return 0.0,0.0
        I0,_,_=_net_line_moments(contact,uniform,axis,fixed,lo,hi)
        split=max(lo,min(hi,face-2*d))
        # trecho distante: beta=1
        far=_net_line_moments(contact,uniform,axis,fixed,lo,split)[0] if split>lo else 0.0
        # trecho d..2d: beta=(face-t)/(2d)
        if hi>split:
            J0,J1,_=_net_line_moments(contact,uniform,axis,fixed,split,hi)
            near=(face*J0-J1)/(2*d)
        else: near=0.0
    else:
        lo,hi=max(face+d,bound_lo),bound_hi
        if hi<=lo:return 0.0,0.0
        I0,_,_=_net_line_moments(contact,uniform,axis,fixed,lo,hi)
        split=min(hi,max(lo,face+2*d))
        if split>lo:
            J0,J1,_=_net_line_moments(contact,uniform,axis,fixed,lo,split)
            near=(J1-face*J0)/(2*d)
        else: near=0.0
        far=_net_line_moments(contact,uniform,axis,fixed,split,hi)[0] if hi>split else 0.0
    return abs(far+near),abs(I0)


def _one_way_shear_profile(contact: ContactResult, geo: Geometry, mat: Materials, rebar_x: Reinforcement, rebar_y: Reinforcement, dead_factor: float, water_pressure_kpa: float, npoints: int) -> Dict[str,Any]:
    _,_,dead=foundation_distributed_load(geo); uniform=water_pressure_kpa-dead_factor*dead
    f=_column_faces(geo); xmin,xmax=-geo.B/2,geo.B/2; ymin,ymax=-geo.L/2,geo.L/2
    results: Dict[str,Any]={}

    def check(name: str, axis: str, face: float, sign: int, dmm: float, As: float) -> None:
        d=dmm/1000.0
        coords=np.linspace(ymin,ymax,npoints) if axis=="x" else np.linspace(xmin,xmax,npoints)
        rows=[]
        for coord in coords:
            vr,vu=_reduced_shear_line(contact,uniform,axis,float(coord),face,sign,d,xmin if axis=="x" else ymin,xmax if axis=="x" else ymax)
            rows.append({"coord_m":float(coord),"VEd":float(vr),"VEd_unreduced":float(vu)})
        VRdc,vrdc,rho=shear_resistance_vrdc(As,dmm,mat)
        props=concrete_properties(mat); nu=.6*(1-mat.fck/250.0); Vmax=.5*1000*dmm*nu*props["fcd"]/1000
        for row in rows:
            row["utilization"]=max(row["VEd"]/max(VRdc,EPS),row["VEd_unreduced"]/max(Vmax,EPS))
        gov=max(rows,key=lambda r:r["utilization"])
        max_red=max(rows,key=lambda r:r["VEd"]); max_un=max(rows,key=lambda r:r["VEd_unreduced"])
        results[name]={
            "VEd":max_red["VEd"],"VEd_unreduced":max_un["VEd_unreduced"],
            "VRdc":VRdc,"Vmax":Vmax,"rho":rho,"vrdc":vrdc,
            "utilization":gov["utilization"],"coord_m":gov["coord_m"],"profiles":rows,
            "npoints":npoints,
        }

    check("x_left","x",f["left"],-1,rebar_x.d_mm,rebar_x.As_provided_mm2_per_m)
    check("x_right","x",f["right"],1,rebar_x.d_mm,rebar_x.As_provided_mm2_per_m)
    check("y_bottom","y",f["bottom"],-1,rebar_y.d_mm,rebar_y.As_provided_mm2_per_m)
    check("y_top","y",f["top"],1,rebar_y.d_mm,rebar_y.As_provided_mm2_per_m)
    return results


def one_way_shear_checks(
    contact: ContactResult,
    geo: Geometry,
    mat: Materials,
    rebar_x: Reinforcement,
    rebar_y: Reinforcement,
    dead_factor: float = 1.0,
    water_pressure_kpa: float = 0.0,
) -> Dict[str,Any]:
    """Corte unidireccional local, pesquisado por faixas/linhas transversais e nos quatro lados."""
    levels=(65,129,257,513); previous=None; chosen=None; err=math.inf
    side_names=("x_left","x_right","y_bottom","y_top")
    for n in levels:
        current=_one_way_shear_profile(contact,geo,mat,rebar_x,rebar_y,dead_factor,water_pressure_kpa,n)
        if previous is not None:
            err=max(abs(current[k]["utilization"]-previous[k]["utilization"])/max(abs(current[k]["utilization"]),0.05) for k in side_names)
            chosen=current
            if err<=0.0025:
                break
        else: chosen=current
        previous=current
    for name in side_names:
        chosen[name]["convergence_relative"]=float(err if math.isfinite(err) else 0.0)
        chosen[name]["converged"]=bool(math.isfinite(err) and err<=0.0025)
    chosen["governing"]=max(side_names,key=lambda k:chosen[k]["utilization"])
    chosen["convergence_relative"]=float(err if math.isfinite(err) else 0.0)
    chosen["converged"]=bool(math.isfinite(err) and err<=0.0025)
    chosen["method"]=(f"Integração 1D exacta por linha, pesquisa adaptativa em {chosen[chosen['governing']]['npoints']} pontos; "
                       f"erro relativo de refinamento {chosen['convergence_relative']:.2e}.")
    return chosen


def local_bearing_check(action: ActionSet, geo: Geometry, mat: Materials) -> Dict[str,float]:
    props=concrete_properties(mat)
    if geo.column_shape=="circular":
        r=geo.bx/2
        A0=math.pi*r*r*1e6
        avail=min(geo.B/2-abs(geo.column_offset_x),geo.L/2-abs(geo.column_offset_y))
        scale=max(1.0,avail/max(r,EPS))
    else:
        A0=geo.bx*geo.ly*1e6
        avail_x=geo.B/2-abs(geo.column_offset_x)
        avail_y=geo.L/2-abs(geo.column_offset_y)
        scale=max(1.0,min(2*avail_x/geo.bx,2*avail_y/geo.ly))
    A1=A0*scale**2
    factor=min(3.0,math.sqrt(A1/A0))
    FRdu=A0*props["fcd"]*factor/1000
    return {"A0_mm2":A0,"A1_mm2":A1,"factor":factor,"FRdu_kN":FRdu,"utilization":action.N/FRdu if FRdu>EPS else math.inf}


def settlement_by_layer_integration(contact: ContactResult, geo: Geometry, soil: Soil, layers: Sequence[SoilLayer]) -> Dict[str,Any]:
    valid=[l for l in layers if l.thickness>0 and l.oedometric_modulus_mpa>0]
    if not valid:return {"computed":False,"reason":"Sem camadas com espessura e módulo válidos."}
    xs,ys,weights=_rect_gauss_grid(geo.B,geo.L,28)
    q_exc=effective_overburden(soil,geo.D)
    dq=contact.pressure(xs,ys)-q_exc
    targets=[("center",0,0),("column",geo.column_offset_x,geo.column_offset_y),("left",-.45*geo.B,0),("right",.45*geo.B,0),("bottom",0,-.45*geo.L),("top",0,.45*geo.L),("corner_ll",-.45*geo.B,-.45*geo.L),("corner_lr",.45*geo.B,-.45*geo.L),("corner_ur",.45*geo.B,.45*geo.L),("corner_ul",-.45*geo.B,.45*geo.L)]
    sublayers=[]; ztop=0.0; dzmax=min(.5,.25*min(geo.B,geo.L))
    for layer_index,layer in enumerate(valid):
        n=max(1,int(math.ceil(layer.thickness/max(dzmax,EPS))))
        dz=layer.thickness/n
        for j in range(n):
            sublayers.append((layer_index,ztop+(j+.5)*dz,dz,layer))
        ztop+=layer.thickness
    points=[]; criterion_reached=True
    for label,tx,ty in targets:
        sm=0.0; rows=[]; last_ratio=math.inf
        for layer_index,zmid,dz,layer in sublayers:
            r2=(xs-tx)**2+(ys-ty)**2
            kernel=3*zmid**3/(2*math.pi*(r2+zmid**2)**2.5)
            dsig=float(np.sum(dq*kernel*weights))
            sig0=max(_effective_stress_at_depth(soil,geo.D+zmid),1e-6)
            ratio=abs(dsig)/sig0
            M=layer.oedometric_modulus_mpa*1000
            ds=dsig/M*dz; sm+=ds
            rows.append({"layer":layer_index+1,"z_mid_m":zmid,"dz_m":dz,"delta_sigma_kPa":dsig,"sigma_v0_eff_kPa":sig0,"stress_ratio":ratio,"strain":dsig/M,"settlement_mm":ds*1000})
            last_ratio=ratio
        if last_ratio>.2:criterion_reached=False
        points.append({"label":label,"x_m":tx,"y_m":ty,"settlement_mm":sm*1000,"layers":rows,"last_stress_ratio":last_ratio})
    maximum=max(points,key=lambda r:r["settlement_mm"]); minimum=min(points,key=lambda r:r["settlement_mm"]); by={r["label"]:r for r in points}
    rot_x=(by["right"]["settlement_mm"]-by["left"]["settlement_mm"])/(.90*geo.B*1000)
    rot_y=(by["top"]["settlement_mm"]-by["bottom"]["settlement_mm"])/(.90*geo.L*1000)
    rot=max(abs(rot_x),abs(rot_y)); ratio=math.inf if rot<EPS else 1/rot
    return {"computed":True,"maximum_mm":maximum["settlement_mm"],"minimum_mm":minimum["settlement_mm"],"differential_mm":maximum["settlement_mm"]-minimum["settlement_mm"],"rotation_x_rad":rot_x,"rotation_y_rad":rot_y,"maximum_rotation_rad":rot,"angular_distortion_ratio":ratio,"governing_point":maximum,"points":points,"q_excavated_kPa":q_exc,"depth_criterion_reached":criterion_reached,"sublayer_count":len(sublayers),"method":"Integração tensão-deformação por subcamadas (Δz≤min(0,25B,0,50 m)) com tensões de Boussinesq e tensão líquida efectiva."}


def _cracked_section_stresses(M_kNm_m: float, rebar: Reinforcement, mat: Materials) -> Dict[str,float]:
    M=max(0.0,M_kNm_m)*1e6; b=1000.0; d=rebar.d_mm; As=rebar.As_provided_mm2_per_m
    Es=200000.0; alpha_e=Es/max(concrete_properties(mat)["Ecm"],1.0)
    ar=alpha_e*As
    x=(-ar+math.sqrt(max(0.0,ar*ar+2*b*ar*d)))/b if As>EPS else 0.0
    I=b*x**3/3+ar*(d-x)**2
    sigma_c=M*x/max(I,EPS)
    sigma_s=alpha_e*M*(d-x)/max(I,EPS)
    return {"x_mm":x,"Icr_mm4":I,"sigma_c_MPa":sigma_c,"sigma_s_MPa":sigma_s,"alpha_e":alpha_e}


def _crack_width(M_kNm_m: float, rebar: Reinforcement, geo: Geometry, mat: Materials, long_term: bool) -> Dict[str,float]:
    st=_cracked_section_stresses(M_kNm_m,rebar,mat)
    h=geo.h*1000; d=rebar.d_mm; x=st["x_mm"]; As=rebar.As_provided_mm2_per_m
    hceff=max(1.0,min(2.5*max(h-d,1.0),(h-x)/3,h/2))
    rho=As/(1000*hceff)
    c=max(0.0,h-d-rebar.diameter_mm/2)  # recobrimento até à superfície do varão, incluindo a camada cruzada
    k1,k2,k3,k4=.8,.5,3.4,.425
    spacing_limit=5*(c+rebar.diameter_mm/2)
    srmax=(k3*c+k1*k2*k4*rebar.diameter_mm/max(rho,1e-6)
           if rebar.spacing_mm<=spacing_limit else 1.3*(h-x))
    kt=.4 if long_term else .6
    fct=concrete_properties(mat)["fctm"]
    eps1=(st["sigma_s_MPa"]-kt*fct/max(rho,1e-6)*(1+st["alpha_e"]*rho))/200000
    eps2=.6*st["sigma_s_MPa"]/200000
    eps=max(0.0,eps1,eps2)
    return {**st,"hceff_mm":hceff,"rho_eff":rho,"srmax_mm":srmax,"eps_diff":eps,"wk_mm":srmax*eps,"cover_mm":c,"spacing_limit_mm":spacing_limit,"kt":kt,"sr_method":"7.11" if rebar.spacing_mm<=spacing_limit else "7.14"}


def append_ec2_sls_checks(checks: List[Check], label: str, kind: str, moments: Dict[str,Any], reb: Dict[str,Reinforcement], geo: Geometry, mat: Materials) -> Dict[str,Any]:
    """ELS estrutural nas faces inferior e superior quando existe tracção calculada."""
    out={}; long_term=kind=="quase permanente" or label=="ELS manual"
    for direction in ("x","y"):
        face_cases=[("inferior",reb[direction],moments[f"{direction}_governing"])]
        Mtop=moments.get(f"{direction}_top_governing",0.0)
        if Mtop>1.0e-6:
            top_key=f"{direction}_top"
            if top_key in reb:
                face_cases.append(("superior",reb[top_key],Mtop))
            else:
                # A situação ELS produz tracção superior sem armadura superior dimensionada em ELU.
                checks.append(Check("EC2 - ELS",f"Armadura superior {direction} — {label}",Mtop,0.0,"kN.m/m",math.inf,"NÃO OK","EC2 9.8.2.1(3)","Existe tracção na face superior sem armadura resistente superior definida."))
        for face,rebar,M in face_cases:
            cr=_crack_width(M,rebar,geo,mat,long_term)
            out[f"{direction}_{face}"]=cr
            steel_lim=mat.steel_stress_limit_ratio*mat.fyk; conc_lim=mat.concrete_stress_limit_ratio*mat.fck; wk_lim=mat.crack_width_limit_mm
            us=cr["sigma_s_MPa"]/max(steel_lim,EPS); uc=cr["sigma_c_MPa"]/max(conc_lim,EPS); uw=cr["wk_mm"]/max(wk_lim,EPS)
            suffix=f"{direction}, face {face} — {label}"
            checks.append(Check("EC2 - ELS",f"Tensão no aço {suffix}",cr["sigma_s_MPa"],steel_lim,"MPa",us,"OK" if us<=1 else "NÃO OK","EC2 7.2"))
            checks.append(Check("EC2 - ELS",f"Tensão no betão {suffix}",cr["sigma_c_MPa"],conc_lim,"MPa",uc,"OK" if uc<=1 else "NÃO OK","EC2 7.2"))
            qp=long_term or label=="ELS manual"
            checks.append(Check("EC2 - ELS",f"Largura de fendas {suffix}",cr["wk_mm"],wk_lim,"mm",uw,
                                ("OK" if uw<=1 else "NÃO OK") if qp else "INFORMATIVO",
                                "EC2 7.3.1; 7.3.4", "Combinação quase permanente; limite definido pelo projetista." if kind=="quase permanente" else
                                "Combinação manual — limite aplicado conservadoramente; confirmar natureza quase permanente." if qp else
                                "Valor informativo; limite de fendilhação aplicado à combinação quase permanente."))
    return out


def validate_project(p: ProjectData) -> None:
    g,m,s=p.geometry,p.materials,p.soil
    for name,value in (("B",g.B),("L",g.L),("h",g.h),("bx",g.bx),("ly",g.ly),("D",g.D),("c_nom",g.c_nom),("fck",m.fck),("fyk",m.fyk),("gamma_c",m.gamma_c),("gamma_s",m.gamma_s),("gamma_unsat",s.gamma_unsat),("gamma_sat",s.gamma_sat),("gamma_water",s.gamma_water)):_validate_positive(name,value)
    reference_height(g.action_height_above_base)
    for section, obj, names in (
        ("Geometria", g, ("column_offset_x", "column_offset_y", "base_inclination_deg",
                              "nominal_bar_diameter_mm", "gamma_backfill", "gamma_concrete")),
        ("Materiais", m, ("alpha_cc", "c_min_dur_mm", "delta_c_dev_mm",
                               "max_aggregate_mm", "crack_width_limit_mm",
                               "steel_stress_limit_ratio", "concrete_stress_limit_ratio")),
        ("Solo", s, ("phi_k_deg", "c_k", "cu_k", "water_table_depth",
                          "interface_delta_ratio", "q_sls_limit", "min_contact_ratio_sls_pct",
                          "settlement_limit_mm", "differential_settlement_limit_mm",
                          "angular_distortion_limit_ratio")),
    ):
        for name in names:
            value = getattr(obj, name)
            if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value):
                raise CalculationError(f"{section}.{name}: valor não numérico ou não finito.")
    if g.nominal_bar_diameter_mm <= 0 or g.gamma_backfill <= 0 or g.gamma_concrete <= 0:
        raise CalculationError("Geometria: diâmetro nominal e pesos volúmicos têm de ser positivos.")
    if not 0 < m.alpha_cc <= 1.0:
        raise CalculationError("Materiais: alpha_cc deve estar no intervalo (0, 1].")
    for name, action in (("DA1-C1", p.actions_c1), ("DA1-C2", p.actions_c2), ("ELS", p.actions_sls)):
        for component in ("N", "Hx", "Hy", "Mx", "My", "Mz"):
            value = getattr(action, component)
            if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value):
                raise CalculationError(f"Ação manual {name}.{component}: valor não finito.")
    for number, layer in enumerate(p.layers, start=1):
        for component in ("thickness", "oedometric_modulus_mpa"):
            value = getattr(layer, component)
            if not isinstance(value, (int, float)) or not math.isfinite(value) or value <= 0:
                raise CalculationError(f"Camada {number}, {component}: valor inválido.")
    if abs(g.base_inclination_deg)>1e-10:
        raise CalculationError("A versão atual bloqueia bases inclinadas: a transformação completa das acções e da água ainda não está implementada. Use 0°.")
    if g.column_shape not in ("rectangular","circular"):raise CalculationError("Forma do pilar deve ser rectangular ou circular.")
    if g.column_shape=="circular":g.ly=g.bx
    if g.position_reference_x not in ("auto","center","left","right") or g.position_reference_y not in ("auto","center","bottom","top"):
        raise CalculationError("Referência geométrica inválida. Escolha auto, centro ou bordo compatível com o eixo.")
    if g.bx>g.B+1e-10 or g.ly>g.L+1e-10:
        raise CalculationError("Dimensões do pilar superiores às da sapata.")
    edge_distances=column_edge_distances(g)
    if any(v < -1e-9 for v in edge_distances.values()):
        raise CalculationError("O pilar ultrapassa os limites da sapata. Verifique os descentramentos X/Y, medidos desde o centro geométrico.")
    if g.c_nom*1000<20:raise CalculationError("Recobrimento nominal inferior a 20 mm.")
    if g.h*1000<=g.c_nom*1000+2*g.nominal_bar_diameter_mm:raise CalculationError("Espessura incompatível com recobrimento e duas camadas de armadura.")
    if m.fck>90:raise CalculationError("Modelo limitado a fck≤90 MPa.")
    if s.analysis_mode not in ("drained","undrained","both"):
        raise CalculationError("Condição geotécnica inválida: escolha drenada, não drenada ou ambas.")
    if not 0.0 <= s.phi_k_deg < 89.0 or not math.isfinite(s.phi_k_deg):
        raise CalculationError("O ângulo de atrito φ' deve estar entre 0° e 89°.")
    if not math.isfinite(s.c_k) or s.c_k < 0 or not math.isfinite(s.cu_k) or s.cu_k < 0:
        raise CalculationError("As resistências características c' e cu não podem ser negativas/não finitas.")
    if not math.isfinite(s.water_table_depth):
        raise CalculationError("A posição do nível freático tem de ser um número finito.")
    if not math.isfinite(g.column_offset_x) or not math.isfinite(g.column_offset_y):
        raise CalculationError("Descentramentos do pilar inválidos.")
    if not 0<=s.interface_delta_ratio<=1.5:raise CalculationError("δ/φ deve estar entre 0 e 1,5.")
    if s.q_sls_limit<0:raise CalculationError("O limite de pressão em serviço não pode ser negativo.")
    validate_limit(s, CalculationError)
    if not 0<=s.min_contact_ratio_sls_pct<=100:raise CalculationError("A área mínima em contacto deve estar entre 0% e 100%.")
    for name,val in (("limite wk",m.crack_width_limit_mm),("razão tensão aço",m.steel_stress_limit_ratio),("razão tensão betão",m.concrete_stress_limit_ratio),("limite de assentamento",s.settlement_limit_mm),("limite de assentamento diferencial",s.differential_settlement_limit_mm),("limite de distorção angular",s.angular_distortion_limit_ratio)):_validate_positive(name,val)
    for row in p.reaction_table.rows:
        for val in (row.FX,row.FY,row.FZ,row.MX,row.MY,row.MZ):
            if not math.isfinite(val):raise CalculationError(f"Reacção não finita no nó {row.node}, combinação {row.case}.")


def _evaluate_structural_cases(cases: List[Dict[str,Any]], p: ProjectData, reb: Dict[str,Reinforcement], checks: List[Check], warnings: List[str]) -> Dict[str,Any]:
    g,m=p.geometry,p.materials; rx,ry=reb["x"],reb["y"]
    shear_rows=[]; punch_rows=[]; local_rows=[]; anch_rows=[]
    for item in cases:
        key,action,contact=item["key"],item["action"],item["contact"]
        df=item.get("dead_factor",dead_factor_for_combination(item["comb"]))
        water=item.get("water_pressure_kpa",0.0)
        sh=one_way_shear_checks(contact,g,m,rx,ry,df,water)
        shear_rows.append({"key":key,"result":sh,"utilization":sh[sh["governing"]]["utilization"],"converged":sh.get("converged",False)})
        if not sh.get("converged",False):
            warnings.append(f"{key}: o refinamento do corte unidireccional não convergiu para a tolerância de 0,25%.")
        if action.N < 0:
            checks.append(Check("EC2 - STR",f"Punçoamento inverso e ligação pilar–sapata ({key})",
                                -action.N,0,"kN",math.inf,"VERIFICAR","EC2 6.4 / 8.4",
                                "Axial de tração no pilar. Verificar a transferência e a amarração na ligação."))
        else:
            pu=punching_check(contact,action,g,m,rx,ry,df,water)
            punch_rows.append({"key":key,"result":pu,"utilization":pu["utilization"]})
            if pu.get("warning"):warnings.append(f"{key}: {pu['warning']}")
        if action.N>0:
            local=local_bearing_check(action,g,m); local_rows.append({"key":key,"action":action,"result":local,"utilization":local["utilization"]})
        ax=anchorage_check_ec2_footing(contact,rx,g,m,"x",df,water)
        ay=anchorage_check_ec2_footing(contact,ry,g,m,"y",df,water)
        anch_rows.append({"key":key,"x":ax,"y":ay})

    sg=max(shear_rows,key=lambda i:i["utilization"]); ss=sg["result"]["governing"]; sv=sg["result"][ss]
    shear_status="OK" if sv["utilization"]<=1 else "NÃO OK"
    shear_note=(f"Faixa/linha condicionante na coordenada transversal {sv.get('coord_m',0):.3f} m. "
                f"{sg['result'].get('method','')}")
    if not sg.get("converged",False) and shear_status=="OK": shear_status="VERIFICAR"
    checks.append(Check("EC2 - STR",f"Corte unidireccional ({sg['key']}, {ss})",sv["VEd"],sv["VRdc"],"kN/m",sv["utilization"],shear_status,"EC2 6.2.2",shear_note))

    if punch_rows:
        pg=max(punch_rows,key=lambda i:i["result"]["governing"]["utilization"]); pr=pg["result"]; gp=pr["governing"]
        checks.append(Check("EC2 - STR",f"Punçoamento ({pg['key']})",gp["vEd_MPa"],gp["vRd_MPa"],"MPa",gp["utilization"],pr["status"],"EC2 6.4.4; 6.4.5; A1:2019",pr.get("warning","")))
        p0=max(punch_rows,key=lambda i:i["result"]["utilization_u0"]); u0=p0["result"]
        checks.append(Check("EC2 - STR",f"Esmagamento por punçoamento na face ({p0['key']})",u0["vEd0_MPa"],u0["vRdmax_MPa"],"MPa",u0["utilization_u0"],"NÃO OK" if u0["utilization_u0"]>1 else "VERIFICAR" if u0.get("face_pending") else "OK","EC2 6.4.5(3); AC:2012, correção 95","Ação bruta do pilar; distribuição afim no contorno da face."))
        if pr.get("Asw_required_mm2_per_perimeter",0)>0:
            tr=pr.get("transverse_reinforcement",{})
            if tr.get("standard_solution_available",False):
                uout=pr.get("uout_eff_required_m",0.0)
                note=(
                    f"Proposta: Ø{tr['diameter_mm']} a cada {tr['tangential_spacing_mm']/10:g} cm no contorno "
                    f"({tr['bars_per_perimeter']} ramos por perímetro; espaçamento real máximo "
                    f"{tr['actual_tangential_spacing_mm']:.0f} mm), em pelo menos {tr['number_of_perimeters']} perímetros "
                    f"com espaçamento radial de {tr['radial_spacing_mm']/10:g} cm. "
                    f"uout,ef requerido ≈ {uout:.3f} m; confirmar a realização geométrica do perímetro exterior e o desenho final."
                )
                check_status="VERIFICAR"
                limit=tr.get("Asw_provided_mm2_per_perimeter",pr["Asw_required_mm2_per_perimeter"])
                utilization=tr.get("utilization",1.0)
            else:
                note=str(tr.get("reason","Sem solução no catálogo de armaduras transversais."))
                check_status="NÃO OK"; limit=tr.get("Asw_provided_mm2_per_perimeter",0.0)
                utilization=pr["Asw_required_mm2_per_perimeter"]/max(limit,EPS) if limit else math.inf
            checks.append(Check("EC2 - STR",f"Armadura de punçoamento ({pg['key']})",pr["Asw_required_mm2_per_perimeter"],limit,"mm²/perímetro",utilization,check_status,"EC2 6.4.5; A1:2019",note))

    if local_rows:
        lg=max(local_rows,key=lambda i:i["utilization"]);lr=lg["result"]
        checks.append(Check("EC2 - STR",f"Compressão localizada ({lg['key']})",lg["action"].N,lr["FRdu_kN"],"kN",lr["utilization"],"OK" if lr["utilization"]<=1 else "NÃO OK","EC2 6.7"))

    # Cada direcção de amarração pode ser condicionada por uma combinação distinta.
    governing_anchorage={}
    for direc in ("x","y"):
        ag=max(anch_rows,key=lambda i:i[direc]["utilization"])
        governing_anchorage[direc]=ag["key"]
        ar=ag[direc]
        note="; ".join(v for v in (ar.get("note",""),ar.get("bond_assumption","")) if v)
        checks.append(Check("EC2 - Pormenorização",f"Amarração específica {direc} ({ag['key']})",ar["lbd_mm"],ar["available_mm"],"mm",ar["utilization"],("VERIFICAR" if ar.get("note") else "OK") if ar["utilization"]<=1 else "NÃO OK","EC2 8.4; 9.8.2.2",note))

        steel_candidates=[(i['key'],i[direc].get('governing_steel',{})) for i in anch_rows]
        steel_candidates=[(k,r) for k,r in steel_candidates if 'sigma_sd_MPa' in r]
        if steel_candidates:
            sk,sr=max(steel_candidates,key=lambda item:item[1]['steel_utilization'])
            su=sr['steel_utilization']
            checks.append(Check('EC2 - Pormenorização',f'Tração de amarração {direc} ({sk})',sr['sigma_sd_MPa'],concrete_properties(m)['fyd'],'MPa',su,'OK' if su<=1 else 'NÃO OK','EC2 9.8.2.2; 8.4'))

    if any(k in reb for k in ('x_top','y_top')):
        checks.append(Check('EC2 - Pormenorização','Amarração das armaduras superiores',0,0,'',math.inf,'VERIFICAR','EC2 8.4; 9.8.2.1(3)','Tração superior identificada; verificar amarração, continuidade e transferência para pilar/viga. A comparação 9.8.2.2 inferior não a substitui.'))
    return {
        "shear":{i["key"]:i["result"] for i in shear_rows},"governing_shear":sg["key"],
        "punching":{i["key"]:i["result"] for i in punch_rows},"governing_punching":pg["key"] if punch_rows else None,
        "anchorage":{i["key"]:{"x":i["x"],"y":i["y"]} for i in anch_rows},
        "governing_anchorage":governing_anchorage,
    }


def _append_limit_elu(checks: List[Check], key: str, contact: ContactResult,
                      soil: Soil, combination: str, V_effective: float,
                      B: float, L: float, depth: float | None = None) -> None:
    if is_estimated_elu(soil):
        try:
            q=estimated_elu_comparison(soil,V_effective,B,L,contact.centroid_x_m,contact.centroid_y_m,depth)
            checks.append(Check("GEO — qRd estimado",f"Pressão ELU efetiva — {key}",q["q_ed_kpa"],q["q_rd_kpa"],"kPa",q["utilization"],q["status"],"Hipótese do projetista; EC7 6.5.2",q["note"]))
        except ValueError as exc:
            checks.append(Check("GEO — qRd estimado",f"Resistência pendente — {key}",0,0,"kPa",math.inf,"VERIFICAR","EC7 6.5.2",str(exc)))
        return
    if is_sls_limit(soil):
        checks.append(Check("GEO — por caracterizar", f"Capacidade do terreno — {key}",
            contact.q_max,0,"kPa",math.inf,"VERIFICAR","EC7 6.5.2",
            "σadm é um limite de ELS; não é resistência ELU. Estimativa opcional não ativada."))
        return
    try:
        assessment=qrd_comparison(soil,combination,V_effective,B,L,
                                  contact.centroid_x_m,contact.centroid_y_m)
    except ValueError as exc:
        checks.append(Check("GEO — qRd fornecido", f"Resistência de cálculo — {key}",
            0,0,"kPa",math.inf,"VERIFICAR","EC7 6.5.2",str(exc)))
        return
    note=("qEd=Vd/A' sobre A'=(B-2|ex|)(L-2|ey|). "
          "qRd deve corresponder à mesma combinação, geometria efetiva, inclinação da carga, "
          "nível freático e base de pressões efetivas. O critério não verifica isoladamente "
          "deslizamento, assentamentos ou estabilidade global. "
          + ("Referência: "+soil.q_rd_source if assessment['documented'] else "Falta referência do estudo geotécnico. ")
          + ("" if assessment['applicable'] else "Combinação fora do âmbito declarado de qRd."))
    checks.append(Check("GEO — qRd fornecido",f"Pressão ELU efetiva — {key}",
        assessment['q_ed_kpa'],assessment['q_rd_kpa'],"kPa",assessment['utilization'],
        assessment['status'],"EC7 6.5.2; critério de resistência fornecido",note))
    checks.append(Check("GEO — qualificação",f"Âmbito de qRd — {key}",
        0,0,"",math.inf,"VERIFICAR","EC7 2.4; 6.5.2",
        "Confirmar documentalmente que qRd foi determinado para a geometria e ações incl. "
        "inclinação, estratigrafia, nível freático e abordagem DA1 aplicáveis."))


def _append_elu_case(action: ActionSet, comb: str, case_label: str, p: ProjectData, contacts: Dict[str,ContactResult], cases: List[Dict[str,Any]], bearing: List[Dict[str,Any]], sliding: List[Dict[str,Any]], checks: List[Check], warnings: List[str], row: Optional[ReactionRow] = None) -> None:
    g,s=p.geometry,p.soil
    up=uplift_check(action,g,s)
    upl_status="NÃO OK" if up["utilization"]>1.0 else "INFORMATIVO"
    checks.append(Check("EC7 - UPL (pré-verificação)",f"Levantamento {case_label}",up["destabilising_kN"],up["stabilising_kN"],"kN",up["utilization"],upl_status,"EC7 2.4.7.4; A.4","Pré-verificação com efeitos já combinados. A verificação UPL regulamentar exige separar acções permanentes estabilizantes/desestabilizantes, variáveis desestabilizantes e água."))
    for variant,df in dead_factor_variants(comb):
        key=_unique_result_key(f"{case_label} — {variant}",contacts)
        try:
            eq=base_equilibrium(action,g,s,dead_factor=df)
            if eq["V_effective"]<=0:raise CalculationError("Sem compressão vertical efectiva na base após a água.")
            contact=solve_no_tension_contact(eq["V_effective"],eq["Mx"],eq["My"],g.B,g.L)
            contacts[key]=contact
            mom=flexural_moments_from_pressure(contact,g,df,eq["water_pressure_kPa"])
            item={"key":key,"action":action,"comb":comb,"variant":variant,"dead_factor":df,"water_pressure_kpa":eq["water_pressure_kPa"],"contact":contact,"moments":mom}
            if row is not None:item["row"]=row
            cases.append(item)
            # Contacto parcial é um resultado físico, não uma falha automática. Apenas
            # excentricidades muito elevadas geram advertência específica (EC7 6.5.4).
            if abs(contact.centroid_x_m)>g.B/3.0 or abs(contact.centroid_y_m)>g.L/3.0:
                warnings.append(f"{key}: grande excentricidade da resultante (ex={contact.centroid_x_m:.3f} m; ey={contact.centroid_y_m:.3f} m); adoptar precauções especiais e rever a geometria da fundação.")
            if not mom.get("converged",False):
                warnings.append(f"CRÍTICO: {key}: cálculo dos momentos locais não convergiu para a tolerância de 0,25% após refinamento máximo.")
                checks.append(Check("Validação numérica",f"Convergência da flexão ({key})",mom.get("convergence_relative",math.inf),0.0025,"erro rel.",mom.get("convergence_relative",math.inf)/0.0025,"VERIFICAR","Controlo numérico",mom.get("method","")))
            if is_limit(s):
                _append_limit_elu(checks,key,contact,s,comb,eq["V_effective"],g.B,g.L,g.D)
            else:
                for cond in _conditions(s):
                    br=bearing_resistance_ec7(action,g,s,comb,cond,df,variant)
                    if row is not None:br.update({"case":row.case,"result_key":key})
                    bearing.append(br)
        except CalculationError as exc:
            checks.append(Check("Importação/Equilíbrio",key,1,0,"",math.inf,"NÃO OK","Equilíbrio da base",str(exc)))
            warnings.append(f"{key}: {exc}")
    if is_limit(s):
        h_eq=math.hypot(action.Hx,action.Hy)
        checks.append(Check("GEO — por caracterizar",f"Deslizamento — {case_label}",h_eq,0,"kN",math.inf,"VERIFICAR","EC7 6.5.3","A tensão limite fornecida não permite deduzir o atrito de interface ou a resistência ao deslizamento."))
    else:
        for cond in _conditions(s):
            sr=sliding_resistance_ec7(action,g,s,comb,cond)
            if row is not None:sr.update({"case":row.case,"result_key":case_label})
            sliding.append(sr)


def _append_flexure_checks(checks: List[Check], reb: Dict[str,Reinforcement], gov: Dict[str,Any]) -> None:
    for dkey in ("x","y"):
        r=reb[dkey]
        checks.append(Check("EC2 - STR",f"Flexão inferior {dkey} ({gov[dkey]['key']})",r.As_design_mm2_per_m,r.As_provided_mm2_per_m,"mm²/m",r.As_design_mm2_per_m/r.As_provided_mm2_per_m,"OK","EC2 6.1; 9.8.2"))
    for dkey in ("x_top","y_top"):
        if dkey in reb:
            r=reb[dkey]
            checks.append(Check("EC2 - STR",f"Flexão superior {dkey[0]} ({gov[dkey]['key']})",r.As_design_mm2_per_m,r.As_provided_mm2_per_m,"mm²/m",r.As_design_mm2_per_m/r.As_provided_mm2_per_m,"OK","EC2 9.8.2.1(3)"))


def _append_geo_checks(checks: List[Check], bearing: List[Dict[str,Any]], sliding: List[Dict[str,Any]], imported: bool) -> None:
    for row in bearing:
        prefix=f"comb. {row.get('case')} — " if imported else ""
        checks.append(Check("EC7 - GEO",f"Capacidade {prefix}{row['combination']} {row.get('variant','')} ({row['condition']})",row["Vd"],row["Rd"],"kN",row["utilization"],row["status"],"EC7 6.5.2; Anexo D"))
    for row in sliding:
        prefix=f"comb. {row.get('case')} — " if imported else ""
        checks.append(Check("EC7 - GEO",f"Deslizamento {prefix}{row['combination']} ({row['condition']})",row["Hd"],row["Rtotal"],"kN",row["utilization"],row["status"],"EC7 6.5.3",row.get("note","")))


def calculate_manual_project(p: ProjectData) -> CalculationResult:
    validate_project(p);g,m,s=p.geometry,p.materials,p.soil
    warnings=[];checks=[];contacts={};bearing=[];sliding=[];cases=[]
    assumptions=["Acções manuais são valores de cálculo já combinados.","DA1-C1 envolve o peso próprio distribuído da fundação com γG=1,35 e 1,00, retendo a variante mais desfavorável por verificação.","A pressão de água sob a base é separada da pressão efectiva e entra no equilíbrio estrutural.","Base rígida sem tracção com auditoria exacta de equilíbrio.","Contacto parcial é reportado geometricamente; só constitui incumprimento ELS quando existe um critério mínimo de contacto explicitamente definido pelo projeto.","A verificação UPL baseada em esforços já combinados é uma pré-verificação; a verificação formal requer a decomposição de Gdst, Gstb, Qdst e ações da água.","Catálogo de armaduras: longitudinais Ø10/12/16/20/25/32; transversais Ø10/12/16; espaçamentos 100/125/150/175/200 mm."]
    if is_limit(s):
        assumptions.append(estimated_elu_note(s) if is_estimated_elu(s) else "Método por tensão limite: apenas o estado limite escolhido é verificado, sob as hipóteses declaradas; os restantes permanecem pendentes.")
        warnings.append("CARACTERIZAÇÃO GEOTÉCNICA INCOMPLETA: não foi fornecido um modelo de resistência nem de deformabilidade do solo.")
    for comb,action in (("C1",p.actions_c1),("C2",p.actions_c2)):
        _append_elu_case(action,comb,comb,p,contacts,cases,bearing,sliding,checks,warnings)
    if not cases:raise CalculationError("Nenhuma combinação ELU com compressão permitiu dimensionamento estrutural.")
    for comb in ("C1", "C2"):
        subset=[i for i in cases if i["comb"]==comb]
        if subset:
            contacts[comb]=max(subset,key=lambda i:i["contact"].q_max)["contact"]
    service=[]
    try:
        eq0=base_equilibrium(p.actions_sls,g,s,1.0)
        if eq0['V_effective']>0:
            co=solve_no_tension_contact(eq0['V_effective'],eq0['Mx'],eq0['My'],g.B,g.L)
            service.append(dict(kind='característica',manual=True,moments=flexural_moments_from_pressure(co,g,1.,eq0['water_pressure_kPa'])))
    except CalculationError:pass  # reported by the original ELS verification below
    reb,gov=_design_rebars_from_cases(cases,g,m,service);_append_flexure_checks(checks,reb,gov);_append_geo_checks(checks,bearing,sliding,False)
    structural=_evaluate_structural_cases(cases,p,reb,checks,warnings)
    structural.update({"moments":{i["key"]:i["moments"] for i in cases},"governing_flexure_x":gov["x"]["key"],"governing_flexure_y":gov["y"]["key"]})
    cw,cc,extra=_common_warnings(p,reb["x"],reb["y"]);warnings+=cw;checks+=cc;structural.update(extra)
    eq=base_equilibrium(p.actions_sls,g,s,1.0)
    try:
        if eq["V_effective"]<=0:
            raise CalculationError("ELS manual sem compressão efetiva na base.")
        sls=solve_no_tension_contact(eq["V_effective"],eq["Mx"],eq["My"],g.B,g.L)
    except CalculationError as exc:
        checks.append(Check("EC7 - ELS","Contacto em ELS manual",1,0,"",math.inf,
                            "NÃO OK","Equilíbrio da base",str(exc)))
        warnings.append(str(exc))
        structural["ec2_sls"]={}
        return CalculationResult(p,contacts,bearing,sliding,checks,reb,structural,
                                 {"computed":False,"reason":str(exc)},warnings,assumptions)
    contacts["SLS"]=sls
    sett=({"computed":False,"reason":"Tensão limite isolada não determina assentamentos; são necessários parâmetros de deformabilidade."} if is_limit(s) else settlement_by_layer_integration(sls,g,s,p.layers));_append_sls_checks(checks,warnings,s,"ELS manual",sls,sett,g.D)
    mom_sls=flexural_moments_from_pressure(sls,g,1.0,eq["water_pressure_kPa"])
    structural["ec2_sls"]={"SLS":append_ec2_sls_checks(checks,"ELS manual","característica",mom_sls,reb,g,m)}
    return CalculationResult(p,contacts,bearing,sliding,checks,reb,structural,sett,warnings,assumptions)


def _approaches_for_imported_row(row: ReactionRow, cfg: ReactionTableConfig, ids_c1: set, ids_c2: set) -> List[str]:
    mode=cfg.ec7_mode
    if mode=="all_both":return ["C1","C2"]
    if mode in ("separate_c2","explicit_da1"):
        in1=row.case in ids_c1; in2=row.case in ids_c2
        if mode=="separate_c2" and not ids_c1:
            return ["C2"] if in2 else ["C1"]
        if in1 and in2:raise CalculationError(f"A combinação {row.case} está simultaneamente em DA1-C1 e DA1-C2.")
        if not in1 and not in2:raise CalculationError(f"A combinação ELU {row.case} não foi atribuída a DA1-C1 nem a DA1-C2.")
        return ["C1"] if in1 else ["C2"]
    raise CalculationError(f"Modo DA1 desconhecido: {mode}")


def validate_reaction_classification(rows: Sequence[ReactionRow], cfg: ReactionTableConfig) -> Dict[str, set]:
    """Pré-validação determinística de combinações do nó antes de iniciar o cálculo.

    A ausência/duplicação de casos ou classificações sobrepostas nunca pode produzir
    silenciosamente uma memória de cálculo com envolventes incompletas.
    """
    node = str(cfg.selected_node).strip()
    if not node:
        raise CalculationError("Selecione um nó antes de classificar as combinações.")
    selected = [r for r in rows if str(r.node) == node and r.active]
    if not selected:
        raise CalculationError(f"Nó {node}: não existem reações ativas.")
    from collections import Counter
    counted = Counter(r.case for r in selected)
    duplicate = [case for case,n in counted.items() if n > 1]
    if duplicate:
        raise CalculationError(
            f"Nó {node}: combinações duplicadas na tabela: {', '.join(sorted(duplicate))}. "
            "Corrija a importação ou desative as linhas repetidas para evitar envolventes ambíguas."
        )
    ids_char = parse_case_spec(cfg.sls_cases)
    ids_freq = parse_case_spec(cfg.sls_frequent_cases)
    ids_qp = parse_case_spec(cfg.sls_quasi_permanent_cases)
    for label,a,b in (
        ("característica / frequente", ids_char, ids_freq),
        ("característica / quase permanente", ids_char, ids_qp),
        ("frequente / quase permanente", ids_freq, ids_qp),
    ):
        overlap=a & b
        if overlap:
            raise CalculationError(
                f"Nó {node}: combinações ELS simultaneamente classificadas como {label}: "
                + ", ".join(sorted(overlap)) + ". Cada combinação deve ter um único tipo ELS."
            )
    ids_sls=ids_char|ids_freq|ids_qp
    if not ids_sls:
        raise CalculationError("Indique pelo menos uma combinação ELS característica, frequente ou quase permanente.")
    missing=ids_sls-set(counted)
    if missing:
        raise CalculationError(
            f"Nó {node}: combinações ELS não encontradas nas reações importadas: "
            + ", ".join(sorted(missing)) + ". Confira os intervalos e os números das combinações."
        )
    elu=set(counted)-ids_sls
    if not elu:
        raise CalculationError(f"Nó {node}: não restaram combinações ELU após classificar as ELS.")
    ids_c1 = parse_case_spec(cfg.c1_cases)
    ids_c2 = parse_case_spec(cfg.c2_cases)
    if cfg.ec7_mode == "all_both":
        if ids_c1 or ids_c2:
            raise CalculationError(
                "Os campos DA1-C1 e DA1-C2 só são aplicáveis ao modo de combinações separadas. "
                "No modo ELU genéricas, deixe ambos vazios."
            )
    elif cfg.ec7_mode in ("explicit_da1", "separate_c2"):
        overlap=ids_c1 & ids_c2
        if overlap:
            raise CalculationError("Combinações presentes simultaneamente em C1 e C2: "+", ".join(sorted(overlap)))
        invalid=(ids_c1|ids_c2)-elu
        if invalid:
            raise CalculationError(
                f"Nó {node}: combinações C1/C2 não são ELU disponíveis no nó: "
                +", ".join(sorted(invalid))+"."
            )
        if cfg.ec7_mode == "explicit_da1" and elu != (ids_c1|ids_c2):
            raise CalculationError(
                f"Nó {node}: atribua todas as combinações ELU a C1 ou C2. Em falta: "
                +", ".join(sorted(elu-(ids_c1|ids_c2)))+"."
            )
    else:
        raise CalculationError("Modo de classificação DA1 não reconhecido: "+str(cfg.ec7_mode))
    return {"characteristic":ids_char,"frequent":ids_freq,"quasi_permanent":ids_qp,
            "sls":ids_sls,"elu":elu,"c1":ids_c1,"c2":ids_c2}


def calculate_imported_project(p: ProjectData) -> CalculationResult:
    validate_project(p);g,m,s=p.geometry,p.materials,p.soil;cfg=p.reaction_table;rows=selected_reaction_rows(cfg)
    if not cfg.selected_node:raise CalculationError("Seleccione um nó.")
    if not rows:raise CalculationError(f"Sem reacções activas para o nó {cfg.selected_node}.")
    classification=validate_reaction_classification(rows,cfg)
    ids_char=classification["characteristic"];ids_freq=classification["frequent"]
    ids_qp=classification["quasi_permanent"];ids_sls=classification["sls"]
    sls_rows=[r for r in rows if r.case in ids_sls];elu_rows=[r for r in rows if r.case not in ids_sls]
    if not any(reaction_to_action(r,cfg).N>0 for r in elu_rows):
        raw_positive=sum(1 for r in elu_rows if r.FZ>0)
        raw_negative=sum(1 for r in elu_rows if r.FZ<0)
        suggested="Compressão positiva" if raw_positive>raw_negative else "Compressão negativa"
        raise CalculationError(
            "Convenção de sinal de FZ incompatível com as combinações ELU importadas. "
            f"Nenhuma combinação produz compressão na base. Seleccione «{suggested}» e repita o cálculo."
        )
    ids_c1=parse_case_spec(cfg.c1_cases);ids_c2=parse_case_spec(cfg.c2_cases)
    warnings=[];checks=[];contacts={};bearing=[];sliding=[];cases=[]
    assumptions=[f"Reacções importadas para o nó {cfg.selected_node}.","ELS característica, frequente e quase permanente são tratadas separadamente.","FX/FY são transversais e FZ axial; os esforços são transferidos à base pela altura de referência.","A água é separada da pressão efectiva e a C1 envolve o peso próprio favorável/desfavorável.","Contacto parcial é reportado geometricamente; só constitui incumprimento ELS quando existe um critério mínimo de contacto explicitamente definido pelo projeto.","A verificação UPL baseada em esforços já combinados é uma pré-verificação; a verificação formal requer a decomposição de Gdst, Gstb, Qdst e ações da água.","No modo de ELU genéricas, a avaliação C1/M1 e C2/M2 não reconstrói as combinações DA1 a partir das ações elementares A1/A2 e é identificada como aproximação.","Catálogo de armaduras: longitudinais Ø10/12/16/20/25/32; transversais Ø10/12/16; espaçamentos 100/125/150/175/200 mm."]
    if is_limit(s):
        assumptions.append(estimated_elu_note(s) if is_estimated_elu(s) else "Tensão limite: σadm aplica-se apenas a ELS e qRd apenas a ELU; não se deduz um valor do outro. Deslizamento e assentamentos não são automaticamente verificados.")
        warnings.append("CARACTERIZAÇÃO GEOTÉCNICA INCOMPLETA: σadm isolada não permite comprovar a capacidade resistente GEO/DA1, o deslizamento ou os assentamentos. Confirmar no estudo geotécnico.")
    if cfg.ec7_mode=="all_both":
        warnings.append("LIMITAÇÃO DE COMBINAÇÕES: as mesmas reacções ELU genéricas são avaliadas com M1 e M2. Esta aproximação não reconstrói os efeitos A1 e A2 da DA1. Para uma verificação integral, forneça combinações C1/C2 distintas ou acções elementares.")
        checks.append(Check("Combinações","Separação DA1-C1/C2",1,0,"",math.inf,"VERIFICAR","EC7 2.4.7.3.4.1","Os mesmos efeitos ELU são reutilizados nas avaliações C1/M1 e C2/M2; não equivale à geração independente de A1 e A2."))
    for row in elu_rows:
        action=reaction_to_action(row,cfg)
        for comb in _approaches_for_imported_row(row,cfg,ids_c1,ids_c2):
            _append_elu_case(action,comb,f"ELU {row.case} — {comb}",p,contacts,cases,bearing,sliding,checks,warnings,row)
    if not cases:raise CalculationError("Nenhuma combinação ELU válida.")
    service=[]
    for row in sls_rows:
        try:
            eq0=base_equilibrium(reaction_to_action(row,cfg),g,s,1.)
            if eq0['V_effective']<=0:continue
            co=solve_no_tension_contact(eq0['V_effective'],eq0['Mx'],eq0['My'],g.B,g.L)
            kind='quase permanente' if row.case in ids_qp else 'frequente' if row.case in ids_freq else 'característica'
            service.append(dict(kind=kind,moments=flexural_moments_from_pressure(co,g,1.,eq0['water_pressure_kPa'])))
        except CalculationError:pass  # explicit failure in the original ELS verification below
    reb,gov=_design_rebars_from_cases(cases,g,m,service);_append_flexure_checks(checks,reb,gov);_append_geo_checks(checks,bearing,sliding,True)
    structural=_evaluate_structural_cases(cases,p,reb,checks,warnings)
    structural.update({"mode":"imported_envelope","selected_node":cfg.selected_node,"elu_cases":[r.case for r in elu_rows],"sls_cases":[r.case for r in sls_rows],"sls_characteristic_cases":sorted(ids_char),"sls_frequent_cases":sorted(ids_freq),"sls_quasi_permanent_cases":sorted(ids_qp),"moments":{i["key"]:i["moments"] for i in cases},"governing_flexure_x":gov["x"]["key"],"governing_flexure_y":gov["y"]["key"]})
    cw,cc,extra=_common_warnings(p,reb["x"],reb["y"]);warnings+=cw;checks+=cc;structural.update(extra)
    sls_results=[];ec2_sls={}
    for row in sls_rows:
        action=reaction_to_action(row,cfg);kind="quase permanente" if row.case in ids_qp else "frequente" if row.case in ids_freq else "característica";key=_unique_result_key(f"ELS {kind} {row.case}",contacts)
        try:
            eq=base_equilibrium(action,g,s,1.0)
            if eq["V_effective"]<=0:raise CalculationError("Sem compressão efectiva na base.")
            contact=solve_no_tension_contact(eq["V_effective"],eq["Mx"],eq["My"],g.B,g.L);contacts[key]=contact
            calc_settlement=(row.case in ids_qp) or (not ids_qp and row.case in ids_char) or (not ids_qp and not ids_char)
            sett=({"computed":False,"reason":"Tensão limite isolada: parâmetros de deformabilidade não fornecidos."} if is_limit(s) else settlement_by_layer_integration(contact,g,s,p.layers)) if calc_settlement else {"computed":False,"reason":"Combinação ELS não seleccionada para assentamentos diferidos."}
            sls_results.append({"key":key,"row":row,"kind":kind,"contact":contact,"settlement":sett});_append_sls_checks(checks,warnings,s,f"{kind} {row.case}",contact,sett,g.D)
            moments=flexural_moments_from_pressure(contact,g,1.0,eq["water_pressure_kPa"])
            ec2_sls[row.case]=append_ec2_sls_checks(checks,f"{kind} {row.case}",kind,moments,reb,g,m)
        except CalculationError as exc:
            checks.append(Check("EC7 - ELS",f"Combinação {row.case}",1,0,"",math.inf,"NÃO OK","Equilíbrio",str(exc)));warnings.append(f"ELS {row.case}: {exc}")
    if not any(case in ids_qp for case in ec2_sls):
        checks.append(Check("EC2 - ELS","Largura de fendas — combinação quase permanente",0.0,m.crack_width_limit_mm,"mm",math.inf,"VERIFICAR","EC2 7.3.1; 7.3.4","Sem combinação quase permanente calculável; valor de fenda não determinado."))
    structural["ec2_sls"]=ec2_sls
    candidates=[i for i in sls_results if i["settlement"].get("computed")]
    settlement=max(candidates,key=lambda i:i["settlement"]["maximum_mm"])["settlement"].copy() if candidates else {"computed":False,"reason":"Sem assentamento calculável."}
    if candidates:settlement["governing_case"]=max(candidates,key=lambda i:i["settlement"]["maximum_mm"])["row"].case
    settlement["by_case"]={i["row"].case:i["settlement"] for i in sls_results}
    return CalculationResult(p,contacts,bearing,sliding,checks,reb,structural,settlement,warnings,assumptions)


def calculate_project(p: ProjectData) -> CalculationResult:
    from .action_reference import apply_top_reference
    apply_top_reference(p)
    result = (calculate_imported_project(p) if p.reaction_table.rows and p.reaction_table.selected_node
              else calculate_manual_project(p))
    from .numeric_quality import audit_numeric_quality
    audit = audit_numeric_quality(result)
    result.structural["numeric_quality_v2"] = audit
    for description in audit["errors"]:
        result.checks.append(Check("Auditoria numérica V2", description, 1.0, 0.0,
                                   "", math.inf, "NÃO OK", "Consistência dimensional/equilíbrio",
                                   "Erro de coerência física: resultado não elegível para dimensionamento."))
        result.warnings.append("BLOQUEIO NUMÉRICO V2: " + description)
    return result


# -----------------------------------------------------------------------------
# Cálculo independente de múltiplos nós — não agrega esforços de nós diferentes.
# -----------------------------------------------------------------------------


