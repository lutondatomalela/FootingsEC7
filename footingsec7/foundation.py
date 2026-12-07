"""FootingsEC7: módulo foundation (v1.14.0)."""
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

from .data import CalculationError, ContactResult, EPS, Geometry, Materials, Reinforcement, Soil

def effective_overburden(soil: Soil, D: float) -> float:
    zw = soil.water_table_depth
    if zw >= D:
        return soil.gamma_unsat * D
    return soil.gamma_unsat * max(zw, 0.0) + (soil.gamma_sat - soil.gamma_water) * (D - max(zw, 0.0))


def total_overburden(soil: Soil, D: float) -> float:
    zw = soil.water_table_depth
    if zw >= D:
        return soil.gamma_unsat * D
    return soil.gamma_unsat * max(zw, 0.0) + soil.gamma_sat * (D - max(zw, 0.0))


def effective_gamma_below_base(soil: Soil, D: float, influence_depth: float) -> float:
    """Peso volúmico efectivo médio no intervalo [D, D+influence_depth]."""
    z1 = D
    z2 = D + max(influence_depth, 1e-6)
    zw = soil.water_table_depth
    if zw <= z1:
        return soil.gamma_sat - soil.gamma_water
    if zw >= z2:
        return soil.gamma_unsat
    upper = soil.gamma_unsat * (zw - z1)
    lower = (soil.gamma_sat - soil.gamma_water) * (z2 - zw)
    return (upper + lower) / (z2 - z1)


def foundation_distributed_load(geo: Geometry) -> Tuple[float, float, float]:
    cover_height = max(0.0, geo.D - geo.h)
    w_footing = geo.gamma_concrete * geo.h
    w_backfill = geo.gamma_backfill * cover_height
    return w_footing, w_backfill, w_footing + w_backfill




def dead_factor_for_combination(combination: str) -> float:
    """Factor das cargas permanentes distribuídas da própria fundação.

    Para a capacidade de carga/contacto: C1 usa A1 (1,35 desfavorável), C2 usa
    A2 (1,0); em ELS é 1,0. Para o deslizamento, em que o peso é favorável, o
    chamador deve usar 1,0.
    """
    return 1.35 if combination == "C1" else 1.0


def effective_dimensions(V: float, Mx: float, My: float, B: float, L: float) -> Dict[str, float]:
    if V <= 0:
        raise CalculationError("A carga vertical de cálculo não é de compressão.")
    ex = My / V
    ey = Mx / V
    Be = B - 2.0 * abs(ex)
    Le = L - 2.0 * abs(ey)
    if Be <= 0.0 or Le <= 0.0:
        raise CalculationError("Área efectiva nula: resultante fora da base.")
    # O Anexo D usa B' como a menor dimensão efectiva.
    if Be <= Le:
        Bp, Lp = Be, Le
        H_B, H_L = None, None
        swapped = False
    else:
        Bp, Lp = Le, Be
        swapped = True
    return {"ex": ex, "ey": ey, "Be_x": Be, "Le_y": Le, "Bp": Bp, "Lp": Lp, "Aeff": Be * Le, "swapped": swapped}


def _horizontal_components_short_long(Hx: float, Hy: float, swapped: bool) -> Tuple[float, float]:
    # Se B' corresponde a x: H_B=Hx, H_L=Hy. Se houve rotação: troca.
    return (abs(Hy), abs(Hx)) if swapped else (abs(Hx), abs(Hy))






# -----------------------------------------------------------------------------
# Motor EC2
# -----------------------------------------------------------------------------


def concrete_properties(mat: Materials) -> Dict[str, float]:
    fck = mat.fck
    if fck <= 50.0:
        fctm = 0.30 * fck ** (2.0 / 3.0)
        lam, eta = 0.8, 1.0
    else:
        fcm = fck + 8.0
        fctm = 2.12 * math.log(1.0 + fcm / 10.0)
        lam = 0.8 - (fck - 50.0) / 400.0
        eta = 1.0 - (fck - 50.0) / 200.0
    fcm = fck + 8.0
    Ecm = 22.0 * (fcm / 10.0) ** 0.3 * 1000.0
    fcd = mat.alpha_cc * fck / mat.gamma_c
    fyd = mat.fyk / mat.gamma_s
    fctk005 = 0.7 * fctm
    fctd = fctk005 / mat.gamma_c
    return {"fctm": fctm, "fcd": fcd, "fyd": fyd, "fctd": fctd, "lambda": lam, "eta": eta, "Ecm": Ecm}


def punching_vrdmax(mat: Materials) -> float:
    """EC2 6.4.5(3), AC:2012 correction 95: 0.4 nu fcd [MPa]."""
    return .4 * .6 * (1.0-mat.fck/250.0) * concrete_properties(mat)["fcd"]


def punching_u0(b: float, l: float, d: float, gaps, shape: str, physical_u: float) -> float:
    """EC2 6.53, rectangular loaded areas exactly at free edges.

    gaps ordered -X,+X,-Y,+Y. For arbitrary cut contours keep the
    physical length; the design method for those contours remains pending.
    """
    if shape != 'rectangular':
        return physical_u
    sides=[i for i,g in enumerate(gaps) if abs(g)<=1e-8]
    if len(sides)==1:
        parallel,normal=(l,b) if sides[0]<2 else (b,l)
        return min(physical_u,parallel+min(3*d,2*normal))
    if len(sides)==2 and (sides[0]<2)!=(sides[1]<2):
        return min(physical_u,3*d,b+l)
    return physical_u


def effective_depth_mm(geo: Geometry, layer: int = 1) -> float:
    phi = geo.nominal_bar_diameter_mm
    d = geo.h * 1000.0 - geo.c_nom * 1000.0 - phi / 2.0
    if layer == 2:
        d -= phi
    if d <= 0:
        raise CalculationError("Altura útil não positiva. Rever h, recobrimento e diâmetro.")
    return d






def pressure_function(contact: ContactResult, dead_area_load: float) -> Callable[[np.ndarray, np.ndarray], np.ndarray]:
    return lambda x, y: contact.pressure(x, y) - dead_area_load


def column_edge_distances(geo: Geometry) -> Dict[str, float]:
    """Balanços livres medidos da FACE do pilar até aos quatro bordos [m].

    Coordenadas x/y do CENTRO do pilar medidas desde o centro da sapata.
    Uma distância nula representa um pilar encostado ao bordo, não fora da base.
    """
    width_y = geo.bx if geo.column_shape == "circular" else geo.ly
    return {
        "left": geo.B / 2 + geo.column_offset_x - geo.bx / 2,
        "right": geo.B / 2 - geo.column_offset_x - geo.bx / 2,
        "bottom": geo.L / 2 + geo.column_offset_y - width_y / 2,
        "top": geo.L / 2 - geo.column_offset_y - width_y / 2,
    }


def column_offset_at_edge(geo: Geometry, edge: str) -> Tuple[float, float]:
    """Centra o pilar na direção transversal ao bordo e encosta uma face."""
    dims_y = geo.bx if geo.column_shape == "circular" else geo.ly
    if geo.bx <= 0 or dims_y <= 0 or geo.B <= 0 or geo.L <= 0:
        raise CalculationError("Defina dimensões positivas para a sapata e para o pilar.")
    if geo.bx > geo.B + 1e-10 or dims_y > geo.L + 1e-10:
        raise CalculationError("O pilar é maior do que a base da sapata.")
    candidates = {
        "center": (0.0, 0.0),
        "left": (-(geo.B - geo.bx) / 2, 0.0),
        "right": ((geo.B - geo.bx) / 2, 0.0),
        "bottom": (0.0, -(geo.L - dims_y) / 2),
        "top": (0.0, (geo.L - dims_y) / 2),
        "bottom_left": (-(geo.B-geo.bx)/2, -(geo.L-dims_y)/2),
        "bottom_right": ((geo.B-geo.bx)/2, -(geo.L-dims_y)/2),
        "top_left": (-(geo.B-geo.bx)/2, (geo.L-dims_y)/2),
        "top_right": ((geo.B-geo.bx)/2, (geo.L-dims_y)/2),
    }
    if edge not in candidates:
        raise CalculationError(f"Bordo desconhecido: {edge}")
    return candidates[edge]


@dataclass(frozen=True)
class ColumnPositionConstraint:
    """Posição do pilar referida à implantação INICIAL da sapata.

    center: fixa a coordenada do centro relativamente ao centro da base.
    left/right/bottom/top: fixa a distância livre (>=0) da face do pilar ao bordo.
    O modo auto fixa um bordo SOMENTE quando há contacto geométrico (<0,1 mm).
    A referência é capturada UMA ÚNICA VEZ, antes de qualquer crescimento de B/L.
    """
    reference_x: str
    reference_y: str
    value_x_m: float
    value_y_m: float


def capture_column_position(geo: Geometry, tolerance_m: float = 1e-4) -> ColumnPositionConstraint:
    if geo.position_reference_x not in ("auto", "center", "left", "right"):
        raise CalculationError(f"Referência de implantação X inválida: {geo.position_reference_x}.")
    if geo.position_reference_y not in ("auto", "center", "bottom", "top"):
        raise CalculationError(f"Referência de implantação Y inválida: {geo.position_reference_y}.")
    distances = column_edge_distances(geo)
    if any(d < -1e-9 for d in distances.values()):
        raise CalculationError("O pilar ultrapassa os limites da sapata antes de redimensionar.")
    ref_x, ref_y = geo.position_reference_x, geo.position_reference_y
    if ref_x == "auto":
        ref_x = "left" if abs(distances["left"]) <= tolerance_m else ("right" if abs(distances["right"]) <= tolerance_m else "center")
    if ref_y == "auto":
        ref_y = "bottom" if abs(distances["bottom"]) <= tolerance_m else ("top" if abs(distances["top"]) <= tolerance_m else "center")
    val_x = geo.column_offset_x if ref_x == "center" else distances[ref_x]
    val_y = geo.column_offset_y if ref_y == "center" else distances[ref_y]
    return ColumnPositionConstraint(ref_x, ref_y, val_x, val_y)


def apply_column_position(geo: Geometry, constraint: ColumnPositionConstraint) -> None:
    """Atualiza eX/eY quando B/L mudam, sem deslocar as faces ancoradas."""
    width_y = geo.bx if geo.column_shape == "circular" else geo.ly
    if constraint.reference_x == "left":
        geo.column_offset_x = -geo.B / 2 + geo.bx / 2 + constraint.value_x_m
    elif constraint.reference_x == "right":
        geo.column_offset_x = geo.B / 2 - geo.bx / 2 - constraint.value_x_m
    else:
        geo.column_offset_x = constraint.value_x_m
    if constraint.reference_y == "bottom":
        geo.column_offset_y = -geo.L / 2 + width_y / 2 + constraint.value_y_m
    elif constraint.reference_y == "top":
        geo.column_offset_y = geo.L / 2 - width_y / 2 - constraint.value_y_m
    else:
        geo.column_offset_y = constraint.value_y_m
    if any(d < -1e-8 for d in column_edge_distances(geo).values()):
        raise CalculationError("A nova planta não permite manter a implantação fixa do pilar.")


def position_constraint_label(geo: Geometry) -> str:
    c = capture_column_position(geo)
    names = {"center": "centro (e constante)", "left": "bordo esquerdo (folga constante)",
             "right": "bordo direito (folga constante)", "bottom": "bordo inferior (folga constante)",
             "top": "bordo superior (folga constante)"}
    return f"X: {names[c.reference_x]} / Y: {names[c.reference_y]}"


def _column_faces(geo: Geometry) -> Dict[str, float]:
    x0, y0 = geo.column_offset_x, geo.column_offset_y
    width_y = geo.bx if geo.column_shape == "circular" else geo.ly
    return {"left": x0 - geo.bx / 2.0, "right": x0 + geo.bx / 2.0, "bottom": y0 - width_y / 2.0, "top": y0 + width_y / 2.0}




def shear_resistance_vrdc(As_mm2_m: float, d_mm: float, mat: Materials) -> Tuple[float, float, float]:
    b = 1000.0
    rho = min(0.02, As_mm2_m / (b * d_mm))
    k = min(2.0, 1.0 + math.sqrt(200.0 / d_mm))
    CRdc = 0.18 / mat.gamma_c
    vmin = 0.035 * k**1.5 * math.sqrt(mat.fck)
    vrdc = max(CRdc * k * (100.0 * rho * mat.fck) ** (1.0 / 3.0), vmin)
    VRdc_kN_m = vrdc * b * d_mm / 1000.0
    return VRdc_kN_m, vrdc, rho








def anchorage_check(rebar: Reinforcement, geo: Geometry, mat: Materials, direction: str) -> Dict[str, float]:
    props = concrete_properties(mat)
    phi = float(rebar.diameter_mm)
    eta1 = 1.0  # boas condições de aderência na armadura inferior
    eta2 = 1.0 if phi <= 32.0 else (132.0 - phi) / 100.0
    fbd = 2.25 * eta1 * eta2 * props["fctd"]
    sigma_sd = props["fyd"] * min(1.0, rebar.As_required_mm2_per_m / max(rebar.As_provided_mm2_per_m, EPS))
    lb_rqd = phi * sigma_sd / (4.0 * fbd)
    lbd = max(lb_rqd, 0.3 * lb_rqd, 10.0 * phi, 100.0)
    projection = (geo.B - geo.bx) / 2.0 if direction == "x" else (geo.L - (geo.bx if geo.column_shape == "circular" else geo.ly)) / 2.0
    available = max(0.0, (projection - geo.c_nom) * 1000.0)
    return {"fbd_MPa": fbd, "sigma_sd_MPa": sigma_sd, "lb_rqd_mm": lb_rqd, "lbd_mm": lbd, "available_mm": available, "utilization": lbd / available if available > EPS else math.inf}


# -----------------------------------------------------------------------------
# Assentamentos
# -----------------------------------------------------------------------------




# -----------------------------------------------------------------------------
# Cálculo global
# -----------------------------------------------------------------------------








