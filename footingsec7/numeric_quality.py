"""Auditoria de coerência dimensional e equilíbrio dos resultados da sapata.

Não cria novos critérios regulamentares. Estas são condições físicas NECESSÁRIAS
para aceitar os números apresentados ao projetista, não suficiência EC7/EC2.
"""
from __future__ import annotations

from math import isfinite
from typing import Any

from .data import CalculationResult


def audit_numeric_quality(result: CalculationResult) -> dict[str, Any]:
    """Devolve diagnósticos independentes, sem modificar o cálculo nem o JSON."""
    g = result.project.geometry
    base_area = float(g.B) * float(g.L)
    defects: list[str] = []
    contacts: list[dict[str, Any]] = []

    for key, contact in result.contacts.items():
        v, area, qmax = float(contact.V), float(contact.contact_area), float(contact.q_max)
        data = {"case": key, "V_kN": v, "A_base_m2": base_area,
                "A_contact_m2": area, "q_max_kPa": qmax,
                "q_mean_base_kPa": v / base_area if base_area > 0 else None,
                "q_mean_contact_kPa": v / area if area > 0 else None,
                "ex_m": float(contact.centroid_x_m), "ey_m": float(contact.centroid_y_m)}
        contacts.append(data)
        scale = max(1.0, abs(v), abs(v / max(base_area, 1.0e-9)))
        if not all(isfinite(x) for x in (v, area, qmax, contact.contact_ratio,
                                        contact.centroid_x_m, contact.centroid_y_m)):
            defects.append(f"{key}: contacto com valores não finitos.")
            continue
        if v <= 0 or area <= 0 or area > base_area * (1 + 1e-7):
            defects.append(f"{key}: área comprimida ou resultante vertical fisicamente impossível.")
            continue
        if abs(contact.contact_ratio - area / base_area) > 1e-6:
            defects.append(f"{key}: fração de contacto incompatível com a área comprimida.")
        if qmax + max(1.0e-5, 1.0e-6 * scale) < v / area:
            defects.append(f"{key}: qmax inferior à pressão média na região comprimida.")
        if abs(contact.centroid_x_m - contact.My / v) > max(1.0e-6, 1.0e-6 * g.B):
            defects.append(f"{key}: excentricidade X incompatível com My/V.")
        if abs(contact.centroid_y_m - contact.Mx / v) > max(1.0e-6, 1.0e-6 * g.L):
            defects.append(f"{key}: excentricidade Y incompatível com Mx/V.")
        if abs(contact.centroid_x_m) > g.B / 2 + 1e-6 or abs(contact.centroid_y_m) > g.L / 2 + 1e-6:
            defects.append(f"{key}: resultante fora da geometria da base.")
        for corner, pressure in contact.q_corners.items():
            if not isfinite(pressure) or pressure < -1e-9 or pressure > qmax + max(1e-5, 1e-6 * qmax):
                defects.append(f"{key}: tensão no vértice {corner} incompatível com qmax.")

    for bearing in result.bearing:
        try:
            V, Rd, ratio = (float(bearing[n]) for n in ("Vd", "Rd", "utilization"))
            if not all(isfinite(v) for v in (V, Rd, ratio)) or Rd <= 0:
                defects.append(f"GEO {bearing.get('combination', '?')}: resistência não finita/inválida.")
            elif abs(ratio - V / Rd) > 1e-6 * max(1, abs(ratio)):
                defects.append(f"GEO {bearing.get('combination', '?')}: utilização diferente de Ed/Rd.")
            elif ratio > 1 + 1e-8 and bearing.get("status") == "OK":
                defects.append(f"GEO {bearing.get('combination', '?')}: estado OK apesar de Ed/Rd>1.")
        except (ValueError, TypeError, KeyError):
            defects.append("GEO: registo de resistência incompleto.")

    for key, rebar in result.reinforcement.items():
        if not all(isfinite(float(v)) for v in (rebar.As_design_mm2_per_m,
                    rebar.As_provided_mm2_per_m, rebar.d_mm, rebar.MEd_kNm_per_m)):
            defects.append(f"Armadura {key}: valor não finito.")
        elif rebar.As_provided_mm2_per_m + 1e-6 < rebar.As_design_mm2_per_m:
            defects.append(f"Armadura {key}: As,prov inferior à necessária.")
        if not (0 < rebar.d_mm < 1000 * g.h):
            defects.append(f"Armadura {key}: altura útil fora da espessura da fundação.")

    for check in result.checks:
        if check.status == "OK" and not isfinite(float(check.utilization)):
            defects.append(f"Verificação {check.name}: estado OK com utilização não finita.")

    return {"status": "INCONSISTENTE" if defects else "COERENTE — NÃO APROVAÇÃO EC7/EC2",
            "checks": len(result.checks), "contacts": contacts, "errors": defects}
