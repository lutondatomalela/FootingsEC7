"""Projeto genérico: arquivo de ações lineares e distribuição por polilinhas confirmadas.

Uma ação em kN/m só é integrada após confirmar os comprimentos tributários.
Nas extremidades da polilinha aberta assumimos que o limite físico coincide com
os nós extremos; a hipótese é exibida antes da aplicação, nunca inferida silenciosamente.
"""
from __future__ import annotations
from dataclasses import asdict
from math import hypot, isfinite
from .linear_reactions import LinearReaction, LinearReactionCatalog, convert_line_case
from .inputs import parse_case_spec
from .extended import WallSegment

class LinearWorkflowError(ValueError):
    pass


def catalog_to_dict(catalog: LinearReactionCatalog) -> dict:
    return {"source": catalog.source, "rows": [asdict(r) for r in catalog.rows],
            "skipped": catalog.skipped, "all_cases": sorted(catalog.all_cases)}


def catalog_from_dict(value: dict | None) -> LinearReactionCatalog:
    data = value or {}
    if not isinstance(data, dict):
        raise LinearWorkflowError("Arquivo de reações lineares inválido.")
    obj = LinearReactionCatalog(source=str(data.get("source", "")))
    obj.rows = [LinearReaction(**row) for row in data.get("rows", [])]
    obj.skipped = {str(k): list(v) for k, v in (data.get("skipped") or {}).items()}
    obj.all_cases = {str(c) for c in data.get("all_cases", [])} | {r.case for r in obj.rows}
    return obj


def case_classes(sls_c: str, sls_f: str, sls_qp: str, elu: str, available: set[str]) -> dict[str, str]:
    groups = (("ELS_C", sls_c), ("ELS_F", sls_f), ("ELS_QP", sls_qp), ("ELU", elu))
    out = {}
    for kind, spec in groups:
        for case in parse_case_spec(spec):
            if case not in available:
                raise LinearWorkflowError(f"Combinação {case} não existe no ficheiro linear ({kind}).")
            if case in out:
                raise LinearWorkflowError(f"Combinação {case} classificada em {out[case]} e {kind}; escolha um único tipo.")
            out[case] = kind
    return out


def _xy(coords: dict, node: str) -> tuple[float, float, float | None]:
    if node not in coords:
        raise LinearWorkflowError(f"Nó {node}: coordenadas XY em falta; importe o ficheiro de nós na aba Ações.")
    v = coords[node]
    try:
        x, y = float(v["x"]), float(v["y"])
        z = float(v["z"]) if v.get("z") is not None else None
    except (ValueError, TypeError, KeyError) as exc:
        raise LinearWorkflowError(f"Nó {node}: coordenadas incompletas ou inválidas.") from exc
    if not all(isfinite(z) for z in (x, y)):
        raise LinearWorkflowError(f"Nó {node}: coordenadas não finitas.")
    return x, y, z


def make_tributary_walls(paths: list[dict], coords: dict, *, thickness: float,
                         center: tuple[float, float] | None = None) -> tuple[list[WallSegment], tuple[float, float], dict[str, float]]:
    """Divide cada aresta em metades, atribuídas aos IDs adjacentes.

    Conserva as mudanças de direção: os nós de canto recebem DUAS parcelas,
    em vez de uma falsa corda reta entre os pontos médios. Não adiciona
    comprimentos além dos nós extremos de caminhos abertos.
    """
    if not isfinite(thickness) or thickness <= 0:
        raise LinearWorkflowError("A espessura da parede deve ser positiva.")
    if not paths:
        raise LinearWorkflowError("Trace pelo menos uma polilinha com dois ou mais nós.")
    seen = set()
    for path in paths:
        ids = [str(n) for n in path.get("nodes", [])]
        if len(ids) < 2 or len(set(ids)) != len(ids):
            raise LinearWorkflowError("Cada polilinha precisa de dois ou mais nós distintos.")
        repeated = seen.intersection(ids)
        if repeated:
            raise LinearWorkflowError("Nó repetido em polilinhas diferentes: " + ", ".join(sorted(repeated)) +
                                      ". Divida a repartição tributária de forma explícita antes de aplicar.")
        seen.update(ids)
        if path.get("closed") and len(ids) < 3:
            raise LinearWorkflowError("Para fechar um contorno são necessários pelo menos três nós.")
    positions = {n: _xy(coords, n) for n in seen}
    if center is None:
        xmin, xmax = min(p[0] for p in positions.values()), max(p[0] for p in positions.values())
        ymin, ymax = min(p[1] for p in positions.values()), max(p[1] for p in positions.values())
        center = ((xmin + xmax) / 2, (ymin + ymax) / 2)
    if not all(isfinite(c) for c in center):
        raise LinearWorkflowError("Origem local inválida.")
    walls = []
    lengths = {n: 0.0 for n in seen}
    for path in paths:
        ids = [str(n) for n in path["nodes"]]
        ordered = list(zip(ids, ids[1:] + ids[:1] if path.get("closed") else ids[1:]))
        heights = [positions[n][2] for n in ids if positions[n][2] is not None]
        if heights and max(heights) - min(heights) > 0.05:
            raise LinearWorkflowError("A polilinha mistura nós de cotas diferentes (>5 cm).")
        for a, b in ordered:
            ax, ay, _ = positions[a]; bx, by, _ = positions[b]
            length = hypot(bx-ax, by-ay)
            if length <= 1e-6:
                raise LinearWorkflowError(f"Nós {a} e {b} coincidentes: troço inválido.")
            mx, my = (ax+bx)/2, (ay+by)/2
            for node, p, q in ((a, (ax, ay), (mx, my)), (b, (mx, my), (bx, by))):
                walls.append(WallSegment(p[0]-center[0],p[1]-center[1],q[0]-center[0],q[1]-center[1],thickness,node))
                lengths[node] += length/2
    return walls, center, lengths


def build_mapped_actions(catalog: LinearReactionCatalog, paths: list[dict], coords: dict,
                         sls_c: str, sls_f: str, sls_qp: str, elu: str,
                         *, thickness: float, center: tuple[float, float] | None = None,
                         compression_positive: bool = True, invert_transverse: bool = False,
                         exclude_unclassified: bool = False):
    walls, origin, lengths = make_tributary_walls(paths, coords, thickness=thickness, center=center)
    missing = [n for n in lengths if n not in catalog.eligible]
    if missing:
        raise LinearWorkflowError("IDs com ações lineares incompletas/ausentes: " + ", ".join(sorted(missing)))
    types = case_classes(sls_c,sls_f,sls_qp,elu,catalog.all_cases)
    unclassified = catalog.all_cases.difference(types)
    if unclassified and not exclude_unclassified:
        raise LinearWorkflowError("Existem combinações por classificar: " + ", ".join(sorted(unclassified)[:12]) +
                                  ". Classifique-as na aba Ações ou confirme a exclusão explícita das restantes.")
    if not types or not any(k == 'ELU' for k in types.values()):
        raise LinearWorkflowError('Indique as combinações ELU que devem ser utilizadas.')
    results = {}
    for node in lengths:
        results[node] = [convert_line_case(r, types[r.case], compression_positive, invert_transverse)
                         for r in catalog.eligible[node] if r.case in types]
    return walls, origin, lengths, results, types
