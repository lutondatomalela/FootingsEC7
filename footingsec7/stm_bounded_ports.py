"""Bounded, explicit-direction FE/STM interface-force reconstruction (diagnostic only).

For each physical face, find non-negative force magnitudes in independently
specified directions and bounded by independently specified maximums. Match
all six FE resultant components; never infer the directions or capacities from
an FE resultant, and never use the reconstruction as EC2 qualification.

Units: m, kN, kNm. FE volume must be one of the discrete, unqualified control
volumes from network_local_volumes.py.
"""
from __future__ import annotations
from dataclasses import asdict, dataclass
from collections.abc import Mapping
from math import isfinite
from typing import Sequence

import numpy as np
from scipy.optimize import linprog

from .stm_spatial import STMNode3D
from .stm_boundary_ports import audit_volume_stm_ports

_SIDES = ('x-', 'x+', 'y-', 'y+')


@dataclass(frozen=True)
class BoundedPortCandidate:
    """A position and force direction justified *independently* of FE output.

    max_force_kN is a physical upper limit for the nominated force path, not
    an assumed material resistance or a value inferred from the target wrench.
    """
    name: str
    x_m: float
    y_m: float
    z_m: float
    direction_xyz: tuple[float, float, float]
    max_force_kN: float
    evidence: str


@dataclass(frozen=True)
class BoundedPortReview:
    status: str
    volume_name: str
    sign_convention: str
    physical_reference: str
    ports: tuple[dict, ...]
    interface_audit: dict | None
    blockers: tuple[str, ...]
    ec2_design_eligibility: str = 'NÃO'
    cautions: tuple[str, ...] = (
        'É uma decomposição ESTÁTICA admissível em direções e capacidades declaradas, não um campo contínuo de tensões.',
        'Os limites e as direções são hipóteses externas; a solução de otimização não demonstra a sua validade física.',
        'Exige-se verificação independente de escoras, nós, tirantes, fendilhação, amarrações, GEO e ELS.',
        'Nenhum resultado deste módulo desbloqueia dimensionamento EC2.',
    )

    def to_dict(self):
        return asdict(self)


def _real(value, label, *, positive=False):
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not isfinite(value):
        raise ValueError(f'Portas STM: {label} exige valor numérico finito.')
    if positive and value <= 0:
        raise ValueError(f'Portas STM: {label} exige valor positivo.')
    return float(value)


def _vec(raw, size, label):
    if not isinstance(raw, (tuple, list)) or len(raw) != size:
        raise ValueError(f'Portas STM: {label} exige {size} componentes.')
    return np.array([_real(v, label) for v in raw], dtype=float)


def parse_port_candidates(data: Mapping[str, Sequence[dict]]) -> dict[str, tuple[BoundedPortCandidate, ...]]:
    """Strict JSON parser: no implicit directions, capacities or evidence."""
    if not isinstance(data, Mapping) or set(data) != set(_SIDES):
        raise ValueError('Portas STM: são obrigatórias as quatro faces x-, x+, y- e y+.')
    parsed = {}
    for side in _SIDES:
        rows = data[side]
        if not isinstance(rows, (list, tuple)):
            raise ValueError(f'Portas STM: lista de candidatos inválida em {side}.')
        parsed[side] = tuple(BoundedPortCandidate(**r) for r in rows)
    return parsed


def reconstruct_bounded_ports(volume: Mapping,
                              candidates: Mapping[str, Sequence[BoundedPortCandidate]], *,
                              sign_convention: str, physical_reference: str,
                              relative_tolerance: float = 1e-5,
                              geometry_tolerance_m: float = 1e-6) -> BoundedPortReview:
    """Minimise peak candidate utilisation under six exact linear balances.

    Each candidate transmits F_i = a_i * u_i, 0 <= a_i <= max_i. The six rows
    are [F; (r-r0) cross F]. linprog minimises t with a_i <= t * max_i.
    Ranks/underdetermination are reported, never silently used to certify EC2.
    """
    if sign_convention not in ('as_extracted', 'on_other_subdomain'):
        raise ValueError('Portas STM: convenção de sinal explícita obrigatória.')
    if not isinstance(physical_reference, str) or len(physical_reference.strip()) < 8:
        raise ValueError('Portas STM: referência física independente obrigatória.')
    tol = _real(relative_tolerance, 'tolerância relativa', positive=True)
    geo_tol = _real(geometry_tolerance_m, 'tolerância geométrica', positive=True)
    if tol > 0.001 or geo_tol > 0.001:
        raise ValueError('Portas STM: tolerância excessiva.')
    if not isinstance(volume, Mapping):
        raise ValueError('Portas STM: volume inválido.')
    bounds = _vec(volume.get('bounds_m'), 4, 'limites do volume')
    origin = _vec(volume.get('origin_xyz_m'), 3, 'origem')
    if not bounds[0] < bounds[1] or not bounds[2] < bounds[3]:
        raise ValueError('Portas STM: limites do volume invertidos.')
    if not isinstance(candidates, Mapping) or set(candidates) != set(_SIDES):
        raise ValueError('Portas STM: quatro faces obrigatórias.')
    faces = volume.get('sides')
    if not isinstance(faces, list) or len(faces) != 4 or any(not isinstance(s, Mapping) for s in faces):
        raise ValueError('Portas STM: volume sem quatro resultantes físicas.')
    try:
        face_by_name = {s['side']: s for s in faces}
    except KeyError as exc:
        raise ValueError('Portas STM: face sem identificador.') from exc
    if set(face_by_name) != set(_SIDES):
        raise ValueError('Portas STM: faces ausentes ou repetidas.')
    if volume.get('ec2_design_eligibility') != 'NÃO':
        raise ValueError('Portas STM: entrada deve ser volume FE não qualificado.')
    if not isinstance(volume.get('name'), str) or not volume['name'].strip():
        raise ValueError('Portas STM: nome do volume obrigatório.')
    sign = 1. if sign_convention == 'as_extracted' else -1.
    port_audits = []
    blockers = []
    assigned: dict[str, tuple[STMNode3D, ...]] = {}
    seen = set()
    for side in _SIDES:
        rows = candidates[side]
        if not isinstance(rows, (list, tuple)) or not (1 <= len(rows) <= 100):
            raise ValueError(f'Portas STM: {side} exige entre 1 e 100 candidatos.')
        cols, caps, names, xyzs = [], [], [], []
        for c in rows:
            if not isinstance(c, BoundedPortCandidate):
                raise ValueError('Portas STM: usar candidatos explicitamente tipificados.')
            if not isinstance(c.name, str) or not c.name.strip() or c.name in seen:
                raise ValueError('Portas STM: nomes de nós vazios/duplicados.')
            seen.add(c.name)
            if not isinstance(c.evidence, str) or len(c.evidence.strip()) < 8:
                raise ValueError('Portas STM: justificações físicas obrigatórias por candidato.')
            xyz = np.array([_real(c.x_m,'x'), _real(c.y_m,'y'), _real(c.z_m,'z')])
            coord = xyz[0] if side.startswith('x') else xyz[1]
            target = bounds[0] if side == 'x-' else bounds[1] if side == 'x+' else bounds[2] if side == 'y-' else bounds[3]
            other = xyz[1] if side.startswith('x') else xyz[0]
            min_other, max_other = (bounds[2],bounds[3]) if side.startswith('x') else (bounds[0],bounds[1])
            if abs(coord-target)>geo_tol or not min_other-geo_tol<=other<=max_other+geo_tol:
                raise ValueError(f'Portas STM: candidato {c.name} fora da face {side}.')
            direction = _vec(c.direction_xyz,3,'direção')
            norm = np.linalg.norm(direction)
            if not 0.999999 <= norm <= 1.000001:
                raise ValueError(f'Portas STM: direção de {c.name} deve ser unitária.')
            max_force = _real(c.max_force_kN,'limite físico da força',positive=True)
            force = direction / norm
            cols.append(np.r_[force, np.cross(xyz-origin,force)])
            caps.append(max_force)
            xyzs.append(xyz)
            names.append(c.name)
        A = np.column_stack(cols)
        caps_array = np.array(caps)
        target_wrench = sign * _vec(face_by_name[side].get('global_resultant_6d'),6,'torsor físico da face')
        n = len(rows)
        # Equalities are kept in physical units. The solver's absolute residual
        # is independently checked; linprog success alone is not a pass.
        A_eq = np.c_[A, np.zeros(6)]
        A_ub = np.c_[np.eye(n), -caps_array]
        res = linprog(np.r_[np.zeros(n),1.],A_ub=A_ub,b_ub=np.zeros(n),
                      A_eq=A_eq,b_eq=target_wrench,bounds=[(0.,cap) for cap in caps]+[(0.,1.)],
                      method='highs',options={'primal_feasibility_tolerance':1e-9,
                                             'dual_feasibility_tolerance':1e-9})
        rank = int(np.linalg.matrix_rank(A,tol=1e-10))
        if not res.success or res.x is None:
            blockers.append(f'{side}: distribuição não admissível com as direções e limites declarados.')
            port_audits.append(dict(side=side, feasible=False, rank=rank, unknowns=n,
                                    target_6d=target_wrench.tolist(),
                                    reason=str(res.message), ec2_design_eligibility='NÃO'))
            continue
        amps = np.asarray(res.x[:n])
        residual = A@amps-target_wrench
        comp_tol = np.maximum(1e-6,tol*np.maximum(1.,np.abs(target_wrench)))
        if np.any(np.abs(residual)>comp_tol) or np.any(amps< -1e-7) or np.any(amps>caps_array+1e-7):
            blockers.append(f'{side}: resíduos 6D ou limites das forças excedidos.')
        nodes = tuple(STMNode3D(names[i],*map(float,xyzs[i]),
                    *map(float,amps[i]*cols[i][:3])) for i in range(n))
        assigned[side] = nodes
        port_audits.append(dict(side=side,feasible=bool(np.all(np.abs(residual)<=comp_tol)),
                                rank=rank,unknowns=n,algebraic_nullity=n-rank,
                                target_6d=target_wrench.tolist(),residual_6d=residual.tolist(),
                                max_utilisation=float(max(amps/caps_array)),
                                candidates=[dict(name=names[i],amplitude_kN=float(amps[i]),
                                      utilisation=float(amps[i]/caps[i]),
                                      force_xyz_kN=[float(q) for q in amps[i]*cols[i][:3]],
                                      evidence=rows[i].evidence) for i in range(n)],
                                ec2_design_eligibility='NÃO'))
    transfer = None
    if len(assigned)==4 and not blockers:
        audit = audit_volume_stm_ports(volume,assigned,sign_convention=sign_convention,
                        physical_reference=physical_reference,relative_tolerance=tol,
                        boundary_tolerance_m=geo_tol)
        transfer = audit.to_dict()
        blockers.extend(audit.blockers)
    else:
        blockers.append('Equivalência completa entre as quatro interfaces não demonstrada.')
    return BoundedPortReview(
        status=('DECOMPOSIÇÃO DISCRETA VIÁVEL — SEM QUALIFICAÇÃO EC2' if not blockers
                else 'BLOQUEADA — DISTRIBUIÇÃO DE FORÇAS NÃO DEMONSTRADA'),
        volume_name=volume['name'], sign_convention=sign_convention,
        physical_reference=physical_reference,ports=tuple(port_audits),
        interface_audit=transfer,blockers=tuple(blockers))
