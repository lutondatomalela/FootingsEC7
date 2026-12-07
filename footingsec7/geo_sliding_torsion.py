"""Auditoria H–Mz da interface de duas sapatas: CONDIÇÕES NECESSÁRIAS.

Não é uma verificação GEO regulamentar. Os valores resistentes obtidos são
LIMITES SUPERIORES pela desigualdade triangular do atrito local. Uma relação
abaixo de 1 em ambos os limites NÃO demonstra que exista distribuição de
forças tangenciais estática e cinemáticamente admissível, nem mobilização de
resistência. A reação de atrito do OpenSees é resposta do modelo de contacto,
não resistência geotécnica certificada.

Os esforços Mz são relativos ao centróide NORMAL do contacto, não ao centro
geométrico da sapata; desse modo a comparação não depende da origem XY.
"""
from __future__ import annotations

from dataclasses import dataclass
from math import atan, hypot, isfinite, radians, tan
from typing import Any

from .opensees_3d import Mesh3D, OpenSees3DResult
from .geo_sliding_interaction import FrictionInteraction, solve_friction_interaction


@dataclass(frozen=True)
class SlidingTorsionScreen:
    pad_index: int | None  # None = conjunto
    combination: str
    condition: str
    normal_kN: float
    shear_kN: float
    torsion_kNm: float
    friction_upper_kN: float
    torsion_upper_kNm: float
    eta_H_lower_bound: float | None
    eta_Mz_lower_bound: float | None
    status: str
    note: str
    interaction: FrictionInteraction | None = None


def _finite(value: Any) -> float:
    v = float(value)
    if not isfinite(v):
        raise ValueError('Campo não finito da auditoria H–Mz.')
    return v


def _coefficient(soil: Any, combination: str, condition: str) -> tuple[float | None, float | None, str]:
    """Devolve tan(delta_d) ou cu,d e o motivo de cada domínio.

    Mesmo tratamento conservador de phi/cu que sliding_screen v1.34;
    não atribui fator de resistência global nem prova DA1 independente.
    """
    if combination not in ('C1', 'C2'):
        raise ValueError('Exige-se ELU C1/C2.')
    if getattr(soil, 'geotechnical_input_mode', 'parameters') != 'parameters':
        raise ValueError('Parâmetros de resistência GEO indisponíveis.')
    if condition == 'drained':
        phi = _finite(soil.phi_k_deg)
        fraction = _finite(soil.interface_delta_ratio)
        if not (0 < phi < 89 and 0 <= fraction <= 1):
            raise ValueError('φ e δ/φ fora do domínio.')
        phi_d = atan(tan(radians(phi)) / (1.25 if combination == 'C2' else 1.))
        return tan(phi_d * fraction), None, 'Atrito de interface δd; sem resistência passiva.'
    if condition == 'undrained':
        cu = _finite(soil.cu_k)
        if cu <= 0:
            raise ValueError('cu,k inválido.')
        return None, cu / (1.40 if combination == 'C2' else 1.), 'Aderência cu,d; contacto sem tração.'
    raise ValueError('Condição de drenagem desconhecida.')


def audit_sliding_torsion(mesh: Mesh3D, result: OpenSees3DResult,
                          soil: Any, *, combination: str,
                          condition: str, embedment_m: float = 0.) -> tuple[SlidingTorsionScreen, ...]:
    """Valida toda a malha e reconstitui H/Mz; devolve 2 sapatas + conjunto.

    Levanta ValueError quando dados faltam ou estão inconsistentes. O chamador
    DEVE marcar a triagem como indisponível, nunca preencher valores fictícios.
    """
    if not result.executed or not result.ground_shear_nodes or not result.pad_ground_wrenches:
        raise ValueError('Campo nodal tangencial ou resultantes das sapatas indisponíveis.')
    if len(result.mesh_data) != len(mesh.nodes):
        raise ValueError('Campo nodal normal incompleto.')
    node_map = {n.tag: n for n in mesh.nodes}
    if len(node_map) != len(mesh.nodes):
        raise ValueError('Etiquetas da malha duplicadas.')
    shear = {}
    for tag, fx, fy in result.ground_shear_nodes:
        if tag not in node_map or tag in shear:
            raise ValueError('Reação tangencial duplicada/desconhecida.')
        shear[tag] = (_finite(fx), _finite(fy))
    if set(shear) != set(node_map):
        raise ValueError('Campo tangencial incompleto.')
    xy_pad = {(n.x, n.y, n.pad): n for n in mesh.nodes}
    if len(xy_pad) != len(mesh.nodes):
        raise ValueError('Coordenadas duplicadas dentro da sapata.')
    normal = {}
    for x, y, q, settlement, pad in result.mesh_data:
        _finite(settlement)
        key = (x, y, int(pad))
        if key not in xy_pad or xy_pad[key].tag in normal:
            raise ValueError('Campo de pressão duplicado ou incompatível.')
        value = _finite(q)
        if value < -1e-9:
            raise ValueError('Pressão negativa na interface.')
        n = xy_pad[key]
        normal[n.tag] = max(0., value) * n.area
    if set(normal) != set(node_map):
        raise ValueError('Campo normal incompleto.')
    if len(result.pad_ground_wrenches) != len(mesh.pads):
        raise ValueError('Resultantes por sapata incompletas.')
    wrench_map = {w.pad_index: w for w in result.pad_ground_wrenches}
    if set(wrench_map) != set(range(len(mesh.pads))):
        raise ValueError('Índices das resultantes inválidos.')
    friction, adhesion, source = _coefficient(soil, combination, condition)
    if getattr(soil, 'water_table_depth', 0) is None:
        raise ValueError('Nível freático sem definição.')
    if _finite(embedment_m) < 0 or _finite(soil.water_table_depth) <= _finite(embedment_m):
        raise ValueError('Nível freático na/acima da base: condições hidráulicas não tratadas.')
    # Restrições de balanço de forças/momentos por sapata e global.
    groups = [tuple(n for n in mesh.nodes if n.pad == index) for index in range(len(mesh.pads))]
    groups.append(tuple(mesh.nodes))
    results = []
    for index, nodes in enumerate(groups):
        N = sum(normal[n.tag] for n in nodes)
        if N <= 1e-8:
            raise ValueError('Contacto normal não positivo na sapata ou conjunto.')
        xc = sum(n.x * normal[n.tag] for n in nodes) / N
        yc = sum(n.y * normal[n.tag] for n in nodes) / N
        fx = sum(shear[n.tag][0] for n in nodes)
        fy = sum(shear[n.tag][1] for n in nodes)
        mz = sum((n.x-xc)*shear[n.tag][1] - (n.y-yc)*shear[n.tag][0] for n in nodes)
        caps = []
        for n in nodes:
            ni = normal[n.tag]
            if friction is not None:
                cap = friction * ni
            elif getattr(soil, 'base_air_water_access', False):
                cap = min(adhesion * n.area, .4 * ni) if ni > 0 else 0.
            else:
                cap = adhesion * n.area if ni > 0 else 0.
            caps.append(cap)
        Rh = sum(caps)
        Rmz = sum(c*hypot(n.x-xc, n.y-yc) for c,n in zip(caps,nodes))
        if not all(isfinite(z) for z in (Rh,Rmz,mz,fx,fy)):
            raise ValueError('Limite tangencial não finito.')
        if index < len(mesh.pads):
            w = wrench_map[index]
            tol_f = max(.05, .002*N)
            tol_m = max(.05, .002*N*max(mesh.pads[index].B,mesh.pads[index].L))
            F = tuple(map(_finite, w.force_kN))
            M = tuple(map(_finite, w.moment_about_center_kNm))
            if any(abs(a-b)>tol_f for a,b in zip((fx,fy,N),F)):
                raise ValueError(f'Reações nodais e resultante horizontal/normal da sapata {index} não coincidem.')
            cx, cy = w.center_xy_m
            centroid_mz = M[2]-(xc-cx)*F[1]+(yc-cy)*F[0]
            if abs(centroid_mz-mz)>tol_m:
                raise ValueError(f'Momento torsor nodal e da sapata {index} não coincidem.')
        else:
            # Os resultados das sapatas têm de fechar também como conjunto;
            # não é permitido ignorar cargas horizontais opostas.
            if result.shear_reactions_kN is None or any(
                abs(s-result.shear_reactions_kN[k])>max(.05,.002*N)
                for k,s in enumerate((fx,fy))
            ):
                raise ValueError('Resultante tangencial do conjunto inconsistente.')
        H = hypot(fx, fy)
        eta_h = H/Rh if Rh>0 else None
        eta_m = abs(mz)/Rmz if Rmz>0 else None
        if eta_h is None or eta_m is None:
            status = 'NÃO CALCULADO'
        elif max(eta_h,eta_m)>1.+1e-10:
            status = 'ALERTA — CONDIÇÃO NECESSÁRIA VIOLADA'
        else:
            status = 'LIMITES NECESSÁRIOS — VERIFICAR'
        interaction=solve_friction_interaction(
            tuple((n.x-xc,n.y-yc,cap) for n,cap in zip(nodes,caps)),
            fx,fy,mz,sides=16)
        if interaction.status.startswith('ALERTA'):
            status='ALERTA — INTERAÇÃO H–Mz DESFAVORÁVEL'
        note = (source+' Limites por desigualdade triangular, não interação H–Mz exata; '
                'valores <=1 são apenas condições necessárias. '
                'Sem resistência passiva, sem certificação DA1 e sem aprovação GEO.')
        results.append(SlidingTorsionScreen(
            index if index<len(mesh.pads) else None, combination, condition,
            N,H,mz,Rh,Rmz,eta_h,eta_m,status,note,interaction))
    return tuple(results)
