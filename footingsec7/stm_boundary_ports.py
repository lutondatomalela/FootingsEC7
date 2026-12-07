"""Vinculação auditável de ações nodais STM a cada face de um volume Shell.

A equivalência 6D é avaliada face a face, evitando que erros de transmissão
entre faces se anulem no torsor global. O registo do volume v1.88.5 é uma
**partição nodal fraca**: este módulo nunca o promove a tração física EC2.
Unidades SI do solver: m, kN e kNm. Sem inferência automática de cargas STM.
"""
from __future__ import annotations

from dataclasses import asdict,dataclass
from collections.abc import Mapping,Sequence
from math import isfinite

from .stm_transfer_6d import audit_stm_wrench
from .stm_spatial import STMNode3D

_SIDES=('x-','x+','y-','y+')


@dataclass(frozen=True)
class PortEquivalence:
    volume_name: str
    status: str
    sign_convention: str
    side_audits: tuple[dict,...]
    blockers: tuple[str,...]
    ec2_design_eligibility: str = 'NÃO'
    notes: tuple[str,...] = (
        'Correspondência de forças concentradas a resultantes nodais discretas, NÃO a campos de tração contínua.',
        'A posição, direção e repartição de forças por nós devem ser estabelecidas por modelo físico independente.',
        'A equivalência global não demonstra escoras, nós, amarração, compatibilidade, GEO ou ELS.',
    )
    def to_dict(self):return asdict(self)


def audit_volume_stm_ports(volume:Mapping, port_forces:Mapping[str,Sequence[STMNode3D]], *,
                           sign_convention:str,physical_reference:str,
                           relative_tolerance:float=1e-3,
                           boundary_tolerance_m:float=1e-6) -> PortEquivalence:
    """Verifica o torsor 6D de CADA interface com pontos STM declarados.

    sign_convention deve ser 'as_extracted' (+1) ou 'on_other_subdomain' (-1).
    Não autoriza resultados EC2, mesmo que todos os resíduos sejam nulos.
    """
    if sign_convention not in ('as_extracted','on_other_subdomain'):
        raise ValueError('STM faces: convenção de sinal explicitamente requerida.')
    if not isinstance(physical_reference,str) or len(physical_reference.strip())<8:
        raise ValueError('STM faces: fonte física rastreável obrigatória.')
    if not isinstance(volume,Mapping) or not isinstance(port_forces,Mapping):
        raise ValueError('STM faces: volume/forças de interface inválidos.')
    if not (isinstance(relative_tolerance,(float,int)) and isfinite(relative_tolerance) and 0<relative_tolerance<=.01):
        raise ValueError('STM faces: tolerância relativa fora de [0, 1%].')
    if not (isinstance(boundary_tolerance_m,(float,int)) and isfinite(boundary_tolerance_m) and 0<boundary_tolerance_m<=.001):
        raise ValueError('STM faces: tolerância geométrica inválida.')
    name=volume.get('name','')
    if not isinstance(name,str) or not name.strip():raise ValueError('STM faces: nome do volume em falta.')
    bounds=volume.get('bounds_m');origin=volume.get('origin_xyz_m')
    if (not isinstance(bounds,(list,tuple)) or len(bounds)!=4 or
        not isinstance(origin,(list,tuple)) or len(origin)!=3 or
        any(not isinstance(q,(float,int)) or not isfinite(q) for q in [*bounds,*origin])):
        raise ValueError('STM faces: geometria/origem sem valores finitos.')
    if bounds[0]>=bounds[1] or bounds[2]>=bounds[3]:
        raise ValueError('STM faces: limites geométricos inválidos.')
    sides=volume.get('sides')
    if not isinstance(sides,list) or len(sides)!=4 or {s.get('side') for s in sides if isinstance(s,dict)}!=set(_SIDES):
        raise ValueError('STM faces: exigidas quatro faces únicas.')
    if set(port_forces)!=set(_SIDES):
        raise ValueError('STM faces: forças ausentes/face adicional.')
    if volume.get('ec2_design_eligibility')!='NÃO':
        raise ValueError('STM faces: requer volume FE discreto com estatuto sem EC2; para contínuo usar validação própria.')
    sign=1 if sign_convention=='as_extracted' else -1
    blockers=[];audits=[];all_nodes=set();side_sum=[0.]*6
    for side in _SIDES:
        record=next(s for s in sides if s['side']==side)
        g=record.get('global_resultant_6d')
        if not isinstance(g,(tuple,list)) or len(g)!=6 or any(not isinstance(x,(int,float)) or not isfinite(x) for x in g):
            raise ValueError(f'STM faces: resultante inválida em {side}.')
        for i in range(6):side_sum[i]+=g[i]
        ps=port_forces[side]
        if not isinstance(ps,(tuple,list)) or not ps:
            raise ValueError(f'STM faces: {side} sem nós de transmissão.')
        for n in ps:
            if not isinstance(n,STMNode3D):raise ValueError('STM faces: nós STM inválidos.')
            if n.name in all_nodes:raise ValueError('STM faces: nó STM duplicado entre interfaces.')
            all_nodes.add(n.name)
            q=({'x-':bounds[0],'x+':bounds[1]} if side.startswith('x') else
                {'y-':bounds[2],'y+':bounds[3]})[side]
            v=n.x_m if side.startswith('x') else n.y_m
            if not isfinite(v) or abs(v-q)>boundary_tolerance_m:
                raise ValueError(f'STM faces: nó {n.name} não está na face física {side}.')
            ordinate=n.y_m if side.startswith('x') else n.x_m
            lo,hi=(bounds[2],bounds[3]) if side.startswith('x') else (bounds[0],bounds[1])
            if not isfinite(ordinate) or not lo-boundary_tolerance_m<=ordinate<=hi+boundary_tolerance_m:
                raise ValueError(f'STM faces: nó {n.name} fora da extensão física da face.')
        expected=[sign*x for x in g]
        result=audit_stm_wrench(tuple(ps),origin_xyz_m=origin,reference_6d=expected,
            source=f'{physical_reference} / {name} / {side}',relative_tolerance=relative_tolerance)
        # Stricter componentwise 6D acceptance than a global moment scale:
        # a small, physically relevant torsion cannot be concealed by a large bending moment.
        residuals=(*result.force_residual_kN,*result.moment_residual_kNm)
        limits=[max(.001,relative_tolerance*max(1.,abs(v))) for v in expected]
        passed=all(abs(r)<=tol for r,tol in zip(residuals,limits))
        if not passed:blockers.append(f'{side}: torsor STM diferente do volume FE em uma ou mais componentes.')
        audits.append(dict(side=side,expected_6d=expected,
            actual_6d=list(result.reconstructed_6d),residual_6d=list(residuals),
            tolerance_by_component=limits,passed=passed,source=physical_reference))
    overall=volume.get('side_sum_6d')
    if not isinstance(overall,(tuple,list)) or len(overall)!=6 or any(not isinstance(x,(int,float)) or not isfinite(x) for x in overall):
        raise ValueError('STM faces: fecho 6D do volume indisponível.')
    if any(abs(a-b)>max(1e-5,1e-7*max(1.,abs(b))) for a,b in zip(side_sum,overall)):
        blockers.append('Resultantes das faces não coincidem com o total 6D do volume.')
    if volume.get('status')!='AUDITORIA DISCRETA — SEM EC2':
        blockers.append('Volume FE sem equilíbrio discreto/local aceite para triagem.')
    return PortEquivalence(name,
        'EQUIVALÊNCIA DISCRETA FACE A FACE — NÃO EC2' if not blockers else
        'NÃO CONFORME — TRANSFERÊNCIA STM NAS FACES',
        sign_convention,tuple(audits),tuple(blockers))
