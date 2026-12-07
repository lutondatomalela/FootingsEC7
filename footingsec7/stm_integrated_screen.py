"""Síntese EC2 §6.5/§8.4 de UM STM 3D explícito (pré-qualificação).

Nunca qualifica sozinho a região D. Acções FE devem ser introduzidas por
modelo justificado e ligadas a estudo de malha, e o projeto precisa de
verificações de compatibilidade, fissuração, confinamento e validação externa.
"""
from __future__ import annotations
from dataclasses import asdict,dataclass
from typing import Sequence
from .data import Materials
from .stm_spatial import STMNode3D,STMMember3D,STMSupport3D,solve_stm_3d
from .stm_resistance import STMNodeZone,screen_nodal_faces
from .stm_ties import STMTieDetail,review_stm_ties
from .stm_transfer_6d import audit_stm_wrench,WrenchTransferAudit
from .stm_spreading_ties import SpreadingZone, review_transverse_spreading


@dataclass(frozen=True)
class DRegionIntegratedReview:
    status: str
    combination: str
    action_transfer_6d: dict
    stm_equilibrium: dict
    struts: tuple[dict,...]
    nodal_zones: dict
    ties: dict
    blockers: tuple[str,...]
    transverse_spreading: dict | None = None
    pending_validation: tuple[str,...] = (
        'Comprovar geometria e caminho das forças em região D; a topologia não é inferida automaticamente.',
        'Validar tração transversal e fendilhação/splitting de escoras.',
        'Comprovar amarração e pormenorização reais dos tirantes, incluindo confinamento.',
        'Verificar campo de tensões, compatibilidade e estabilidade face à malha com referência independente.',
        'Verificar EC7 GEO/ELS e restantes estados limites EC2 em todas as combinações.',
    )

    def to_dict(self):return asdict(self)


def review_d_region_stm(nodes:tuple[STMNode3D,...],members:tuple[STMMember3D,...],
        supports:tuple[STMSupport3D,...],materials:Materials,
        nodal_zones:tuple[STMNodeZone,...],tie_details:tuple[STMTieDetail,...], *,
        combination:str,reference_6d:Sequence[float],origin_xyz_m:Sequence[float],
        action_source:str,
        spreading_zones:tuple[SpreadingZone,...] | None = None) -> DRegionIntegratedReview:
    if not isinstance(combination,str) or not combination.startswith('ELU'):
        raise ValueError('Região D: combinação ELU explicitamente identificada é necessária.')
    transfer=audit_stm_wrench(nodes,origin_xyz_m=origin_xyz_m,
             reference_6d=reference_6d,source=action_source)
    sol=solve_stm_3d(nodes,members,supports,materials)
    blockers=[]
    if not transfer.status.endswith('SATISFEITA'):
        blockers.append('Correspondência do torsor externo 6D não demonstrada.')
    if sol.status!='EQUILÍBRIO ESTÁTICO 3D — VERIFICAR':
        blockers.append('STM 3D sem equilíbrio estático admissível.')
        return DRegionIntegratedReview('NÃO QUALIFICADA — STM SEM EQUILÍBRIO',
            combination,transfer.to_dict(),sol.to_dict(),(),{}, {},tuple(blockers))
    struts=[]
    for m,r in zip(members,sol.members):
        if m.kind=='reversible' and abs(r.force_kN)>1e-8:
            blockers.append(f'Barra {m.name} reversível ativa não classificada como escora/tirante: resistência sem controlo.')
        if m.kind!='strut':continue
        active=r.force_kN < -1e-8
        has_area=r.compression_MPa is not None and r.screening_ratio is not None
        passed=not active or (has_area and r.screening_ratio<=1+1e-10)
        if active and not passed:blockers.append(f'Escora {m.name}: sem área efetiva ou acima da referência EC2.')
        struts.append(dict(member=m.name,force_kN=r.force_kN,active=active,
            stress_MPa=r.compression_MPa,screening_ratio=r.screening_ratio,
            status='TRIAGEM SATISFEITA' if passed and has_area else
                   'NÃO APLICÁVEL' if not active else 'BLOQUEADA'))
    if any('reversível ativa' in item for item in blockers):
        # Uma barra reversível ativa não é uma escora/tirante tipificada.
        # Nunca forçar a sua interpretação como biela de compressão para
        # contornar os controlos do módulo de faces nodais.
        return DRegionIntegratedReview('NÃO QUALIFICADA — TIPO DE BARRA ATIVA NÃO DEFINIDO',
            combination,transfer.to_dict(),sol.to_dict(),tuple(struts),{}, {},tuple(blockers))
    ns=screen_nodal_faces(nodes,members,supports,materials,sol,nodal_zones)
    if ns.status!='TRIAGENS DE COMPRESSÃO SATISFEITAS — RESISTÊNCIA NÃO DEMONSTRADA':
        blockers.append('Faces nodais não verificadas integralmente (incluindo cargas e apoios).')
    ties=review_stm_ties(members,sol,materials,tie_details)
    if ties.status!='TRIAGEM DOS TIRANTES SATISFEITA — RESISTÊNCIA NÃO DEMONSTRADA':
        blockers.append('Tirantes/amarrações sem triagem completa.')
    spread=None
    if spreading_zones is None and any(r['active'] for r in struts):
        blockers.append('Escoras ativas sem avaliação explícita de tração transversal.')
    if spreading_zones is not None:
        spread=review_transverse_spreading(nodes,members,sol,materials,spreading_zones)
        if spread.blockers:
            blockers.extend(spread.blockers)
    if sol.indeterminate:
        blockers.append('Distribuição de esforços em sistema hiperestático exige justificação adicional.')
    status=('TRIAGENS STM CONFORMES — QUALIFICAÇÃO FÍSICA PENDENTE' if not blockers
            else 'NÃO QUALIFICADA — VERIFICAÇÕES STM INCOMPLETAS')
    return DRegionIntegratedReview(status,combination,transfer.to_dict(),sol.to_dict(),
              tuple(struts),ns.to_dict(),ties.to_dict(),tuple(blockers),
              None if spread is None else spread.to_dict())
