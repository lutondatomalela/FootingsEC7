"""EC2: verificação condicional de flexão/corte em secções físicas de núcleo.

Converte as secções auditadas (Mnn, Mnt na face e Qn a d) numa proposta
rastreável por parede/lado. Mantém a classificação VERIFICAR mesmo para
rácios <= 1: nenhuma direção de armadura ou amarração fica automaticamente
validada. A conversão |Mnn|+|Mnt| é uma envolvente local conservadora,
mas NÃO substitui Wood–Armer global, regiões D ou dimensionamento final.
"""
from __future__ import annotations
from dataclasses import asdict, dataclass
from math import isfinite
from typing import Any
from .data import Materials
from .pad_fem_ec2 import _direction, PadDirectionReview
from .foundation import shear_resistance_vrdc
from .core_plate_sections import CoreSectionReview

@dataclass(frozen=True)
class PhysicalWallEC2:
    wall_index: int
    source_id: str
    side: str
    status: str
    reason: str
    bending_demand_kNm_m: float | None = None
    shear_demand_kN_m: float | None = None
    reinforcement: PadDirectionReview | None = None
    shear_capacity_kN_m: float | None = None
    shear_ratio: float | None = None

@dataclass(frozen=True)
class CorePhysicalEC2Report:
    status: str
    case: str
    rows: tuple[PhysicalWallEC2, ...]
    checks_eligible: int
    checks_excluded: int
    limitations: tuple[str, ...]

    def to_dict(self)->dict[str,Any]:
        return asdict(self)


def review_core_physical_ec2(sections:CoreSectionReview, *, materials:Materials,
                              h_m:float, c_nom_m:float)->CorePhysicalEC2Report:
    """Audita a proposta de armadura e VEd/VRd,c em secções verificáveis.

    Requer ELU; recusa valores negativos/não finitos, cortes ausentes, e
    nunca infere um OK regulamentar dos resultados elásticos do MEF.
    """
    if sections.kind != 'ELU':
        return CorePhysicalEC2Report('NÃO APLICÁVEL',sections.case,(),0,0,
            ('Só se dimensionam resistências com ações de ELU.',))
    if not all(isfinite(float(v)) for v in (h_m,c_nom_m,sections.d_m)) or not (0<c_nom_m<h_m):
        raise ValueError('EC2 secções: espessura/recobrimento inválidos.')
    # A altura útil TEM de ser a mesma na extração do MEF e no dimensionamento.
    if abs((h_m-c_nom_m-1.5*sections.phi_mm/1000.)-sections.d_m)>1e-7:
        raise ValueError('EC2 secções: altura útil incompatível com espessura/recobrimento.')
    indexed={(s.wall_index,s.source_id,s.side,s.position):s for s in sections.sections}
    walls=sorted({(s.wall_index,s.source_id,s.side) for s in sections.sections})
    rows=[];eligible=excluded=0
    for wall_id,source,side in walls:
        face=indexed.get((wall_id,source,side,'face'))
        cut=indexed.get((wall_id,source,side,'corte_a_d'))
        if (face is None or cut is None or face.status != 'TRIAGEM — VERIFICAR'
                or cut.status != 'TRIAGEM — VERIFICAR'):
            excluded+=1
            why='Sem face/corte físico elegível; ' + '; '.join(s.reason for s in (face,cut) if s and s.status!='TRIAGEM — VERIFICAR')
            rows.append(PhysicalWallEC2(wall_id,source,side,'NÃO AVALIÁVEL',why))
            continue
        mnn,mt,q=(face.max_abs_Mnn_kNm_m,face.max_abs_Mnt_kNm_m,cut.max_abs_Qn_kN_m)
        if any(v is None or not isfinite(float(v)) or v<0 for v in (mnn,mt,q)):
            excluded+=1
            rows.append(PhysicalWallEC2(wall_id,source,side,'NÃO AVALIÁVEL','Resultantes MEF incompletas ou inválidas.'))
            continue
        demand=mnn+mt
        try:
            arm=_direction('normal à parede (proposta local)',demand,mt,q,materials,h_m,c_nom_m)
            if arm.as_provided_mm2_m is None or arm.effective_depth_mm is None:
                raise ValueError('Não existe armadura compatível com o momento na secção.')
            vrdc,_,_=shear_resistance_vrdc(arm.as_provided_mm2_m,min(sections.d_m*1000., arm.effective_depth_mm),materials)
            if not isfinite(vrdc) or vrdc<=0:
                raise ValueError('Resistência ao corte não calculável.')
            ratio=q/vrdc
            status='EXCEDÊNCIA INDICATIVA — REVER' if ratio>1.+1e-9 else 'PROPOSTA — VERIFICAR'
            rows.append(PhysicalWallEC2(wall_id,source,side,status,
                'Flexão: |Mnn|+|Mnt|, proposta local simétrica; corte: |Qn| a d da face. '
                'Amarração, direção global das malhas, distribuição e continuidade não demonstradas.',
                demand,q,arm,vrdc,ratio))
            eligible+=1
        except (ValueError,ZeroDivisionError,OverflowError) as exc:
            excluded+=1
            rows.append(PhysicalWallEC2(wall_id,source,side,'NÃO AVALIÁVEL',str(exc),demand,q))
    if any(r.status.startswith('EXCEDÊNCIA') for r in rows):
        status='EXCEDÊNCIA INDICATIVA — REVER'
    elif eligible==0:
        status='NÃO AVALIÁVEL'
    else:
        status='DIMENSIONAMENTO PARCIAL — VERIFICAR'
    return CorePhysicalEC2Report(status,sections.case,tuple(rows),eligible,excluded,(
        'Mnn, Mnt e Qn extraídos do MESMO modelo ShellMITC4: não são validação independente.',
        'Proposta local sem pormenorização/ancoragem nem transformação para malhas ortogonais globais.',
        'Os pontos de Gauss e o recorte das regiões D variam com a malha: é exigida convergência.',
        'Sem verificação de punçoamento, torção, continuidade, ligações, ELS e capacidade EC7.',
        'Um rácio de corte <= 1 não autoriza o estado EC2 OK.',
    ))
