"""EC2 §6.2.2 — avaliação indicativa de corte nas secções físicas livres.

NÃO é uma verificação EC2 STR final: Asl não tem comprimento de ancoragem
comprovado; redistribuição transversal e regiões D não estão representadas.
Os valores de VEd são resultantes de contacto por equilíbrio da consola;
existindo interferência da viga NÃO se extrai qualquer rácio resistente.
"""
from __future__ import annotations
from dataclasses import dataclass
from math import isfinite
from .critical_sections import PadCriticalSections
from .pad_fem_ec2 import PadDirectionReview
from .foundation import shear_resistance_vrdc
from .data import Materials

@dataclass(frozen=True)
class SectionShearRow:
    direction: str
    side: str
    reference: str
    status: str
    v_ed_kN_m: float | None
    v_rdc_kN_m: float | None
    utilisation: float | None
    note: str

@dataclass(frozen=True)
class SectionShearReview:
    pad_index: int
    status: str
    rows: tuple[SectionShearRow, ...]
    max_ratio: float | None
    covered: int
    excluded: int


def screen_section_shear(sections: PadCriticalSections, *, B: PadDirectionReview,
                         L: PadDirectionReview, materials: Materials) -> SectionShearReview:
    """Calcula VEd/VRd,c por largura unitária; NUNCA devolve estado OK.

    Não misturar VRd,c de uma direção com As da outra direção. Apenas
    secções A_D_DA_FACE sem interferência podem receber valores indicativos.
    """
    if sections.status not in ('DIAGNÓSTICO — VERIFICAR',):
        return SectionShearReview(sections.pad_index, 'NÃO CALCULADO', (), None, 0, 0)
    if B is None or L is None:
        raise ValueError('São necessárias as duas direções de armadura.')
    lookup={'B':B, 'L':L}
    out=[]; ratios=[]; excluded=0
    for c in sections.cuts:
        if c.reference != 'A_D_DA_FACE':
            continue
        reason=''
        direction=lookup.get(c.direction)
        if direction is None:
            reason='Direção local desconhecida.'
        elif c.status != 'EQUILÍBRIO INDICATIVO':
            reason=f'Secção excluída: {c.status}; requer região D/bordo.'
        elif c.demand_shear_kN_m is None or not isfinite(c.demand_shear_kN_m) or c.demand_shear_kN_m < 0:
            reason='Procura de corte indisponível/inválida.'
        elif direction.as_provided_mm2_m is None or direction.effective_depth_mm is None:
            reason='Armadura proposta/altura útil em falta.'
        elif not all(isfinite(v) and v>0 for v in (direction.as_provided_mm2_m,direction.effective_depth_mm)):
            reason='Armadura/altura útil inválida.'
        if reason:
            excluded+=1
            out.append(SectionShearRow(c.direction,c.side,c.reference,'NÃO AVALIÁVEL',
                         c.demand_shear_kN_m if c.demand_shear_kN_m is not None else None,
                         None,None,reason))
            continue
        vrdc,_,_=shear_resistance_vrdc(direction.as_provided_mm2_m, direction.effective_depth_mm, materials)
        if not isfinite(vrdc) or vrdc<=0:
            excluded+=1
            out.append(SectionShearRow(c.direction,c.side,c.reference,'NÃO AVALIÁVEL',
                         c.demand_shear_kN_m,None,None,'Resistência indicativa inválida.'))
            continue
        ratio=c.demand_shear_kN_m/vrdc
        ratios.append(ratio)
        status='EXCEDÊNCIA INDICATIVA' if ratio>1.0+1.e-9 else 'ABAIXO DO LIMIAR INDICATIVO'
        out.append(SectionShearRow(c.direction,c.side,c.reference,status,
                    c.demand_shear_kN_m,vrdc,ratio,
                    'EC2 §6.2.2 (6.2.a/b): As proposta NÃO tem ancoragem validada. '
                    'Não prova conformidade em corte nem punçoamento.'))
    return SectionShearReview(sections.pad_index,'TRIAGEM — VERIFICAR',
                              tuple(out),max(ratios) if ratios else None,len(ratios),excluded)
