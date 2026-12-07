"""EC2 (NP EN 1992-1-1:2010) §6.5.3(3), Figura 6.25, Eqs. (6.58–6.59).

Auditoria explícita da tração transversal originada pelo espalhamento de
compressões em regiões D. Geometria e posicionamento da armadura são dados
físicos DECLARADOS, não inferidos do torsor FE nem do algoritmo de portos.

A expressão fornece uma referência de tração T; não demonstra sozinha a
validade do campo de tensões, o caminho físico, ancoragem ou resistência de
região D. Todas as saídas são triagens SEM qualificação EC2.

Unidades: comprimentos mm, forças kN, aço mm2, tensões MPa.
"""
from __future__ import annotations
from dataclasses import dataclass, asdict
from math import isfinite, pi, sqrt
from collections.abc import Sequence

from .stm_spatial import STMNode3D, STMMember3D, STMSpatialResult
from .data import Materials
from .joint_d_regions import straight_bond_screen


@dataclass(frozen=True)
class SpreadingZone:
    name: str
    strut_member: str
    a_mm: float                 # largura de transmissão concentrada
    b_mm: float                 # largura transversal do campo na Figura 6.25
    H_mm: float                 # comprimento total do campo de espalhamento
    transverse_direction_xyz: tuple[float,float,float]
    bar_diameter_mm: float
    bar_count: int
    straight_anchorage_a_mm: float
    straight_anchorage_b_mm: float
    eta1: float
    physical_geometry_reference: str
    reinforcement_detail_reference: str


@dataclass(frozen=True)
class SpreadingZoneResult:
    zone: str
    strut_member: str
    model: str
    source_force_kN: float
    transverse_force_kN: float
    As_required_mm2: float
    As_provided_mm2: float
    steel_utilisation: float
    lb_reference_mm: float
    anchorage_utilisation_a: float
    anchorage_utilisation_b: float
    status: str
    reasons: tuple[str,...]


@dataclass(frozen=True)
class SpreadingReview:
    status: str
    zones: tuple[SpreadingZoneResult,...]
    active_struts_without_review: tuple[str,...]
    blockers: tuple[str,...]
    ec2_design_eligibility: str = 'NÃO'
    notes: tuple[str,...] = (
        'Modelo geométrico e tração transversal segundo NP EN 1992-1-1 §6.5.3(3).',
        'Exige validação independente da Figura 6.25 e da aplicabilidade a cada região.',
        'A armadura e os comprimentos retos são declarados; o percurso físico e o confinamento não estão verificados.',
        'Não aprova escoras, nós, fendilhação, compatibilidade, ligações ou EC7 GEO/ELS.',
    )

    def to_dict(self):
        return asdict(self)


def _positive(value, label):
    if isinstance(value,bool):
        raise ValueError(f'EC2 espalhamento: {label} inválido.')
    try: value=float(value)
    except (TypeError,ValueError,OverflowError) as ex:
        raise ValueError(f'EC2 espalhamento: {label} inválido.') from ex
    if not isfinite(value) or value<=0:
        raise ValueError(f'EC2 espalhamento: {label} deve ser positivo e finito.')
    return value


def parse_spreading_zones(raw: list[dict]) -> tuple[SpreadingZone,...]:
    if not isinstance(raw,list):
        raise ValueError('EC2 espalhamento: spreading_zones deve ser lista.')
    try: return tuple(SpreadingZone(**z) for z in raw)
    except (TypeError, KeyError) as exc:
        raise ValueError('EC2 espalhamento: zona incompleta ou inválida.') from exc


def review_transverse_spreading(nodes: Sequence[STMNode3D],
        members: Sequence[STMMember3D],solution:STMSpatialResult,
        materials:Materials,zones:Sequence[SpreadingZone]) -> SpreadingReview:
    """Triagem de tração transversal em escoras *ativas*; cobertura por escora.

    A presença de uma escora não implica que a Figura 6.25 se aplique a ela.
    Sem geometria comprovada, a escora fica 'sem revisão', nunca dispensada.
    """
    if solution.status!='EQUILÍBRIO ESTÁTICO 3D — VERIFICAR':
        raise ValueError('EC2 espalhamento: solução STM equilibrada necessária.')
    if len(members)!=len(solution.members) or any(m.name!=s.name for m,s in zip(members,solution.members)):
        raise ValueError('EC2 espalhamento: forças não correspondem às barras.')
    node_map={n.name:n for n in nodes}
    if len(node_map)!=len(nodes):
        raise ValueError('EC2 espalhamento: nós duplicados.')
    by_member={m.name:(m,s) for m,s in zip(members,solution.members)}
    if len(by_member)!=len(members):
        raise ValueError('EC2 espalhamento: barras duplicadas.')
    fy=_positive(materials.fyk,'fyk')/_positive(materials.gamma_s,'gamma_s')
    active={m.name for m,s in zip(members,solution.members) if m.kind=='strut' and s.force_kN < -1e-8}
    seen=set();results=[];blockers=[]
    for z in zones:
        if not isinstance(z,SpreadingZone):
            raise ValueError('EC2 espalhamento: zona inválida.')
        if not isinstance(z.name,str) or not z.name.strip() or z.name in seen:
            raise ValueError('EC2 espalhamento: nomes de zona vazios/duplicados.')
        seen.add(z.name)
        if z.strut_member not in by_member:
            raise ValueError(f'EC2 espalhamento: escora {z.strut_member} inexistente.')
        m,sol=by_member[z.strut_member]
        if m.kind!='strut' or z.strut_member not in active:
            raise ValueError('EC2 espalhamento: região ligada a barra não comprimida/ativa.')
        for evidence in (z.physical_geometry_reference,z.reinforcement_detail_reference):
            if not isinstance(evidence,str) or len(evidence.strip())<12:
                raise ValueError('EC2 espalhamento: referências físicas obrigatórias.')
        a=_positive(z.a_mm,'a');b=_positive(z.b_mm,'b');H=_positive(z.H_mm,'H')
        if a>b:
            raise ValueError('EC2 espalhamento: a não pode exceder b.')
        if b<=H/2:
            model='6.58 — descontinuidade parcial'
            coefficient=.25*(b-a)/b
        else:
            model='6.59 — descontinuidade total'
            h=H/2
            if a>h:
                raise ValueError('EC2 espalhamento: Figura 6.25(b) exige a ≤ H/2.')
            coefficient=.25*(1.-.7*a/h)
        diameter=_positive(z.bar_diameter_mm,'diâmetro')
        if diameter>40:
            raise ValueError('EC2 espalhamento: diâmetro fora do âmbito.')
        if isinstance(z.bar_count,bool) or not isinstance(z.bar_count,int) or z.bar_count<1:
            raise ValueError('EC2 espalhamento: número de varões inválido.')
        if z.eta1 not in (.7,1.) or isinstance(z.eta1,bool):
            raise ValueError('EC2 espalhamento: eta1 deve ser 0,7 ou 1,0.')
        anch_a=_positive(z.straight_anchorage_a_mm,'ancoragem A')
        anch_b=_positive(z.straight_anchorage_b_mm,'ancoragem B')
        if len(z.transverse_direction_xyz)!=3:
            raise ValueError('EC2 espalhamento: direção transversal inválida.')
        u=[float(q) for q in z.transverse_direction_xyz]
        if not all(isfinite(q) for q in u) or abs(sqrt(sum(q*q for q in u))-1.)>1e-6:
            raise ValueError('EC2 espalhamento: direção transversal unitária obrigatória.')
        p=node_map.get(m.a);q=node_map.get(m.b)
        if p is None or q is None:
            raise ValueError('EC2 espalhamento: nó da escora ausente.')
        v=(q.x_m-p.x_m,q.y_m-p.y_m,q.z_m-p.z_m)
        norm=sqrt(sum(x*x for x in v))
        if norm<=1e-8:
            raise ValueError('EC2 espalhamento: escora degenerada.')
        if abs(sum(x*y for x,y in zip(u,v))/norm)>1e-3:
            raise ValueError('EC2 espalhamento: tirante não perpendicular à escora.')
        T=abs(sol.force_kN)*coefficient
        asreq=T*1000/fy
        asprov=z.bar_count*pi*diameter**2/4
        steel_ratio=asreq/asprov
        sigma=min(T*1000/asprov,fy)
        # Para força T=0, não se inventa requisito de amarração: classifica-se
        # como caso sem tração (e exige revisão de demais combinações).
        fbd,lbrqd,lb=straight_bond_screen(diameter,materials,eta1=z.eta1,
                                            sigma_sd_MPa=max(1e-6,sigma))
        ar=lb/anch_a; br=lb/anch_b
        reasons=[]
        if T<=1e-9:reasons.append('Sem tração nesta combinação; verificar restantes combinações.')
        if steel_ratio>1+1e-10:reasons.append('Armadura transversal insuficiente em ELU.')
        if max(ar,br)>1+1e-10:reasons.append('Comprimento reto declarado inferior à referência EC2 §8.4.')
        if reasons:blockers.extend(f'{z.name}: {x}' for x in reasons)
        results.append(SpreadingZoneResult(z.name,m.name,model,abs(sol.force_kN),T,asreq,asprov,
                    steel_ratio,lb,ar,br,
                    'TRIAGEM ESTÁTICA SATISFEITA — QUALIFICAÇÃO PENDENTE' if not reasons else
                    'TRIAGEM DESFAVORÁVEL/INCOMPLETA',tuple(reasons)))
    reviewed={r.strut_member for r in results}
    missing=tuple(sorted(active-reviewed))
    if missing:
        blockers.append('Escoras ativas sem avaliação explícita de tração transversal: '+', '.join(missing))
    return SpreadingReview('TRIAGEM TRANSVERSAL SATISFEITA — NÃO EC2' if not blockers else
        'NÃO QUALIFICADA — ESPALHAMENTO INCOMPLETO/DESFAVORÁVEL',
        tuple(results),missing,tuple(blockers))
