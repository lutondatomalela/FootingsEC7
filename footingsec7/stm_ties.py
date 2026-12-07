"""Triagem auditável de tirantes STM 3D e comprimentos de ancoragem reta, EC2 §8.4.

Os comprimentos disponíveis são MEDIDOS E DECLARADOS pelo projetista. Não são
calculados a partir dos nós equivalentes OpenSeesPy. Mesmo quando aço e comprimento
superam os valores indicativos, o estado nunca aprova a ancoragem ou a região D.

Unidades: kN, mm, mm², MPa. Sem ganchos, cotovelos, emendas ou confinamento.
"""
from __future__ import annotations
from dataclasses import asdict, dataclass
from math import isfinite, pi

from .data import Materials
from .joint_d_regions import straight_bond_screen
from .stm_spatial import STMMember3D, STMSpatialResult


@dataclass(frozen=True)
class STMTieDetail:
    member: str
    bar_diameter_mm: float
    bar_count: int
    available_straight_a_mm: float
    available_straight_b_mm: float
    eta1: float = .7


@dataclass(frozen=True)
class STMTieScreen:
    member: str
    force_kN: float
    steel_required_mm2: float
    steel_from_bars_mm2: float | None
    steel_declared_mm2: float | None
    steel_stress_MPa: float | None
    fyd_MPa: float
    bond_fbd_MPa: float | None
    lb_rqd_mm: float | None
    lb_screen_mm: float | None
    available_a_mm: float | None
    available_b_mm: float | None
    steel_ratio: float | None
    anchorage_ratio_a: float | None
    anchorage_ratio_b: float | None
    state: str
    reason: str


@dataclass(frozen=True)
class STMTieReview:
    status: str
    ties: tuple[STMTieScreen, ...]
    missing_details: tuple[str, ...]
    notes: tuple[str, ...] = (
        'EC2 §8.4: triagem de barras retas, aderência η1 e fatores α1..α5=1.',
        'Comprimentos declarados pelo utilizador, sem auditoria geométrica/recobrimento do trajeto real.',
        'Não verifica fendilhação/splitting, armaduras transversais, nós, ganchos, emendas, fadiga ou compatibilidade.',
        'O equilíbrio STM e a triagem da ancoragem não aprovam EC2/EC7 nem substituem DA1.',
    )

    def to_dict(self) -> dict:
        return asdict(self)


def _finite_pos(v, title: str, *, allow_zero: bool = False) -> float:
    try:
        f = float(v)
    except (TypeError, ValueError, OverflowError) as e:
        raise ValueError(f'STM tirantes: {title} inválido.') from e
    if not isfinite(f) or (f < 0 if allow_zero else f <= 0):
        raise ValueError(f'STM tirantes: {title} deve ser finito e '+('não negativo.' if allow_zero else 'positivo.'))
    return f


def parse_tie_details(raw: list[dict]) -> tuple[STMTieDetail, ...]:
    if not isinstance(raw,list):
        raise ValueError('STM tirantes: tie_details deve ser lista.')
    out=[]
    for item in raw:
        if not isinstance(item,dict):
            raise ValueError('STM tirantes: definição de tirante inválida.')
        try:
            entry=STMTieDetail(**item)
        except (TypeError,KeyError) as exc:
            raise ValueError('STM tirantes: esquema tie_details incompleto.') from exc
        out.append(entry)
    return tuple(out)


def review_stm_ties(members: tuple[STMMember3D, ...], solution: STMSpatialResult,
                    materials: Materials, details: tuple[STMTieDetail, ...], *,
                    area_tolerance: float = .02) -> STMTieReview:
    """Capacidade do aço e ancoragem das duas pontas de cada tirante ATIVO.

    A tensão usada para comprimento de amarração é min(σEd,fyd). Se σEd>fyd
    a triagem já reprovou a área de aço; não se extrapola EC2 além de fyd.
    Uma barra sem detalhes fica explicitamente não verificada.
    """
    if solution.status != 'EQUILÍBRIO ESTÁTICO 3D — VERIFICAR':
        raise ValueError('STM tirantes: exige equilíbrio STM 3D válido.')
    if not 0 < area_tolerance <= .05 or not isfinite(area_tolerance):
        raise ValueError('STM tirantes: tolerância de área inválida.')
    if len(solution.members)!=len(members) or any(a.name!=b.name for a,b in zip(members,solution.members)):
        raise ValueError('STM tirantes: resultados de barras incompatíveis com o modelo.')
    fyd=_finite_pos(materials.fyk,'fyk')/_finite_pos(materials.gamma_s,'gamma_s')
    all_ties={m.name:(m,r) for m,r in zip(members,solution.members) if m.kind=='tie'}
    if len(all_ties)!=sum(m.kind=='tie' for m in members):
        raise ValueError('STM tirantes: identificadores de barras duplicados.')
    entries={}
    for d in details:
        if not isinstance(d.member,str) or d.member not in all_ties:
            raise ValueError('STM tirantes: detalhe associado a barra inexistente/não tirante.')
        if d.member in entries:
            raise ValueError('STM tirantes: detalhe de tirante duplicado.')
        _finite_pos(d.bar_diameter_mm,'diâmetro')
        if d.bar_diameter_mm>40:
            raise ValueError('STM tirantes: diâmetro acima do âmbito de 40 mm.')
        if isinstance(d.bar_count,bool) or not isinstance(d.bar_count,int) or d.bar_count<1:
            raise ValueError('STM tirantes: número de varões deve ser inteiro positivo.')
        _finite_pos(d.available_straight_a_mm,'comprimento a',allow_zero=True)
        _finite_pos(d.available_straight_b_mm,'comprimento b',allow_zero=True)
        if d.eta1 not in (.7,1.):
            raise ValueError('STM tirantes: eta1 deve ser 0,7 ou 1,0.')
        entries[d.member]=d
    reviewed=[]; missing=[]
    for name,(m,result) in all_ties.items():
        force=_finite_pos(result.force_kN,'força',allow_zero=True)
        asreq=force*1000/fyd
        provided=(None if m.steel_provided_mm2 is None else
                  _finite_pos(m.steel_provided_mm2,'aço declarado'))
        d=entries.get(name)
        if d is None:
            missing.append(name)
            reviewed.append(STMTieScreen(name,force,asreq,None,provided,None,fyd,None,None,None,
                           None,None,None,None,None,'DADOS INCOMPLETOS — VERIFICAR',
                           'Sem diâmetro, número de varões e comprimentos retos nas duas extremidades.'))
            continue
        area=d.bar_count*pi*d.bar_diameter_mm**2/4
        sigma=force*1000/area
        ratio=asreq/area
        if provided is not None and abs(provided-area)>area_tolerance*area:
            reviewed.append(STMTieScreen(name,force,asreq,area,provided,sigma,fyd,None,None,None,
                           d.available_straight_a_mm,d.available_straight_b_mm,ratio,None,None,
                           'AÇO DECLARADO INCOMPATÍVEL — VERIFICAR',
                           'Área de aço da barra no modelo STM difere da área obtida por n × πφ²/4.'))
            continue
        # Aço que ultrapassa fyd não autoriza extrapolação da aderência.
        # Usa-se fyd como valor de ensaio do comprimento de referência, sem aprovação de aço.
        bondstress=max(1e-6,min(sigma,fyd))
        fbd,lbrqd,lb=straight_bond_screen(d.bar_diameter_mm,materials,
                                            eta1=d.eta1,sigma_sd_MPa=bondstress)
        ar=d.available_straight_a_mm/lb
        br=d.available_straight_b_mm/lb
        if force<=1e-8:
            state='TIRANTE SEM TRAÇÃO — VERIFICAR'
            reason='Sem força de tração para esta combinação; assegurar envolventes ELU e inversões.'
        elif ratio>1+1e-10:
            state='AÇO INSUFICIENTE — VERIFICAR'
            reason='Tensão efetiva do aço superior a fyd; ancoragem não corrige falta de aço.'
        elif min(ar,br)<1-1e-10:
            state='ANCORAGEM RETA INSUFICIENTE — VERIFICAR'
            reason='Pelo menos uma extremidade não satisfaz o comprimento de referência EC2 §8.4.'
        else:
            state='TRIAGEM RETA SATISFEITA — VERIFICAR'
            reason='Aço e comprimentos declarados satisfazem a triagem; geometria real, fendilhação e nodos não aprovados.'
        reviewed.append(STMTieScreen(name,force,asreq,area,provided,sigma,fyd,fbd,lbrqd,lb,
                   d.available_straight_a_mm,d.available_straight_b_mm,ratio,ar,br,state,reason))
    states=[x.state for x in reviewed]
    success=bool(states) and all(s=='TRIAGEM RETA SATISFEITA — VERIFICAR' for s in states)
    if not all_ties:
        status='SEM TIRANTES DEFINIDOS — VERIFICAR'
    else:
        status=('TRIAGEM DOS TIRANTES SATISFEITA — RESISTÊNCIA NÃO DEMONSTRADA' if success
                else 'TIRANTES INCOMPLETOS/DESFAVORÁVEIS — VERIFICAR')
    return STMTieReview(status,tuple(reviewed),tuple(missing))
