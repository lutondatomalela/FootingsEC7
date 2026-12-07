"""Triagem GEO EC7 de duas sapatas acopladas; não é aprovação de projeto.

NP EN 1997-1:2010: §6.5.2 / Anexo D, §6.5.3 e NA-2.4.7.1.
Os esforços obtidos com Winkler/ASDimplex NÃO são uma prova de rotura geotécnica.
A capacidade ao carregamento é calculada na hipótese OTIMISTA H=0: quando
Vd>Rd(H=0), a hipótese sem inclinação já é desfavorável. A condição favorável
NUNCA constitui verificação porque H individual e interação não estão resolvidos.
"""
from __future__ import annotations
from dataclasses import dataclass
from math import atan, tan, radians, exp, pi, sin, sqrt, isfinite, hypot
from typing import Any

from .foundation import effective_overburden, effective_gamma_below_base, total_overburden


@dataclass(frozen=True)
class BearingScreen:
    pad_index: int
    condition: str
    combination: str
    V_contact_kN: float
    area_eff_m2: float
    Rd_H0_kN: float | None
    utilization_H0: float | None
    status: str
    note: str
    horizontal_kN: float = 0.0
    Rd_inclined_kN: float | None = None
    utilization_inclined: float | None = None


@dataclass(frozen=True)
class SlidingScreen:
    condition: str
    combination: str
    H_contact_kN: float
    R_no_passive_kN: float | None
    utilization: float | None
    status: str
    note: str
    pad_index: int | None = None


def _f(value: Any) -> float:
    number=float(value)
    if not isfinite(number):
        raise ValueError('Parâmetro não finito.')
    return number


def _soil_inputs(soil: Any, combination: str, depth: float):
    if combination not in ('C1','C2'):
        raise ValueError('Triagem GEO apenas para C1/C2.')
    if getattr(soil,'geotechnical_input_mode','parameters')!='parameters':
        raise ValueError('Necessários parâmetros geotécnicos de resistência.')
    if depth < 0 or _f(getattr(soil,'water_table_depth',0)) <= depth:
        raise ValueError('Nível freático na/acima da base: requer análise de tensões efetivas e subpressão.')
    if getattr(soil,'analysis_mode','both') not in ('drained','undrained','both'):
        raise ValueError('Condição de drenagem desconhecida.')
    if getattr(soil,'include_passive_resistance',False):
        # Nunca usar automaticamente parcela passiva no resultado.
        pass


def bearing_screen(pad_index: int, B_eff: float, L_eff: float, V: float,
                   soil: Any, combination: str, condition: str,
                   embedment_m: float, base_inclination_deg: float = 0.) -> BearingScreen:
    """Rd com H=0: só permite um diagnóstico preliminar, nunca aprovação.

    D.1/D.2: base horizontal, solo uniforme representado pelos parâmetros de
    entrada, forma retangular efetiva; sem interação entre sapatas e sem inclinação
    da superfície. Não usa qmax Winkler como tensão resistente.
    """
    base_note=('Rd(H=0) é capacidade de referência otimista do Anexo D, sem '
               'inclinação de carga, interação entre sapatas ou estratigrafia; '
               'não constitui aprovação GEO.')
    try:
        _soil_inputs(soil,combination,_f(embedment_m))
        B,L,V=(_f(B_eff),_f(L_eff),_f(V))
        if min(B,L,V)<=0 or B>L+1e-9:
            # Anexo D usa B' como dimensão menor; efetua ordenação explicitamente.
            if min(B,L,V)<=0:
                raise ValueError('Área eficaz ou força não positiva.')
        if abs(_f(base_inclination_deg))>1e-10:
            raise ValueError('Inclinação da base não tratada nesta triagem.')
        b,l=sorted((B,L));area=b*l
        class _GeoDepth:
            D = float(embedment_m)
        # As funções de sobrecarga são as mesmas usadas pelo módulo EC7 existente.
        if condition=='drained':
            phi=_f(soil.phi_k_deg)
            c=_f(soil.c_k)
            if not (0<phi<89.0) or c<0:raise ValueError('φ′/c′ fora de domínio.')
            gp=1.25 if combination=='C2' else 1.0
            phid=atan(tan(radians(phi))/gp)
            cd=c/gp
            Nq=exp(pi*tan(phid))*tan(pi/4+phid/2)**2
            Nc=(Nq-1)/tan(phid)
            Ng=2*(Nq-1)*tan(phid)
            sq=1+b/l*sin(phid)
            sc=(sq*Nq-1)/(Nq-1)
            sg=1-0.3*b/l
            q=effective_overburden(soil,embedment_m)
            gam=effective_gamma_below_base(soil,embedment_m,b)
            # O termo Ng pressupõe base rugosa δ≥φ'/2 (Anexo D).
            rough=_f(soil.interface_delta_ratio)>=0.5
            rd=area*(cd*Nc*sc+q*Nq*sq+(.5*gam*b*Ng*sg if rough else 0.))
            note=base_note+(' Base não suficientemente rugosa: termo Nγ omitido.' if not rough else '')
        elif condition=='undrained':
            cu=_f(soil.cu_k)
            if cu<=0:raise ValueError('cu,k deve ser positivo.')
            cud=cu/(1.40 if combination=='C2' else 1.)
            sc=1+.2*b/l
            q=total_overburden(soil,embedment_m)
            rd=area*((pi+2)*cud*sc+q)
            note=base_note
        else:
            raise ValueError('Condição de drenagem desconhecida.')
        if not isfinite(rd) or rd<=0:raise ValueError('Resistência não positiva/não finita.')
        utilization=V/rd
        status='ALERTA — TRIAGEM DESFAVORÁVEL' if utilization>1.+1e-10 else 'TRIAGEM FAVORÁVEL — VERIFICAR'
        return BearingScreen(pad_index,condition,combination,V,area,rd,utilization,status,note)
    except (ValueError,ArithmeticError,OverflowError,TypeError,AttributeError) as exc:
        return BearingScreen(pad_index,condition,combination,float(V),max(0.,float(B_eff)*float(L_eff)),
                             None,None,'NÃO CALCULADO',str(exc)+' '+base_note)



def inclined_bearing_screen(pad_index: int, B_eff: float, L_eff: float, V: float,
                            H_B: float, H_L: float, soil: Any, combination: str,
                            condition: str, embedment_m: float,
                            base_inclination_deg: float = 0.) -> BearingScreen:
    """Triagem Anexo D com inclinação H, a partir das reacções por sapata.

    H_B/H_L nas direções geométricas B e L da sapata original. A carga
    horizontal é obtida das reações solo-estrutura equilibradas, NÃO das
    reações isoladas dos pilares. Não representa verificação GEO completa.
    """
    h0=bearing_screen(pad_index,B_eff,L_eff,V,soil,combination,condition,
                      embedment_m,base_inclination_deg)
    note=('Inclinação de carga do Anexo D (D.1/D.2), reações individuais de '
          'contacto; modelo Winkler/ASDimplex e combinações DA1 requerem '
          'validação geotécnica independente. Não é aprovação GEO.')
    try:
        hb,hl,H=(_f(H_B),_f(H_L),hypot(_f(H_B),_f(H_L)))
        if h0.Rd_H0_kN is None:
            raise ValueError('Não existe capacidade H=0 válida: '+h0.note)
        if H<1e-12:
            return BearingScreen(pad_index,condition,combination,float(V),
                h0.area_eff_m2,h0.Rd_H0_kN,float(h0.utilization_H0),
                'TRIAGEM FAVORÁVEL — VERIFICAR' if h0.utilization_H0<=1 else
                'ALERTA — TRIAGEM DESFAVORÁVEL',note,0.,h0.Rd_H0_kN,h0.utilization_H0)
        B,L,V=map(_f,(B_eff,L_eff,V));area=B*L
        if min(B,L,V)<=0:raise ValueError('Geometria/carga não positiva.')
        b,l=sorted((B,L))
        if B>L:hb,hl=hl,hb
        # Expoente combinado para o ângulo da carga com os eixos curtos/longos.
        mB=(2+b/l)/(1+b/l)
        mL=(2+l/b)/(1+l/b)
        m=(mB*hb**2+mL*hl**2)/(H**2)
        if condition=='drained':
            phi=_f(soil.phi_k_deg)
            phid=atan(tan(radians(phi))/(1.25 if combination=='C2' else 1.))
            cd=_f(soil.c_k)/(1.25 if combination=='C2' else 1.)
            t=tan(phid);Nq=exp(pi*t)*tan(pi/4+phid/2)**2
            Nc=(Nq-1)/t; Ng=2*(Nq-1)*t
            denominator=V+area*cd/t
            if denominator<=0 or H>=denominator:
                raise ValueError('H excede o domínio da expressão de inclinação drenada.')
            fraction=1-H/denominator
            iq=fraction**m; ig=fraction**(m+1)
            ic=max(0.,iq-(1-iq)/(Nc*t))
            sq=1+b/l*sin(phid);sc=(sq*Nq-1)/(Nq-1);sg=1-.3*b/l
            q=effective_overburden(soil,embedment_m)
            gam=effective_gamma_below_base(soil,embedment_m,b)
            rough=_f(soil.interface_delta_ratio)>=.5
            rd=area*(cd*Nc*sc*ic+q*Nq*sq*iq+
                     (.5*gam*b*Ng*sg*ig if rough else 0.))
        elif condition=='undrained':
            cu=_f(soil.cu_k)/(1.40 if combination=='C2' else 1.)
            if cu<=0 or H>area*cu:
                raise ValueError('H excede A′×cu,d ou cu inválido (D.3).')
            ic=.5*(1+sqrt(max(0.,1-H/(area*cu))))
            sc=1+.2*b/l
            q=total_overburden(soil,embedment_m)
            rd=area*((pi+2)*cu*sc*ic+q)
        else:
            raise ValueError('Condição de drenagem não suportada.')
        if not isfinite(rd) or rd<=0 or rd>h0.Rd_H0_kN*(1+1e-8):
            raise ValueError('Resistência inclinada não física.')
        util=V/rd
        status=('ALERTA — TRIAGEM DESFAVORÁVEL' if util>1+1e-10
                else 'TRIAGEM FAVORÁVEL — VERIFICAR')
        return BearingScreen(pad_index,condition,combination,V,area,
                             h0.Rd_H0_kN,h0.utilization_H0,status,note,H,rd,util)
    except (ValueError,TypeError,ArithmeticError,OverflowError,AttributeError) as exc:
        return BearingScreen(pad_index,condition,combination,float(V),
                             max(0.,float(B_eff)*float(L_eff)),
                             h0.Rd_H0_kN,h0.utilization_H0,
                             'NÃO CALCULADO',str(exc)+' '+note,
                             hypot(float(H_B),float(H_L)))

def sliding_screen(normal_forces: tuple[float,...], Hxy: tuple[float,float] | None,
                   areas: tuple[float,...],soil: Any, combination: str,
                   condition: str, embedment_m: float,
                   pad_index: int | None = None) -> SlidingScreen:
    """Triagem GLOBAL de atrito/adherência de base, sem resistência passiva.

    Soma das capacidades de contacto apenas como estimativa superior para o
    conjunto; não modela repartição de H, Mz nem interface real sob cada sapata.
    """
    note=('R sem resistência passiva e sem interação H–Mz; repartição horizontal '
          'entre sapatas não validada; pressões/reação do modelo MEF não são '
          'resistência geotécnica. Não constitui verificação §6.5.3.')
    H=float('nan')
    try:
        if Hxy is None:raise ValueError('Força horizontal do contacto 3D indisponível.')
        H=hypot(*(_f(v) for v in Hxy))
        _soil_inputs(soil,combination,_f(embedment_m))
        if len(normal_forces) not in (1,2) or len(normal_forces)!=len(areas):
            raise ValueError('Exige-se uma sapata ou um conjunto de duas.')
        N=tuple(_f(v) for v in normal_forces)
        A=tuple(_f(v) for v in areas)
        if min(*N,*A)<=0:raise ValueError('Contacto ou área eficaz não positiva.')
        if condition=='drained':
            phi=_f(soil.phi_k_deg)
            ratio=_f(soil.interface_delta_ratio)
            if not (0<phi<89) or not (0<=ratio<=1):raise ValueError('Atrito na interface inválido.')
            phid=atan(tan(radians(phi))/(1.25 if combination=='C2' else 1.))
            delta=min(phid,ratio*phid)
            rd=sum(N)*tan(delta)
        elif condition=='undrained':
            cu=_f(soil.cu_k)
            if cu<=0:raise ValueError('cu,k não positivo.')
            rd=sum(A)*(cu/(1.40 if combination=='C2' else 1.))
            if soil.base_air_water_access:rd=min(rd,.4*sum(N))
        else:raise ValueError('Drenagem desconhecida.')
        util=H/rd if rd>0 else float('inf')
        status='ALERTA — TRIAGEM DESFAVORÁVEL' if util>1+1e-10 else 'TRIAGEM FAVORÁVEL — VERIFICAR'
        return SlidingScreen(condition,combination,H,rd,util,status,note,pad_index)
    except (ValueError,TypeError,OverflowError,ArithmeticError,AttributeError) as exc:
        return SlidingScreen(condition,combination,H,None,None,'NÃO CALCULADO',str(exc)+' '+note,pad_index)
