"""Análise do vão livre e pré-dimensionamento EC2 de vigas de equilíbrio.

Não substitui modelo de rigidez, regiões D, ancoragens ou verificação final de projeto.
O diagrama representa a hipótese de pressões uniformes das duas sapatas;
na zona livre a viga recebe apenas o seu peso próprio (sem reação do solo).
"""
from __future__ import annotations
from dataclasses import dataclass
from math import pi, sqrt, isfinite
from typing import Dict

from .data import Materials
from .foundation import concrete_properties


@dataclass(frozen=True)
class ClearSpanEnvelope:
    x_left: float
    x_right: float
    m_left: float
    m_right: float
    m_max: float
    m_min: float
    x_m_max: float
    x_m_min: float
    v_left: float
    v_right: float
    v_abs_max: float


def clear_span_envelope(x_left: float, x_right: float, moment_left: float,
                        shear_left: float, line_load_down: float) -> ClearSpanEnvelope:
    """Solução exata de V'=−w, M'=V num vão livre de pontos de carga.

    Parâmetros kN, kNm, m e kN/m. Considera o momento no lado interior da
    face esquerda, sem pressão de contacto da viga com o terreno.
    """
    if not all(isfinite(a) for a in (x_left,x_right,moment_left,shear_left,line_load_down)):
        raise ValueError('Dados não finitos no diagrama do vão livre.')
    length=x_right-x_left
    if length<=0 or line_load_down<0:
        raise ValueError('Comprimento do vão livre ou carga distribuída inválidos.')
    def at(dx): return moment_left+shear_left*dx-0.5*line_load_down*dx*dx
    mr=at(length)
    options=[(moment_left,x_left),(mr,x_right)]
    if line_load_down>0:
        xc=shear_left/line_load_down
        if 0<xc<length:options.append((at(xc),x_left+xc))
    mvmax,xmax=max(options,key=lambda z:z[0]); mvmin,xmin=min(options,key=lambda z:z[0])
    vr=shear_left-line_load_down*length
    return ClearSpanEnvelope(x_left,x_right,moment_left,mr,mvmax,mvmin,
                             xmax,xmin,shear_left,vr,max(abs(shear_left),abs(vr)))


@dataclass(frozen=True)
class FaceReinforcement:
    face: str
    m_ed_kNm: float
    as_min_mm2: float
    as_required_mm2: float
    bars: int
    diameter_mm: int
    as_provided_mm2: float
    m_rd_kNm: float
    neutral_axis_mm: float
    feasible: bool
    reason: str


@dataclass(frozen=True)
class ShearReinforcement:
    ved_kN: float
    vrdc_kN: float
    vrdmax_kN: float
    asw_per_s_required_mm2_mm: float
    asw_per_s_min_mm2_mm: float
    legs: int
    diameter_mm: int
    spacing_mm: int
    vrd_s_kN: float
    feasible: bool
    reason: str


@dataclass(frozen=True)
class BeamPreDesign:
    span: ClearSpanEnvelope
    d_mm: float
    bottom: FaceReinforcement
    top: FaceReinforcement
    shear: ShearReinforcement
    # Sem rigidez/compatibilidade e ancoragens não existe aprovação final.


def _flexural_face(face: str, demand_kNm: float, mat: Materials,
                   bw_mm:float, d_mm:float, cover_mm:float, stirrup_dia_mm:float=10.) -> FaceReinforcement:
    prop=concrete_properties(mat)
    fcd=prop['fcd']; fyd=prop['fyd']; lam=prop['lambda']; eta=prop['eta']
    fctm=prop['fctm']
    amin=max(.26*fctm/mat.fyk,.0013)*bw_mm*d_mm
    if min(fcd,fyd,d_mm,bw_mm,lam,eta)<=0:
        raise ValueError('Parâmetros inválidos para verificação EC2 da viga.')
    # Limite conservador de x/d para tratar a secção como simplesmente armada;
    # não é uma alternativa a verificar a ductilidade e eventual armadura de compressão.
    xlimit=(.45 if mat.fck<=50 else .35)*d_mm
    a=eta*fcd*bw_mm*lam
    mlimit=a*xlimit*(d_mm-.5*lam*xlimit)/1e6
    m=max(0.,demand_kNm)
    possible=m<=mlimit+1e-8
    x=0.
    if m>0 and possible:
        # M = a*x*(d-lam*x/2); usar a raiz menor.
        disc=d_mm*d_mm-2.*lam*m*1e6/a
        x=(d_mm-sqrt(max(0.,disc)))/lam
        req=max(amin,a*x/fyd)
    elif m>0:
        x=xlimit
        req=max(amin,a*xlimit/fyd)
    else:req=amin
    chosen=(0,0,0.)
    # Armaduras longitudinais Ø10,12,16,20,25,32; mínimo 2 barras.
    # Limitar barras numa camada aproximadamente em função de largura útil,
    # afastamento mínimo nominal 20 mm (agregados e amarração por conferir).
    for dia in (10,12,16,20,25,32):
        asbar=pi*dia*dia/4
        # Largura disponível usando o recobrimento REAL fornecido pelo projeto,
        # mais o diâmetro do estribo; não um recobrimento fixo de 55 mm.
        # EC2 §8.2: folga >= max(20 mm, Ø, dg+5 mm).
        gap=max(20.,float(dia),mat.max_aggregate_mm+5.)
        bar_centres_width=bw_mm-2*(cover_mm+stirrup_dia_mm+dia/2.)
        maxbars=int(1+bar_centres_width/(dia+gap)) if bar_centres_width>=0 else 0
        for n in range(2,max(2,maxbars)+1):
            provided=n*asbar
            if provided>=req*(1-1e-9) and n<=maxbars:
                if chosen[0]==0 or provided<chosen[2]: chosen=(n,dia,provided)
    feasible=possible and chosen[0]>0
    if chosen[0]>0:
        asprov=chosen[2]
        xprov=min(asprov*fyd/a,d_mm/lam)
        mrd=asprov*fyd*(d_mm-.5*lam*xprov)/1e6
        if xprov>xlimit+1e-8 or mrd+1e-6<m:
            feasible=False
    else:asprov=0.;mrd=0.
    if not possible:reason='Momento superior ao domínio de secção simplesmente armada; rever secção/armadura de compressão.'
    elif not chosen[0]:reason='Armadura requerida não cabe numa camada com as regras geométricas preliminares.'
    elif not feasible:reason='A secção com o arranjo proposto ultrapassa o limite conservador x/d; rever secção/diâmetros.'
    else:reason='Secção preliminar: confirmar recobrimento, espaçamentos, segunda camada, fendilhação e ancoragens.'
    return FaceReinforcement(face,m,amin,req,chosen[0],chosen[1],asprov,mrd,x,feasible,reason)


def _shear_design(ved:float, mat:Materials, bw_mm:float, d_mm:float,
                  as_long_mm2:float)->ShearReinforcement:
    prop=concrete_properties(mat); fcd=prop['fcd']; fyd=prop['fyd']
    k=min(2.,1+sqrt(200./d_mm))
    rho=min(.02,max(0.,as_long_mm2/(bw_mm*d_mm)))
    vmin=.035*k**1.5*sqrt(mat.fck)
    vrdc=max((.18/mat.gamma_c)*k*(100*rho*mat.fck)**(1./3.),vmin)*bw_mm*d_mm/1000.
    cot=2.0; tant=1./cot
    z=.9*d_mm
    nu1=.6*(1-mat.fck/250.)
    vrdmax=bw_mm*z*nu1*fcd/(cot+tant)/1000.
    sw_req=ved*1000./(z*fyd*cot)
    sw_min=.08*sqrt(mat.fck)/mat.fyk*bw_mm
    smax=min(200.,.75*d_mm,600.)
    options=[]
    for dia in (10,12,16):
        area=2*pi*dia*dia/4.
        for s in (100,125,150,175,200):
            if s>smax+1e-9:continue
            ratio=area/s
            if ratio+1e-9>=max(sw_req,sw_min):
                options.append((ratio, s, dia, area))
    if options:
        _,spacing,dia,area=min(options,key=lambda x:(x[0],-x[1]))
        vrd_s=area/spacing*z*fyd*cot/1000.
    else:
        spacing=0;dia=0;vrd_s=0.
    possible=(ved<=vrdmax+1e-9 and bool(options))
    if ved>vrdmax:reason='Esforço transverso excede VRd,max da escora de betão.'
    elif not options:reason='Nenhuma solução de estribos 2 ramos Ø10–16 a 100–200 mm satisfaz o pré-dimensionamento.'
    else:reason='Estribos preliminares: confirmar apoio, regiões D, ancoragens, cargas próximas dos apoios e armadura longitudinal.'
    return ShearReinforcement(ved,vrdc,vrdmax,sw_req,sw_min,2,dia,spacing,vrd_s,possible,reason)


def preliminary_beam_design(span:ClearSpanEnvelope, beam_b_m:float,
                            beam_h_m:float,cover_m:float,mat:Materials) -> BeamPreDesign:
    bw=beam_b_m*1000.
    # Hipótese conservadora: estribo Ø10 e longitudinal até Ø32, uma camada,
    # sem aproveitar armadura de compressão para evitar sobrestimar resistência.
    d=beam_h_m*1000-cover_m*1000-10.-32./2.
    if bw<=0 or d<=0 or not isfinite(d):
        raise ValueError('Dimensões/recobrimento incompatíveis com altura útil da viga.')
    bottom=_flexural_face('inferior',max(0.,span.m_max),mat,bw,d,cover_m*1000.)
    top=_flexural_face('superior',max(0.,-span.m_min),mat,bw,d,cover_m*1000.)
    aslong=min(bottom.as_provided_mm2,top.as_provided_mm2)
    shear=_shear_design(span.v_abs_max,mat,bw,d,aslong)
    return BeamPreDesign(span,d,bottom,top,shear)
