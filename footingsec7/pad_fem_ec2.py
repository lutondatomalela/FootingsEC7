"""Triagem EC2 das DUAS sapatas a partir de resultantes ShellMITC4 em ELU.

NÃO é o dimensionamento final. ShellMITC4 devolve 4 pontos de Gauss ×
(P11,P22,P12,M11,M22,M12,V13,V23), em kN/m e kNm/m para um
modelo kN-m; direção local 1 = aresta do elemento (B), direção 2 = (L).
Usa |M11|+|M12| e |M22|+|M12| por direção como procura preliminar
conservadora nas duas faces; não identifica a face tracionada, não
verifica punçoamento/corte/resistência ao arrancamento/ancoragens nem
regiões D. As propostas NÃO constituem EC2 OK.
"""
from __future__ import annotations
from dataclasses import dataclass
from math import isfinite, pi, sqrt, cos, sin, radians
from typing import Sequence

from .data import Materials, STANDARD_REBAR_SPACINGS_MM, LONGITUDINAL_BAR_DIAMETERS_MM
from .foundation import concrete_properties, shear_resistance_vrdc
from .opensees_3d import OpenSees3DResult, Mesh3D
from .critical_sections import PadCriticalSections


@dataclass(frozen=True)
class PadDirectionReview:
    direction: str
    m_env_kNm_m: float
    m_torsion_kNm_m: float
    shear_env_kN_m: float
    as_min_mm2_m: float
    as_required_mm2_m: float
    diameter_mm: int | None
    spacing_mm: float | None
    as_provided_mm2_m: float | None
    mrd_kNm_m: float | None
    feasible: bool
    # Triagem de corte por largura de 1 m; NÃO representa a secção crítica EC2.
    effective_depth_mm: float | None = None
    shear_vrdc_kN_m: float | None = None
    shear_ratio: float | None = None
    shear_screen: str = 'SEM TRIAGEM'


@dataclass(frozen=True)
class PunchingGeometryPreflight:
    """Apenas geometria para preparar os perímetros EC2 6.4.

    NÃO é uma verificação ao punçoamento: faltam VEd, beta, distribuição de
    pressões, perímetros efetivos, interação com viga e armaduras.
    """
    pad_index: int
    status: str
    detail: str
    free_edge_m: tuple[float,float,float,float]  # -B, +B, -L, +L
    two_d_m: float
    column_b_m: float
    column_l_m: float


def punching_geometry_preflight(mesh: Mesh3D, *, pad_index: int,
                                column_b_m: float, column_l_m: float,
                                pad_h_m: float, cover_m: float) -> PunchingGeometryPreflight:
    """Mede afastamentos reais entre FACES do pilar e contorno da sapata.

    O referencial é o de cada sapata (orientação própria); não o da viga.
    Pressupõe faces do pilar alinhadas aos eixos da sapata. Para pilares
    rodados/circulares essa hipótese exige outra geometria e é bloqueada.
    """
    vals=(column_b_m,column_l_m,pad_h_m,cover_m)
    if pad_index not in (0,1) or not all(isfinite(float(x)) for x in vals):
        raise ValueError('Pré-controlo de punçoamento: entradas inválidas.')
    if min(column_b_m,column_l_m,pad_h_m)<=0 or cover_m<0:
        raise ValueError('Pré-controlo de punçoamento: dimensões inválidas.')
    if len(mesh.centers)!=2 or len(mesh.pads)!=2:
        raise ValueError('Pré-controlo de punçoamento: malha do conjunto incompleta.')
    pad=mesh.pads[pad_index]
    tags={n.tag:n for n in mesh.nodes}
    pt=tags.get(mesh.centers[pad_index])
    if pt is None or pt.pad!=pad_index:
        raise ValueError('Pré-controlo de punçoamento: nó do pilar inválido.')
    az=pad.rotation_deg if pad.rotation_deg is not None else mesh.azimuth_deg
    co,si=cos(radians(az)),sin(radians(az))
    axis_co,axis_si=cos(radians(mesh.azimuth_deg)),sin(radians(mesh.azimuth_deg))
    cx=axis_co*pad.center_x-axis_si*pad.center_t
    cy=axis_si*pad.center_x+axis_co*pad.center_t
    dx=pt.x-cx;dy=pt.y-cy
    u=co*dx+si*dy
    v=-si*dx+co*dy
    distances=(pad.B/2+u-column_b_m/2,
               pad.B/2-u-column_b_m/2,
               pad.L/2+v-column_l_m/2,
               pad.L/2-v-column_l_m/2)
    d=(pad_h_m-cover_m)*1000.-48.
    if d<=0: raise ValueError('Pré-controlo de punçoamento: altura útil não positiva.')
    two_d=2*d/1000.
    if any(x < -1.e-8 for x in distances):
        status='GEOMETRIA INVÁLIDA'
        detail='Pilar excede a sapata: rever implantação e dimensões.'
    elif any(x < two_d for x in distances):
        status='PERÍMETRO INTERCETADO'
        detail='A linha de referência a 2d encontra um bordo livre; perímetro EC2 deve ser recortado/avaliado especificamente.'
    else:
        status='SEM INTERCEÇÃO A 2d'
        detail='Contorno a 2d cabe geometricamente na sapata, mas resistência ao punçoamento NÃO verificada.'
    return PunchingGeometryPreflight(pad_index,status,detail,tuple(float(x) for x in distances),
                                     two_d,float(column_b_m),float(column_l_m))


@dataclass(frozen=True)
class PadShellEC2Review:
    pad_index: int
    status: str
    detail: str
    combination: str
    element_count: int = 0
    B: PadDirectionReview | None = None
    L: PadDirectionReview | None = None
    punching_geometry: PunchingGeometryPreflight | None = None
    critical_sections: PadCriticalSections | None = None
    section_shear: object | None = None  # Triagem dos cortes físicos elegíveis (v1.48)
    pending_checks: tuple[str, ...] = (
        'Punçoamento e corte unidirecional, com esforço da viga e perímetros válidos',
        'Ancoragens, transferência pilar–sapata e ligação viga–sapata (regiões D)',
        'Mapeamento rigoroso de faces, armaduras de canto e contornos',
        'Fendilhação/durabilidade/assentamentos ELS e deformabilidade real do solo',
        'Convergência da malha e confirmação independente dos esforços ShellMITC4',
        'Resistência GEO, EQU e critérios do estudo geotécnico',
    )


def _direction(direction: str, moment:float, torsion:float, shear:float,
               materials:Materials, h:float, cover:float)->PadDirectionReview:
    prop=concrete_properties(materials)
    fctm,fcd,fyd=prop['fctm'],prop['fcd'],prop['fyd']
    lam,eta=prop['lambda'],prop['eta']
    # Espessura e recobrimento em m. Duas direções ortogonais são
    # fisicamente dispostas em duas camadas diferentes. Antes de conhecer
    # a disposição final, reservar 1,5 × Ømáximo (32 mm) para o eixo do
    # varão da camada mais profunda: evita d otimista na direção 2.
    d=(h-cover)*1000.-48.
    if d <= 0 or min(fcd,fyd,lam,eta,materials.fyk)<=0:
        raise ValueError('EC2 sapata MEF: d efetivo ou propriedades de materiais inválidos.')
    b=1000.0
    asmin=max(.26*fctm/materials.fyk,.0013)*b*d
    xlim=(.45 if materials.fck<=50 else .35)*d
    a=eta*fcd*b*lam
    cap=a*xlim*(d-.5*lam*xlim)/1e6
    demand=max(0.,moment)
    possible=demand<=cap+1e-9
    if possible:
        disc=max(0.,d*d-2*lam*demand*1e6/a)
        x=(d-sqrt(disc))/lam
        req=max(asmin,a*x/fyd)
    else:
        req=max(asmin,a*xlim/fyd)
    selected=None
    if possible:
        for diameter in LONGITUDINAL_BAR_DIAMETERS_MM:
            for spacing in STANDARD_REBAR_SPACINGS_MM:
                provided=(pi*diameter**2/4)*1000./spacing
                xprov=provided*fyd/a
                if (provided+1e-8>=req and xprov<=xlim+1e-8):
                    mrd=provided*fyd*(d-.5*lam*xprov)/1e6
                    if mrd+1e-8>=demand:
                        candidate=(provided,diameter,float(spacing),mrd)
                        if selected is None or candidate[0] < selected[0]-1e-8:
                            selected=candidate
    # O máximo Q em pontos Gauss pode NÃO coincidir com o esforço transverso
    # no perímetro crítico a d da face do pilar. Comparação diagnóstico, não EC2 OK.
    # A armadura indicada ainda não está amarrada nem atribuída à face tracionada;
    # por isso, ρl e VRd,c não podem ser usados como resistência FINAL.
    if selected is not None:
        vrdc, _, _=shear_resistance_vrdc(selected[0], d, materials)
        ratio=shear/vrdc if vrdc>0 else float('inf')
        screen='EXCEDÊNCIA INDICATIVA' if ratio>1.+1.e-9 else 'INFERIOR AO LIMIAR INDICATIVO'
    else:
        vrdc=ratio=None
        screen='SEM ARMADURA PROPOSTA'
    return PadDirectionReview(direction,demand,torsion,shear,asmin,req,
           selected[1] if selected else None,selected[2] if selected else None,
           selected[0] if selected else None,selected[3] if selected else None,
           selected is not None,d,vrdc,ratio,screen)


def review_pad_shell_ec2(result:OpenSees3DResult, *, pad_index:int,
                          combination:str, pad_h_m:float, cover_m:float,
                          materials:Materials)->PadShellEC2Review:
    """Propostas bidirecionais para sapata, apenas quando ELU e MEF completo.

    Rejeita vetores truncados, etiquetas repetidas, dados não finitos e
    extração parcial: não calcula armadura a partir de malha incompleta.
    """
    if pad_index not in (0,1): raise ValueError('EC2 sapata: índice inválido.')
    if not all(isfinite(float(v)) for v in (pad_h_m,cover_m)) or pad_h_m<=0 or cover_m<0:
        raise ValueError('EC2 sapata: espessura/recobrimento inválidos.')
    if not isinstance(combination,str) or not combination.strip():
        raise ValueError('EC2 sapata: combinação obrigatória.')
    if not combination.strip().upper().startswith('ELU'):
        return PadShellEC2Review(pad_index,'NÃO APLICÁVEL',
              'Uma combinação ELS não pode ser usada para pré-dimensionar a resistência EC2 em ELU.',combination)
    if not result.executed or result.status!='EXECUTADO — VERIFICAR':
        return PadShellEC2Review(pad_index,'NÃO CALCULADO',
              'Sem análise MEF 3D executada e auditada.',combination)
    # Limite de plausibilidade do modelo elástico linear Winkler (NÃO
    # limite de assentamento EC7). Evita dimensionar a partir de
    # deslocamentos de metros devido a ks em unidades erradas.
    s_mm=(result.settlement_edge_mm if pad_index==0 else result.settlement_inner_mm)
    if s_mm is not None and (not isfinite(float(s_mm)) or abs(s_mm)>250.*pad_h_m):
        return PadShellEC2Review(pad_index,'FORA DO DOMÍNIO',
              'Deslocamento vertical superior a 25% da espessura da placa; '
              'rever ks/unidades e hipótese de pequenas deformações. '
              'Limiar diagnóstico, NÃO limite normativo de assentamento.',combination)
    shells=result.shell_forces_local
    if not shells or len(shells)!=result.mesh_shells:
        return PadShellEC2Review(pad_index,'NÃO CALCULADO',
              'Resultantes ShellMITC4 ausentes ou extração incompleta da malha.',combination)
    seen=set(); groups={0:[],1:[]}
    for tag,pad,vec in shells:
        if type(tag)!=int or tag<=0 or tag in seen or pad not in (0,1):
            return PadShellEC2Review(pad_index,'NÃO CALCULADO',
                    'Etiquetas duplicadas ou associação de sapatas inválida.',combination)
        seen.add(tag)
        if len(vec)!=32 or not all(isfinite(float(v)) for v in vec):
            return PadShellEC2Review(pad_index,'NÃO CALCULADO',
                    'Resultantes ShellMITC4 não finitas ou comprimento incorreto.',combination)
        groups[pad].append(vec)
    if not groups[0] or not groups[1]:
        return PadShellEC2Review(pad_index,'NÃO CALCULADO',
              'A extração não inclui as duas sapatas.',combination)
    data=groups[pad_index]
    # 4 pontos Gauss por elemento; não promediar picos ou singularidades.
    mB=max(abs(v[8*i+3])+abs(v[8*i+5]) for v in data for i in range(4))
    mL=max(abs(v[8*i+4])+abs(v[8*i+5]) for v in data for i in range(4))
    m12=max(abs(v[8*i+5]) for v in data for i in range(4))
    vB=max(abs(v[8*i+6]) for v in data for i in range(4))
    vL=max(abs(v[8*i+7]) for v in data for i in range(4))
    try:
        B=_direction('B (eixo local 1)',mB,m12,vB,materials,pad_h_m,cover_m)
        L=_direction('L (eixo local 2)',mL,m12,vL,materials,pad_h_m,cover_m)
    except ValueError as exc:
        return PadShellEC2Review(pad_index,'NÃO CALCULADO',str(exc),combination,len(data))
    status='PROPOSTA — VERIFICAR' if B.feasible and L.feasible else 'REVER SECÇÃO'
    if B.shear_screen=='EXCEDÊNCIA INDICATIVA' or L.shear_screen=='EXCEDÊNCIA INDICATIVA':
        status='REVER CORTE — TRIAGEM'
    note=('Envolvente elástica de 4 pontos de Gauss/placa, incluindo |M12|; '
          'proposta simétrica superior/inferior conservadora por não atribuir face. '
          'A hipótese de placa linear não fendilhada e os picos de malha '
          'não são um dimensionamento EC2 validado. '
          'Corte apenas TRIAGEM: Q nos pontos Gauss comparado com VRd,c (§6.2.2); NÃO é VEd numa secção crítica a d, '
          'nem comprova a continuidade/ancoragem de Asl. '
          'Punçoamento, corte final, regiões D, ancoragens e GEO/ELS pendentes.')
    return PadShellEC2Review(pad_index,status,note,combination,len(data),B,L)
