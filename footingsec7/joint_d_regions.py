"""EC2 §6.5/§8.4 — auditoria geométrica das zonas D das vigas de equilíbrio.

Não dimensiona escoras/tirantes nem verifica a interface. Usa a transferência
nodal real do OpenSees como procura de ligação e faz APENAS um ensaio de
viabilidade de amarração RETA da armadura longitudinal proposta na direção
para fora do pilar, dentro da sapata. Comprimentos e resultados em mm.

A impossibilidade geométrica não prova rotura: ganchos, acopladores e soluções
alternativas requerem projeto próprio. Uma folga suficiente também NÃO aprova
ancoragens: fendilhação, recobrimento real, cintagem, nós e sobreposição continuam
por verificar. Só executar com esforços 3D ELU auditados.
"""
from __future__ import annotations
from dataclasses import dataclass
from math import hypot, isfinite, cos, sin, radians
from typing import Sequence

from .data import Materials
from .foundation import concrete_properties
from .opensees_3d import Mesh3D, _footprint_xy
from .joint_transfer import JointTransferAudit


@dataclass(frozen=True)
class DRegionJointReview:
    pad_index: int
    status: str
    detail: str
    force_kN: tuple[float,float,float]
    moment_kNm: tuple[float,float,float]
    axial_beam_kN: float | None = None
    shear_transverse_kN: float | None = None
    overhang_from_column_face_mm: float | None = None
    usable_straight_length_mm: float | None = None
    bar_diameter_mm: float | None = None
    fbd_MPa: float | None = None
    lb_rqd_mm: float | None = None
    lb_screen_mm: float | None = None
    available_to_required_ratio: float | None = None


def straight_bond_screen(phi_mm:float, materials:Materials,
                         *, eta1:float=.7, sigma_sd_MPa:float|None=None) -> tuple[float,float,float]:
    """EC2 8.4.2–8.4.4, barra reta: fator α1..α5 = 1 (conservador).

    Com η1=0,7 não se pressupõem boas condições de aderência. Com σsd=fyd
    ensaia-se a tensão máxima de projeto da armadura, não a tensão real.
    fctd é limitado ao valor C60/75 para o cálculo de fbd (8.4.2).
    """
    if not isfinite(float(phi_mm)) or not 0<phi_mm<=40:
        raise ValueError('EC2 8.4: diâmetro de varão inválido.')
    if eta1 not in (.7,1.):
        raise ValueError('EC2 8.4: eta1 deve ser 0,7 ou 1,0.')
    cp=concrete_properties(materials)
    cap=concrete_properties(Materials(fck=60.,gamma_c=materials.gamma_c))['fctd']
    fctd=min(cp['fctd'],cap)
    eta2=1.0 if phi_mm<=32. else (132.-phi_mm)/100.
    fbd=2.25*eta1*eta2*fctd
    stress=cp['fyd'] if sigma_sd_MPa is None else float(sigma_sd_MPa)
    if not isfinite(stress) or stress<=0 or stress>cp['fyd']+1e-8 or not isfinite(fbd) or fbd<=0:
        raise ValueError('EC2 8.4: materiais ou tensão do aço inválidos.')
    lbrqd=(phi_mm/4.)*(stress/fbd)
    # EC2 8.4.4(1): barra reta α1..α5 = 1, tensão (não compressão).
    lbmin=max(.3*lbrqd,10*phi_mm,100.)
    return fbd,lbrqd,max(lbrqd,lbmin)


def _geometry(mesh:Mesh3D,k:int,column_b:float,column_l:float,cover:float)->tuple[float,float]:
    """Projeção ao longo da extensão da viga, em direção contrária ao vão.

    Parte da posição do nó do pilar, não do centro geométrico da sapata.
    Folga conservadora = limite do betão - face exterior projetada do pilar.
    """
    if len(mesh.centers)!=2 or mesh.beam_line_xy is None:
        raise ValueError('Zona D: faltam pontos da viga.')
    for v in (column_b,column_l,cover):
        if not isfinite(float(v)):
            raise ValueError('Zona D: dimensões não finitas.')
    if min(column_b,column_l)<=0 or cover<0:
        raise ValueError('Zona D: dimensões de pilar/recobrimento inválidas.')
    line=mesh.beam_line_xy
    vx=line[1][0]-line[0][0];vy=line[1][1]-line[0][1]
    dist=hypot(vx,vy)
    if dist<1e-8:raise ValueError('Zona D: distância entre pilares nula.')
    ux=(vx/dist)*(-1 if k==0 else 1)
    uy=(vy/dist)*(-1 if k==0 else 1)
    corners=_footprint_xy(mesh.pads[k],mesh.azimuth_deg)
    a,b,d=corners[0],corners[1],corners[3]
    eb=((b[0]-a[0])/mesh.pads[k].B,(b[1]-a[1])/mesh.pads[k].B)
    el=((d[0]-a[0])/mesh.pads[k].L,(d[1]-a[1])/mesh.pads[k].L)
    px,py=line[k]
    sb=(px-a[0])*eb[0]+(py-a[1])*eb[1]
    sl=(px-a[0])*el[0]+(py-a[1])*el[1]
    db=ux*eb[0]+uy*eb[1]
    dl=ux*el[0]+uy*el[1]
    distances=[]
    inset=[]
    for p,u,span in ((sb,db,mesh.pads[k].B),(sl,dl,mesh.pads[k].L)):
        if abs(u)>1e-12:
            gap=span-p if u>0 else p
            distances.append(gap/abs(u))
            inset.append((gap-cover)/abs(u))
    if not distances:raise ValueError('Zona D: direção de viga degenerada.')
    edge_distance=min(distances)
    if edge_distance<=0 or sb<=0 or sl<=0 or sb>=mesh.pads[k].B or sl>=mesh.pads[k].L:
        raise ValueError('Zona D: pilar fora da sapata.')
    half_projected=(abs(db)*column_b+abs(dl)*column_l)/2.
    # Não contar comprimento dentro da projeção do pilar, nem o recobrimento.
    overhang=max(0.,edge_distance-half_projected)
    # O recobrimento mede-se na normal de cada face. O bordo
    # condicionante pode mudar ao recuar o contorno da sapata.
    usable=max(0.,min(inset)-half_projected)
    start_b=sb+db*half_projected
    start_l=sl+dl*half_projected
    if min(start_b,start_l,mesh.pads[k].B-start_b,mesh.pads[k].L-start_l)<cover-1e-12:
        usable=0.
    return 1000*overhang,1000*usable


def review_joint_d_regions(mesh:Mesh3D, audit:JointTransferAudit, *,
                           combination:str, column_sizes_m:Sequence[tuple[float,float]],
                           cover_m:float, materials:Materials,
                           bar_diameter_mm:float|None,
                           column_shapes:Sequence[str]=('rectangular','rectangular')) -> tuple[DRegionJointReview,...]:
    """ELU only, two joints; never reports EC2 approval.

    Forces/moments are transferred to the plate reference plane. The beam
    axial component is a diagnostic demand, *not* the complete tie force.
    """
    if not isinstance(combination,str) or not combination.upper().strip().startswith('ELU'):
        raise ValueError('Zona D: exige combinação ELU identificada.')
    if not isfinite(float(cover_m)) or cover_m<0:
        raise ValueError('Zona D: recobrimento inválido.')
    if len(column_sizes_m)!=2 or len(column_shapes)!=2:
        raise ValueError('Zona D: requer dois pilares.')
    if audit.status!='DIAGNÓSTICO — VERIFICAR' or len(audit.joints)!=2:
        raise ValueError('Zona D: auditoria nodal incompleta.')
    if bar_diameter_mm is not None:
        fbd,lbrqd,lb=straight_bond_screen(bar_diameter_mm,materials)
    else:
        fbd=lbrqd=lb=None
    x0,y0=mesh.beam_line_xy[0];x1,y1=mesh.beam_line_xy[1]
    d=hypot(x1-x0,y1-y0)
    if d<=0:raise ValueError('Zona D: linha de viga nula.')
    ux,uy=(x1-x0)/d,(y1-y0)/d
    reviews=[]
    for k in range(2):
        joint=next((j for j in audit.joints if j.pad_index==k),None)
        if joint is None:raise ValueError('Zona D: ligação em falta.')
        force=joint.pad_joint_force_kN;moment=joint.pad_joint_moment_kNm
        if not all(isfinite(float(v)) for v in (*force,*moment)):
            raise ValueError('Zona D: ações não finitas.')
        parallel=force[0]*ux+force[1]*uy
        transverse=-force[0]*uy+force[1]*ux
        if column_shapes[k]!='rectangular':
            reviews.append(DRegionJointReview(k,'GEOMETRIA NÃO SUPORTADA — VERIFICAR',
                'Pilar não retangular: não inferir face projetada nem comprimento de ancoragem.',
                force,moment,parallel,transverse))
            continue
        try:
            overhang,usable=_geometry(mesh,k,*column_sizes_m[k],cover_m)
        except ValueError as exc:
            reviews.append(DRegionJointReview(k,'GEOMETRIA NÃO CONFIRMADA — VERIFICAR',
                str(exc),force,moment,parallel,transverse))
            continue
        if lb is None:
            status='SEM ARMADURA DEFINIDA — VERIFICAR'
            note='Não existe diâmetro de armadura longitudinal proposto para a viga.'
            ratio=None
        else:
            ratio=usable/lb
            status=('COMPRIMENTO RETO INSUFICIENTE — VERIFICAR' if usable+1e-7<lb
                    else 'GEOMETRIA POTENCIALMENTE COMPATÍVEL — VERIFICAR')
            note=('Comprimento reto insuficiente para ensaio conservador EC2 8.4; '
                  'rever dimensões ou desenvolver gancho/acoplador/solução de ancoragem.'
                  if usable+1e-7<lb else
                  'Espaço geométrico nominal disponível; aderência, separações, '
                  'regiões D e amarração real continuam por verificar.')
        reviews.append(DRegionJointReview(k,status,
            note+' Ações 6D/escoras e tirantes/ancoragens NÃO estão dimensionadas.',
            force,moment,parallel,transverse,overhang,usable,
            bar_diameter_mm,fbd,lbrqd,lb,ratio))
    return tuple(reviews)
