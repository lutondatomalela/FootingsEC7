"""Auditoria independente por volumes livres das secções de sapatas MEF.

Modelo: sapatas ShellMITC4 apoiadas em molas nodais Winkler. As pressões
q(x,y) são *constantes por célula tributária nodal* apenas para integrar
forças externas; isto não é uma interpolação dos esforços internos da shell.
Integram-se q e peso próprio até aos cortes na face do pilar e a d da face.
A viga cruzando uma secção impede classificar o volume exterior como uma
consola de sapata independente. Não são emitidos estados EC2 "OK".

Unidades: m, kN, kPa=kN/m², resultantes por metro de largura (kNm/m,kN/m).
"""
from __future__ import annotations

from dataclasses import dataclass
from math import cos, sin, radians, isfinite
from typing import Sequence

from .opensees_3d import Mesh3D, OpenSees3DResult
from .beam_corridor import CorridorContact, audit_corridor


@dataclass(frozen=True)
class CriticalSectionCut:
    direction: str               # B ou L (eixos locais da sapata)
    side: str                    # - ou +
    reference: str               # FACE_PILAR ou A_D_DA_FACE
    coordinate_m: float          # coordenada local relativamente ao centro da sapata
    cantilever_m: float         # distância da secção ao bordo livre
    outboard_area_m2: float     # parcela exterior à secção
    net_vertical_kN: float | None = None
    moment_kNm: float | None = None  # momento assinado relativamente à secção
    demand_shear_kN_m: float | None = None
    demand_moment_kNm_m: float | None = None
    status: str = 'PENDENTE'
    note: str = ''
    beam_corridor: CorridorContact | None = None


@dataclass(frozen=True)
class PadCriticalSections:
    pad_index: int
    status: str
    detail: str
    cuts: tuple[CriticalSectionCut, ...] = ()
    max_shear_kN_m: float | None = None  # APENAS secções de corte sem viga
    max_moment_kNm_m: float | None = None  # APENAS secções à face sem viga


def _coordinates(mesh: Mesh3D, pad_index: int):
    p = mesh.pads[pad_index]
    a = radians(mesh.azimuth_deg)
    cx = cos(a)*p.center_x-sin(a)*p.center_t
    cy = sin(a)*p.center_x+cos(a)*p.center_t
    az = radians(mesh.azimuth_deg if p.rotation_deg is None else p.rotation_deg)
    ca,sa=cos(az),sin(az)
    def uv(x,y):
        dx,dy=x-cx,y-cy
        return ca*dx+sa*dy,-sa*dx+ca*dy
    return uv


def _intervals(vals: Sequence[float], half: float):
    """Células tributárias na grelha estruturada, incluindo bordos reais."""
    xx=sorted(set(round(float(x),10) for x in vals))
    if len(xx)<3 or abs(xx[0]+half)>1e-8 or abs(xx[-1]-half)>1e-8:
        raise ValueError('Secções críticas: grelha nodal não cobre todo o contorno da sapata.')
    return [(xx[i],(-half if i==0 else (xx[i-1]+xx[i])/2),
                 (half if i==len(xx)-1 else (xx[i]+xx[i+1])/2)) for i in range(len(xx))]


def review_critical_sections(mesh: Mesh3D, result: OpenSees3DResult,
                             *, pad_index: int, column_b_m: float, column_l_m: float,
                             effective_depth_m: float, pad_weight_kN: float,
                             combination: str,
                             beam_width_m: float | None = None) -> PadCriticalSections:
    """Obtém corte a d e flexão à face, por EQUILÍBRIO do balanço exterior.

    Não substitui VEd e MEd EC2: a direção da armadura, passagem de viga,
    anisotropia, torsão, pormenores de pilar, punçoamento e convergência
    local devem ser verificados. Requer a malha EXATA da execução MEF.
    """
    if pad_index not in (0,1): raise ValueError('Índice de sapata inválido.')
    if beam_width_m is not None and (not isfinite(float(beam_width_m)) or beam_width_m<=0):
        raise ValueError('A largura da viga deve ser positiva e finita.')
    vals=(column_b_m,column_l_m,effective_depth_m,pad_weight_kN)
    if not all(isfinite(float(x)) for x in vals) or min(vals[:3])<=0 or pad_weight_kN<0:
        raise ValueError('Secções críticas: geometria, d ou peso próprio inválido.')
    if not isinstance(combination,str) or not combination.strip().upper().startswith('ELU'):
        return PadCriticalSections(pad_index,'NÃO APLICÁVEL',
              'Não usar combinações ELS na extração para dimensionamento de resistência.')
    if not result.executed or result.status!='EXECUTADO — VERIFICAR':
        return PadCriticalSections(pad_index,'NÃO CALCULADO','Não existe resultado MEF executado e auditado.')
    if len(result.mesh_data)!=len(mesh.nodes) or result.mesh_nodes!=len(mesh.nodes):
        return PadCriticalSections(pad_index,'NÃO CALCULADO',
               'Campo de contacto incompatível com a malha utilizada no solver.')
    p=mesh.pads[pad_index]
    uv=_coordinates(mesh,pad_index)
    # Exigir coincidência indexada das posições, e não aproximar por nó próximo.
    contact={}
    for node,(x,y,q,settle,idx) in zip(mesh.nodes,result.mesh_data):
        if idx!=node.pad or abs(x-node.x)>1e-7 or abs(y-node.y)>1e-7 \
                or not all(isfinite(float(a)) for a in (x,y,q,settle)) or q < -1e-6:
            return PadCriticalSections(pad_index,'NÃO CALCULADO',
                'Campo nodal MEF ausente, não finito ou inconsistente com a grelha.')
        contact[node.tag]=max(0.,float(q))
    ns=[n for n in mesh.nodes if n.pad==pad_index]
    coords={n.tag:uv(n.x,n.y) for n in ns}
    try:
        gi=_intervals([coords[n.tag][0] for n in ns],p.B/2)
        gj=_intervals([coords[n.tag][1] for n in ns],p.L/2)
        def locate(z,grid):
            return min(grid,key=lambda a: abs(a[0]-z))[1:]
        cells=[]
        for n in ns:
            u,v=coords[n.tag]
            ulo,uhi=locate(u,gi)
            vlo,vhi=locate(v,gj)
            A=(uhi-ulo)*(vhi-vlo)
            if A<=0 or abs(A-n.area)>max(1e-8,1e-7*n.area):
                raise ValueError('Área tributária inconsistente.')
            cells.append((ulo,uhi,vlo,vhi,contact[n.tag]))
    except (ValueError,TypeError) as exc:
        return PadCriticalSections(pad_index,'NÃO CALCULADO',f'Malha não integrável: {exc}')
    if abs(sum((hi-lo)*(top-bottom) for lo,hi,bottom,top,q in cells)-p.B*p.L)>1e-7:
        return PadCriticalSections(pad_index,'NÃO CALCULADO','Balanço de área da malha falhou.')
    tags={n.tag:n for n in mesh.nodes}
    center=tags.get(mesh.centers[pad_index])
    other=tags.get(mesh.centers[1-pad_index])
    if center is None or other is None:
        return PadCriticalSections(pad_index,'NÃO CALCULADO','Nós de ligação da viga indisponíveis.')
    column_u,column_v=uv(center.x,center.y)
    other_u,other_v=uv(other.x,other.y)
    ribbon_start=(column_u,column_v)
    ribbon_end=(other_u,other_v)
    if column_u-column_b_m/2 < -p.B/2-1e-8 or column_u+column_b_m/2 > p.B/2+1e-8 \
       or column_v-column_l_m/2 < -p.L/2-1e-8 or column_v+column_l_m/2 > p.L/2+1e-8:
        return PadCriticalSections(pad_index,'GEOMETRIA INVÁLIDA','Pilar excede o perímetro da sapata.')
    # A gravidade da própria sapata foi montada em nós: aqui integra-se o
    # mesmo peso próprio por área, nunca volta a somá-lo ao MEF.
    dead=pad_weight_kN/(p.B*p.L)
    cuts=[]
    for direction,limit,column_at,col_size,other_at,transverse_size in (
        ('B',p.B/2,column_u,column_b_m,other_u,p.L),
        ('L',p.L/2,column_v,column_l_m,other_v,p.B)):
        for side in (-1,1):
            for reference,extra in (('FACE_PILAR',0.),('A_D_DA_FACE',effective_depth_m)):
                # coordinate signed in local frame
                cut=column_at+side*(col_size/2+extra)
                available=limit-side*cut
                name='+' if side==1 else '-'
                if available<=1e-9:
                    cuts.append(CriticalSectionCut(direction,name,reference,cut,max(0.,available),0.,
                        status='SEM SECÇÃO',note='Secção no bordo ou fora da sapata: aplicar regra específica de bordo.'))
                    continue
                # Ponto em que a linha de viga centrada entre os pilares
                # atravessa o corte; se atravessar a largura da sapata, a
                # parte exterior NÃO é uma consola sem outras ações internas.
                beam_crosses=False
                denom=other_at-column_at
                if abs(denom)>1e-12:
                    t=(cut-column_at)/denom
                    if 1e-9<t<1.-1e-9:
                        other_transverse=other_v if direction=='B' else other_u
                        column_transverse=column_v if direction=='B' else column_u
                        at=column_transverse+t*(other_transverse-column_transverse)
                        beam_crosses=abs(at)<=transverse_size/2+1e-8
                net=0.; moment=0.; area=0.
                for ulo,uhi,vlo,vhi,q in cells:
                    lo,hi=(ulo,uhi) if direction=='B' else (vlo,vhi)
                    width=(vhi-vlo) if direction=='B' else (uhi-ulo)
                    clipped_lo=max(lo,cut) if side==1 else lo
                    clipped_hi=hi if side==1 else min(hi,cut)
                    dx=max(0.,clipped_hi-clipped_lo)
                    if not dx:continue
                    Ac=dx*width
                    lever=(clipped_lo+clipped_hi)/2-cut
                    net+=(q-dead)*Ac
                    moment+=(q-dead)*Ac*lever
                    area+=Ac
                corridor=(audit_corridor(cells,start=ribbon_start,end=ribbon_end,
                           width=beam_width_m,direction=direction,side=side,cut=cut,
                           dead_kpa=dead,outboard_area_m2=area,outboard_net_kN=net)
                          if beam_width_m is not None else None)
                if corridor is not None:
                    beam_crosses=corridor.crosses_cut
                if beam_crosses:
                    status='INTERFERÊNCIA DA VIGA'
                    note='A faixa física da viga interceta a secção: faltam forças internas e transferência na região D. A área e as reações na faixa são apenas diagnósticos. Não usar como MEd/VEd.'
                else:
                    status='EQUILÍBRIO INDICATIVO'
                    note=('Reações nodais integradas por células tributárias e peso próprio. '
                          'Não constitui verificação EC2 nem prova de convergência dos esforços.')
                cuts.append(CriticalSectionCut(direction,name,reference,float(cut),
                    float(available),float(area),float(net),float(moment),
                    abs(net)/transverse_size,abs(moment)/transverse_size,status,note,corridor))
    shears=[c.demand_shear_kN_m for c in cuts if c.reference=='A_D_DA_FACE'
            and c.status=='EQUILÍBRIO INDICATIVO']
    moments=[c.demand_moment_kNm_m for c in cuts if c.reference=='FACE_PILAR'
             and c.status=='EQUILÍBRIO INDICATIVO']
    return PadCriticalSections(pad_index,'DIAGNÓSTICO — VERIFICAR',
        'Corte a d da face e momento à face por integração do volume exterior; '
        'secções intercetadas pela viga excluídas das envolventes. '
        'Sem aprovação EC2, sem punçoamento/ligação/regiões D e sem verificação GEO.',
        tuple(cuts),max(shears,default=None),max(moments,default=None))
