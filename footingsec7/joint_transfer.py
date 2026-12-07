"""Auditoria independente da transferência pilar–viga–sapata (MEF 3D).

Forças nodais resistentes de elasticBeamColumn: vetor do elemento no nó.
A ação efetiva transmitida ao conjunto da placa no nó do pilar é
P_pilar - R_elemento (ambos referidos ao plano da placa, Z=0).

Isto é equilíbrio nodal/diagnóstico da ligação. NÃO dimensiona escoras-tirantes,
ancoragens, corte na interface, armadura de suspensão ou punçoamento EC2.
Não inferir aprovação GEO/STR da convergência algébrica.
"""
from __future__ import annotations
from dataclasses import dataclass
from math import hypot, isfinite
from typing import Sequence

from .opensees_3d import Mesh3D
from .spatial_actions import PointWrench, resultant_3d


@dataclass(frozen=True)
class JointTransfer:
    pad_index: int
    node_tag: int
    beam_element_tag: int
    # Resistência nodal da viga; ação viga -> nó = o oposto.
    beam_resisting_force_kN: tuple[float, float, float]
    beam_resisting_moment_kNm: tuple[float, float, float]
    column_force_kN: tuple[float, float, float]
    column_moment_at_base_kNm: tuple[float, float, float]
    # Ação conjunta pilar + viga sobre a placa no nó de ligação.
    pad_joint_force_kN: tuple[float, float, float]
    pad_joint_moment_kNm: tuple[float, float, float]


@dataclass(frozen=True)
class JointTransferAudit:
    status: str
    detail: str
    joints: tuple[JointTransfer, ...] = ()
    beam_force_residual_kN: tuple[float, float, float] | None = None
    beam_moment_residual_kNm: tuple[float, float, float] | None = None
    midpoint_force_error_kN: tuple[float, float, float] | None = None
    midpoint_moment_error_kNm: tuple[float, float, float] | None = None


def _xyz(local6: Sequence[float], dx: float, dy: float) -> tuple[float, ...]:
    """Referencial geomTransf Linear vecxz=(0,0,1): x=linha, y=Z×x, z=Z."""
    length=hypot(dx,dy)
    if length<=1e-12: raise ValueError('Ligação: elemento de viga sem comprimento.')
    co,si=dx/length,dy/length
    fx,fy,fz,mx,my,mz=local6
    return (co*fx-si*fy,si*fx+co*fy,fz,
            co*mx-si*my,si*mx+co*my,mz)


def audit_joint_transfer(mesh: Mesh3D,
                         column_actions: Sequence[PointWrench],
                         beam_local: Sequence[tuple[int, Sequence[float]]],
                         beam_global: Sequence[tuple[int, Sequence[float]]],
                         *, beam_weight_kN:float=0.,
                         beam_midpoint:tuple[float,float] | None=None,
                         beam_midpoint_tag:int | None=None) -> JointTransferAudit:
    """Valida os 12 esforços/el e calcula a ação no nó da placa.

    Verifica de forma redundante local -> global (convenção OpenSees),
    equilíbrio global da viga sem cargas distribuídas de elemento e equilíbrio
    do nó intermédio onde se aplica o peso próprio da viga. Os resultados EC2
    devem ainda considerar distribuição das forças pelo volume de betão.
    """
    if len(column_actions)!=2 or mesh.beam_line_xy is None:
        raise ValueError('Ligação: faltam os dois pilares ou a geometria da viga.')
    if not isfinite(float(beam_weight_kN)) or beam_weight_kN<0:
        raise ValueError('Ligação: peso próprio da viga inválido.')
    if (beam_midpoint is None) != (beam_midpoint_tag is None):
        raise ValueError('Ligação: nó intermédio e coordenadas inconsistentes.')
    if bool(beam_midpoint) != (beam_weight_kN>0):
        raise ValueError('Ligação: peso próprio sem nó de aplicação.')
    nodes={n.tag:(n.x,n.y) for n in mesh.nodes}
    nodes.update({beam_midpoint_tag:beam_midpoint} if beam_midpoint is not None else {})
    e0,e1=mesh.centers
    spans=((500001,e0,beam_midpoint_tag),(500002,beam_midpoint_tag,e1)) \
          if beam_midpoint is not None else ((500001,e0,e1),)
    el=set(t[0] for t in spans)
    a=dict(beam_local);b=dict(beam_global)
    if len(a)!=len(beam_local) or len(b)!=len(beam_global) or set(a)!=el or set(b)!=el:
        return JointTransferAudit('NÃO CALCULADO',
            'Extração dos esforços locais/globais incompleta ou duplicada; não estimar ações de ligação.')
    wrenches=[]; pad_resist={}; midpoint=[]
    for tag,i,j in spans:
        loc,glob=a[tag],b[tag]
        if len(loc)!=12 or len(glob)!=12 or not all(isfinite(float(x)) for x in (*loc,*glob)):
            return JointTransferAudit('NÃO CALCULADO','Vetor de esforços da viga truncado ou não finito.')
        xi,yi=nodes[i];xj,yj=nodes[j]
        for end,nod in ((0,i),(6,j)):
            f=_xyz(loc[end:end+6],xj-xi,yj-yi)
            actual=tuple(float(x) for x in glob[end:end+6])
            limit=max(1e-7,1e-7*max(1.,*(abs(v) for v in (*f,*actual))))
            if max(abs(v-u) for v,u in zip(f,actual))>limit:
                raise ArithmeticError('Ligação: transformação local/global incompatível com OpenSees.')
            wrenches.append(PointWrench(f'{tag}/{nod}',(nodes[nod][0],nodes[nod][1],0.),
                                         actual[:3],actual[3:]))
            if nod in (e0,e1):
                if nod in pad_resist: raise ArithmeticError('Ligação: extremo de viga duplicado no pilar.')
                pad_resist[nod]=(tag,actual)
            elif nod==beam_midpoint_tag:
                midpoint.append(actual)
    if set(pad_resist)!={e0,e1}:
        return JointTransferAudit('NÃO CALCULADO','Extremos da viga sem ligação a ambos os pilares.')
    whole=resultant_3d(wrenches)
    scale_f=max(1.,max(abs(x) for w in wrenches for x in w.force_kN),beam_weight_kN)
    scale_m=max(1.,scale_f*max(hypot(*xy) for xy in nodes.values()),
                max(abs(x) for w in wrenches for x in w.moment_kNm))
    # Sem cargas de elemento (o peso está aplicado no nó médio), toda a viga
    # satisfaz ΣRnodais=0 e ΣM0,nodais=0, incluindo r×R.
    if any(abs(x)>max(1e-6,1e-5*scale_f) for x in whole.force_kN) or \
       any(abs(x)>max(1e-6,1e-5*scale_m) for x in whole.moment_kNm):
        raise ArithmeticError('Ligação: forças resistentes da viga não fecham o equilíbrio espacial.')
    middle_force=middle_moment=None
    if beam_midpoint is not None:
        if len(midpoint)!=2:
            return JointTransferAudit('NÃO CALCULADO','Forças do nó intermédio da viga ausentes.')
        middle_force=tuple(sum(v[k] for v in midpoint)-(0.,0.,-beam_weight_kN)[k]
                           for k in range(3))
        middle_moment=tuple(sum(v[k+3] for v in midpoint) for k in range(3))
        if any(abs(v)>max(1e-6,1e-5*scale_f) for v in middle_force) or \
           any(abs(v)>max(1e-6,1e-5*scale_m) for v in middle_moment):
            raise ArithmeticError('Ligação: nó de aplicação do peso da viga não está equilibrado.')
    transfers=[]
    for k,(tag,action) in enumerate(zip(mesh.centers,column_actions)):
        fx,fy,fz=action.force_kN
        mx,my,mz=action.moment_kNm
        z=action.point_m[2]
        if not all(isfinite(float(v)) for v in (*action.point_m,fx,fy,fz,mx,my,mz)):
            raise ValueError('Ligação: ação de pilar inválida.')
        if hypot(action.point_m[0]-nodes[tag][0],action.point_m[1]-nodes[tag][1])>1e-7:
            raise ValueError('Ligação: ação do pilar fora do nó de ligação.')
        colm=(mx-z*fy,my+z*fx,mz)
        elem,res=pad_resist[tag]
        transfers.append(JointTransfer(k,tag,elem,res[:3],res[3:],
                         tuple(action.force_kN),colm,
                         tuple(action.force_kN[i]-res[i] for i in range(3)),
                         tuple(colm[i]-res[3+i] for i in range(3))))
    return JointTransferAudit('DIAGNÓSTICO — VERIFICAR',
         'Ação efetiva na placa = ação do pilar − resistência nodal da viga. '
         'Referência: nó na superfície média, coordenadas XY globais, Z positivo. '
         'Forças concentradas de ligação requerem difusão por regiões D, armaduras '
         'e verificação de interface segundo EC2; não existe aprovação STR/GEO.',
         tuple(transfers),whole.force_kN,whole.moment_kNm,
         middle_force,middle_moment)
