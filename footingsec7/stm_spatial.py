"""Equilíbrio EXPLÍCITO de escoras/tirantes espaciais (EC2 §6.5, triagem).

Barras articuladas só transmitem forças axiais. Os momentos de ligação DEVEM
ser convertidos em pares de forças nodais numa geometria justificada. Nenhum
resultado desta rotina constitui aprovação STR/EC2 ou GEO/EC7. Em modelos
redundantes com barras reversíveis não se escolhem forças arbitrariamente.

Coordenadas m, cargas/barras kN, áreas mm², tensões MPa.
"""
from __future__ import annotations
from dataclasses import dataclass, asdict
from math import isfinite, sqrt
from typing import Literal
import numpy as np
from scipy.optimize import linprog
from .data import Materials


@dataclass(frozen=True)
class STMNode3D:
    name: str
    x_m: float
    y_m: float
    z_m: float
    fx_kN: float = 0.
    fy_kN: float = 0.
    fz_kN: float = 0.


@dataclass(frozen=True)
class STMMember3D:
    name: str
    a: str
    b: str
    kind: Literal['strut', 'tie', 'reversible']
    effective_area_m2: float | None = None
    steel_provided_mm2: float | None = None


@dataclass(frozen=True)
class STMSupport3D:
    node: str
    axis: Literal['x','y','z']
    sense: Literal['any','positive','negative'] = 'any'


@dataclass(frozen=True)
class STMMember3DResult:
    name: str
    kind: str
    force_kN: float
    length_m: float
    steel_required_mm2: float | None = None
    steel_provided_mm2: float | None = None
    compression_MPa: float | None = None
    compression_reference_MPa: float | None = None
    screening_ratio: float | None = None


@dataclass(frozen=True)
class STMSpatialResult:
    status: str
    detail: str
    members: tuple[STMMember3DResult, ...] = ()
    support_reactions: tuple[tuple[str,str,float], ...] = ()
    force_residual_kN: tuple[float,float,float] | None = None
    moment_residual_kNm: tuple[float,float,float] | None = None
    max_nodal_residual_kN: float | None = None
    matrix_rank: int | None = None
    indeterminate: bool = False
    pending: tuple[str,...] = (
        'Topologia e trajectórias de carga definidas e justificadas pelo projetista',
        'Volumes nodais, resistência EC2 de escoras, tirantes e nós comprimidos',
        'Ancoragens, armaduras transversais, confinamento e regiões D',
        'Efeito de membrana, deformações e compatibilidade tridimensional',
        'Verificações independentes GEO/ELS e combinação regulamentar DA1',
    )

    def to_dict(self) -> dict:
        return asdict(self)


def _positive(v, what):
    if v is None or not isfinite(float(v)) or float(v) <= 0:
        raise ValueError(f'STM 3D: {what} tem de ser positivo e finito.')
    return float(v)


def solve_stm_3d(nodes: tuple[STMNode3D,...], members: tuple[STMMember3D,...],
                 supports: tuple[STMSupport3D,...], materials: Materials) -> STMSpatialResult:
    if len(nodes)<3 or len(members)<2 or len(supports)<2:
        raise ValueError('STM 3D: nós, barras ou apoios insuficientes.')
    names=[n.name for n in nodes]
    if any(not isinstance(n,str) or not n.strip() for n in names) or len(names)!=len(set(names)):
        raise ValueError('STM 3D: nomes de nós vazios ou duplicados.')
    ni={n.name:i for i,n in enumerate(nodes)}
    xyz=np.array([[n.x_m,n.y_m,n.z_m] for n in nodes],dtype=float)
    loads=np.array([[n.fx_kN,n.fy_kN,n.fz_kN] for n in nodes],dtype=float)
    if not np.isfinite(xyz).all() or not np.isfinite(loads).all():
        raise ValueError('STM 3D: geometria/ações não finitas.')
    if len(set(m.name for m in members))!=len(members) or any(not m.name for m in members):
        raise ValueError('STM 3D: identificadores das barras duplicados ou vazios.')
    aa=np.zeros((3*len(nodes),len(members)+len(supports)))
    bounds=[]; cost=[]; lengths=[]; edges=set()
    for j,m in enumerate(members):
        if m.a not in ni or m.b not in ni or m.a==m.b:
            raise ValueError('STM 3D: conectividade inválida.')
        edge=frozenset((m.a,m.b))
        if edge in edges:raise ValueError('STM 3D: barras duplicadas.')
        edges.add(edge)
        if m.kind not in ('strut','tie','reversible'):
            raise ValueError('STM 3D: tipo de barra inválido.')
        if m.kind=='tie' and m.effective_area_m2 is not None:
            raise ValueError('STM 3D: área de biela não permitida no tirante.')
        if m.kind!='tie' and m.steel_provided_mm2 is not None:
            raise ValueError('STM 3D: aço só pode ser atribuído a tirantes.')
        if m.effective_area_m2 is not None:_positive(m.effective_area_m2,'área da biela')
        if m.steel_provided_mm2 is not None:_positive(m.steel_provided_mm2,'área de aço')
        d=xyz[ni[m.b]]-xyz[ni[m.a]]
        length=float(np.linalg.norm(d))
        if length<=1e-8:raise ValueError('STM 3D: barra de comprimento nulo.')
        u=d/length
        aa[3*ni[m.a]:3*ni[m.a]+3,j]=u
        aa[3*ni[m.b]:3*ni[m.b]+3,j]=-u
        lengths.append(length)
        bounds.append((None,0) if m.kind=='strut' else (0,None) if m.kind=='tie' else (None,None))
        cost.append(-length if m.kind=='strut' else length if m.kind=='tie' else 0.)
    constraints=set(); axis_index={'x':0,'y':1,'z':2}
    for k,s in enumerate(supports):
        if s.node not in ni or s.axis not in axis_index or s.sense not in ('any','positive','negative'):
            raise ValueError('STM 3D: apoio inválido.')
        key=(s.node,s.axis)
        if key in constraints:raise ValueError('STM 3D: apoio duplicado.')
        constraints.add(key)
        aa[3*ni[s.node]+axis_index[s.axis],len(members)+k]=1.
        bounds.append((0,None) if s.sense=='positive' else (None,0) if s.sense=='negative' else (None,None))
        cost.append(0.)
    rank=int(np.linalg.matrix_rank(aa,tol=1e-10))
    if rank<aa.shape[1] and any(m.kind=='reversible' for m in members):
        return STMSpatialResult('NÃO RESOLVIDO — VERIFICAR',
            'Sistema redundante com barras reversíveis: falta critério de distribuição de forças.',
            matrix_rank=rank,indeterminate=True)
    b=-loads.reshape(-1)
    try:
        opt=linprog(cost,A_eq=aa,b_eq=b,bounds=bounds,method='highs')
    except Exception as exc:
        return STMSpatialResult('NÃO RESOLVIDO — VERIFICAR',f'Erro numérico: {exc}',matrix_rank=rank)
    if not opt.success or opt.x is None:
        return STMSpatialResult('EQUILÍBRIO IMPOSSÍVEL — VERIFICAR',
                                'Topologia, barras unilaterais ou apoios incompatíveis: '+str(opt.message),
                                matrix_rank=rank,indeterminate=rank<aa.shape[1])
    x=np.asarray(opt.x,dtype=float)
    residual=aa@x-b
    scale=max(1.,float(np.max(np.abs(b))))
    max_residual=float(np.max(np.abs(residual)))
    if not np.all(np.isfinite(x)) or max_residual>max(1e-6,1e-7*scale):
        return STMSpatialResult('RESÍDUOS INACEITÁVEIS — VERIFICAR',
                                'Falha de equilíbrio nodal.',max_nodal_residual_kN=max_residual,matrix_rank=rank)
    fyd=_positive(materials.fyk/materials.gamma_s,'fyd')
    fcd=_positive(materials.alpha_cc*materials.fck/materials.gamma_c,'fcd')
    sigma_reference=0.60*max(0.,1.-materials.fck/250.)*fcd
    if sigma_reference<=0:raise ValueError('STM 3D: fck fora de âmbito.')
    member_results=[]
    for j,m in enumerate(members):
        force=float(x[j]); asreq=provided=sigma=sigref=ratio=None
        if m.kind=='tie':
            asreq=max(0.,force)*1000./fyd
            if m.steel_provided_mm2 is not None:
                provided=float(m.steel_provided_mm2);ratio=asreq/provided
        if m.kind=='strut' and m.effective_area_m2 is not None:
            sigma=max(0.,-force)/(1000.*float(m.effective_area_m2))
            sigref=sigma_reference; ratio=sigma/sigref
        member_results.append(STMMember3DResult(m.name,m.kind,force,lengths[j],
                                                 asreq,provided,sigma,sigref,ratio))
    sr=tuple((s.node,s.axis,float(x[len(members)+k])) for k,s in enumerate(supports))
    reactions=np.zeros_like(xyz)
    for node,axis,value in sr:reactions[ni[node],axis_index[axis]]+=value
    rf=(loads+reactions).sum(axis=0)
    # Global moment about origin; internal axial member force has no resultant moment.
    rm=np.cross(xyz,loads+reactions).sum(axis=0)
    moment_scale=max(1.,float(np.max(np.abs(xyz))),float(np.max(np.abs(b))))
    if np.linalg.norm(rf,np.inf)>max(1e-6,1e-7*scale) or np.linalg.norm(rm,np.inf)>max(1e-6,1e-7*scale*moment_scale):
        raise ArithmeticError('STM 3D: equilíbrio espacial global inconsistente.')
    return STMSpatialResult('EQUILÍBRIO ESTÁTICO 3D — VERIFICAR',
       'Topologia explícita equilibrada em 3D. Reações, aço de referência e compressões médias '
       'não verificam nós, confinamento, ancoragens, regiões D nem resistência EC2 completa.',
       tuple(member_results),sr,tuple(float(v) for v in rf),tuple(float(v) for v in rm),
       max_residual,rank,rank<aa.shape[1])


def model_3d_from_dict(data: dict):
    try:
        if data.get('dimension')!=3:
            raise ValueError('STM 3D: dimension=3 é obrigatório.')
        # Não absorver silenciosamente momentos nodais: barras articuladas não os equilibram.
        for node in data['nodes']:
            if any(abs(float(node.get(key,0.)))>1e-12 for key in ('mx_kNm','my_kNm','mz_kNm')):
                raise ValueError('STM 3D: converter momentos em pares de forças nos nós da topologia.')
        return (tuple(STMNode3D(**{k:v for k,v in n.items() if k not in ('mx_kNm','my_kNm','mz_kNm')}) for n in data['nodes']),
                tuple(STMMember3D(**m) for m in data['members']),
                tuple(STMSupport3D(**s) for s in data['supports']),
                Materials(**data['materials']))
    except (KeyError,TypeError) as exc:
        raise ValueError('STM 3D: esquema JSON incompleto ou inválido.') from exc
