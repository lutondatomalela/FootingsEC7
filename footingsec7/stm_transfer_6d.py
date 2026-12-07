"""Auditoria INDEPENDENTE da equivalência 6D entre cargas físicas e STM 3D.

Apenas ações externas, NÃO resistência. Um STM de barras articuladas não recebe
momentos nodais: todos os momentos do OpenSeesPy devem ser representados por
pares de forças com geometria explícita antes de usar esta auditoria.

Unidades: posição [m], forças [kN], momentos [kNm].
"""
from __future__ import annotations
from dataclasses import dataclass, asdict
from math import isfinite
from typing import Sequence
from .stm_spatial import STMNode3D


@dataclass(frozen=True)
class WrenchTransferAudit:
    status: str
    origin_xyz_m: tuple[float,float,float]
    reference_6d: tuple[float,float,float,float,float,float]
    reconstructed_6d: tuple[float,float,float,float,float,float]
    force_residual_kN: tuple[float,float,float]
    moment_residual_kNm: tuple[float,float,float]
    force_tolerance_kN: float
    moment_tolerance_kNm: float
    source: str
    notes: tuple[str,...] = (
        'A equivalência 6D é necessária, mas não prova a admissibilidade da topologia STM.',
        'Os volumes ShellMITC4 v1.88.5 só fornecem resultantes nodais discretas; não são ações EC2 certificadas.',
        'Momentos têm de ser reproduzidos por pares de forças em nós fisicamente distintos.',
        'Não prova compatibilidade, resistência, ancoragens, GEO ou ELS.',
    )

    def to_dict(self): return asdict(self)


def _tuple(raw, count, name):
    try: values=tuple(float(x) for x in raw)
    except (TypeError,ValueError,OverflowError) as e:raise ValueError(f'STM 6D: {name} inválido.') from e
    if len(values)!=count or not all(isfinite(x) for x in values):
        raise ValueError(f'STM 6D: {name} exige {count} valores finitos.')
    return values


def audit_stm_wrench(nodes: Sequence[STMNode3D], *,
                      origin_xyz_m: Sequence[float], reference_6d: Sequence[float],
                      source: str, relative_tolerance:float=0.001,
                      force_floor_kN:float=0.01,
                      moment_floor_kNm:float=0.01) -> WrenchTransferAudit:
    """Compara o torsor exterior declarado com a soma das cargas dos nós STM.

    Tolerância interna: max(floor, relativo*escala) por componente.
    Nunca compara um torsor de volume *interno* com cargas *externas* sem
    uma convenção física estabelecida pela pessoa responsável pelo modelo.
    """
    xyz=_tuple(origin_xyz_m,3,'origem')
    reference=_tuple(reference_6d,6,'torsor de referência')
    if not isinstance(source,str) or not source.strip():
        raise ValueError('STM 6D: proveniência do torsor não declarada.')
    if not nodes or len({n.name for n in nodes})!=len(nodes):
        raise ValueError('STM 6D: nós ausentes/duplicados.')
    for n in nodes:
        if not isinstance(n,STMNode3D) or not n.name.strip():
            raise ValueError('STM 6D: nó não é STMNode3D válido.')
    for x,label in ((relative_tolerance,'tolerância relativa'),
                    (force_floor_kN,'tolerância força'),(moment_floor_kNm,'tolerância momento')):
        if not isinstance(x,(float,int)) or not isfinite(x) or x<=0:
            raise ValueError(f'STM 6D: {label} inválida.')
    if relative_tolerance>0.05:
        raise ValueError('STM 6D: tolerância superior a 5% não é admissível para a auditoria.')
    forces=[0.,0.,0.]; moments=[0.,0.,0.]
    for n in nodes:
        pt=_tuple((n.x_m,n.y_m,n.z_m),3,'coordenadas do nó')
        f=_tuple((n.fx_kN,n.fy_kN,n.fz_kN),3,'cargas do nó')
        r=[p-o for p,o in zip(pt,xyz)]
        for i in range(3):forces[i]+=f[i]
        moments[0]+=r[1]*f[2]-r[2]*f[1]
        moments[1]+=r[2]*f[0]-r[0]*f[2]
        moments[2]+=r[0]*f[1]-r[1]*f[0]
    actual=tuple(forces+moments)
    res=tuple(a-r for a,r in zip(actual,reference))
    length=max(1.,max(abs(n.x_m-xyz[0])+abs(n.y_m-xyz[1])+abs(n.z_m-xyz[2]) for n in nodes))
    fscale=max(1.,*(abs(x) for x in reference[:3]))
    mscale=max(1.,*(abs(x) for x in reference[3:]),fscale*length)
    ftol=max(force_floor_kN,relative_tolerance*fscale)
    mtol=max(moment_floor_kNm,relative_tolerance*mscale)
    good=all(abs(x)<=ftol for x in res[:3]) and all(abs(x)<=mtol for x in res[3:])
    return WrenchTransferAudit(
        'EQUIVALÊNCIA 6D — TRIAGEM SATISFEITA' if good else 'EQUIVALÊNCIA 6D — NÃO CONFORME',
        xyz,reference,actual,res[:3],res[3:],ftol,mtol,source)


def require_independently_qualified_tractions(volume:dict) -> None:
    """Barreira deliberada: não transformar a triagem nodal da v1.88.5 em Ed EC2."""
    if not isinstance(volume,dict) or volume.get('ec2_design_eligibility')!='SIM':
        raise ValueError('Região D: volume nodal discreto sem forças de fronteira EC2 qualificadas.')
    if volume.get('traction_basis')!='CONTINUUM_VALIDATED' or not volume.get('independent_reference'):
        raise ValueError('Região D: faltam tração contínua e validação independente do corte.')
