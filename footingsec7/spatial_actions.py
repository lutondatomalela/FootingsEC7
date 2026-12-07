"""Passaporte vetorial de ações para o futuro motor 3D.

Conserva 6 componentes e braços espaciais em coordenadas globais. Não executa
OpenSees, não constitui verificação de contacto/resistência e não infere reações
horizontais de um Winkler vertical. Convenção interna: +Z para cima,
N > 0 = força vertical descendente. Hx, Hy, Mx, My, Mz seguem os eixos globais.
As reações importadas devem já corresponder às combinações ELU/ELS pretendidas.
"""
from __future__ import annotations
from dataclasses import dataclass
from math import isfinite
from typing import Sequence


Vec3 = tuple[float,float,float]


@dataclass(frozen=True)
class PointWrench:
    label: str
    point_m: Vec3
    force_kN: Vec3
    moment_kNm: Vec3 = (0.,0.,0.)


@dataclass(frozen=True)
class ResultantWrench:
    origin_m: Vec3
    force_kN: Vec3
    moment_kNm: Vec3
    loads_count: int
    # True apenas se todos os valores originais forem finitos.
    unit_convention: str = 'X/Y/Z globais; Z positivo ascendente; kN e kNm'


def resultant_3d(loads:Sequence[PointWrench],*,origin_m:Vec3=(0.,0.,0.))->ResultantWrench:
    """Acumula R=ΣF e M_O=Σ[M+(r−O)×F], sem projeções 1D."""
    if len(origin_m)!=3 or not all(isfinite(v) for v in origin_m):
        raise ValueError('Origem do passaporte de ações inválida.')
    F=[0.,0.,0.]; M=[0.,0.,0.]
    if not loads:raise ValueError('Sem cargas para o passaporte espacial.')
    for load in loads:
        r,f,m=load.point_m,load.force_kN,load.moment_kNm
        if len(r)!=3 or len(f)!=3 or len(m)!=3 or not all(isfinite(float(v)) for t in (r,f,m) for v in t):
            raise ValueError(f'Carga espacial inválida: {load.label}.')
        dx,dy,dz=(r[i]-origin_m[i] for i in range(3))
        for i in range(3):F[i]+=f[i]
        M[0]+=m[0]+dy*f[2]-dz*f[1]
        M[1]+=m[1]+dz*f[0]-dx*f[2]
        M[2]+=m[2]+dx*f[1]-dy*f[0]
    return ResultantWrench(tuple(origin_m),tuple(F),tuple(M),len(loads))


def point_from_action(label:str, a, xy:tuple[float,float], z_m:float)->PointWrench:
    """Converte ActionSet de N descendente para o vetor força global."""
    if not isfinite(z_m) or not all(isfinite(float(v)) for v in xy):
        raise ValueError('Coordenadas de aplicação inválidas.')
    return PointWrench(label,(float(xy[0]),float(xy[1]),float(z_m)),
                       (float(a.Hx),float(a.Hy),-float(a.N)),
                       (float(a.Mx),float(a.My),float(a.Mz)))


def downward_weight(label:str, N_kN:float, xy:tuple[float,float])->PointWrench:
    if not isfinite(N_kN) or N_kN<0:
        raise ValueError('Peso próprio inválido.')
    return PointWrench(label,(float(xy[0]),float(xy[1]),0.),(0.,0.,-float(N_kN)))
