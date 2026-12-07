"""Conservative nodal Coulomb interaction Hx-Hy-Mz screening (not EC7 approval).

At each compressed Winkler/contact node i, available tangential traction is
represented by a disk |t_i| <= T_i.  The linear program minimizes a common
mobilisation multiplier lambda satisfying equilibrium for the *observed net*
(Hx,Hy,Mz) and all local limits. The circle is approximated by two polygons:

* inside: intersection of n halfplanes with inradius cos(pi/n)*T_i;
* outside: intersection of n halfplanes with inradius T_i.

Therefore lambda_outer <= lambda_exact <= lambda_inner for the discrete local
friction-only idealization (when the LP solves with acceptable residuals).
A feasible INSIDE solution is a sufficient mechanical statement for that
idealization only. It is not a GEO design check: the soil is modelled by user
assumptions, the contact pressures are from a service-type constitutive model,
DA1 action provenance may be incomplete, and potential soil mechanisms and
passive resistance are not established.

SciPy is optional; missing/inconclusive LPs are explicitly NOT CALCULATED.
"""
from __future__ import annotations

from dataclasses import dataclass
from math import cos, hypot, isfinite, pi, sin
from typing import Sequence


@dataclass(frozen=True)
class FrictionInteraction:
    lambda_outer: float | None
    lambda_inner: float | None
    polygon_sides: int
    status: str
    message: str
    residual_kN: float | None = None
    residual_kNm: float | None = None


def _lp(nodes: Sequence[tuple[float,float,float]], hx: float, hy: float, mz: float,
        *, sides: int, internal: bool) -> tuple[float, float, float]:
    import numpy as np
    from scipy.optimize import linprog
    from scipy.sparse import lil_matrix, csr_matrix

    n=len(nodes)
    nvars=2*n+1
    char_length=max(1.,max(hypot(x,y) for x,y,_ in nodes))
    Aeq=lil_matrix((3,nvars),dtype=float)
    for i,(x,y,tmax) in enumerate(nodes):
        Aeq[0,2*i]=1.
        Aeq[1,2*i+1]=1.
        Aeq[2,2*i]=-y/char_length
        Aeq[2,2*i+1]=x/char_length
    beq=np.array([hx,hy,mz/char_length],dtype=float)
    Aub=lil_matrix((sides*n,nvars),dtype=float)
    inradius=cos(pi/sides) if internal else 1.
    for i,(x,y,tmax) in enumerate(nodes):
        for j in range(sides):
            theta=2.*pi*j/sides
            row=i*sides+j
            Aub[row,2*i]=cos(theta)
            Aub[row,2*i+1]=sin(theta)
            Aub[row,-1]=-inradius*tmax
    c=np.zeros(nvars,dtype=float)
    c[-1]=1.
    solved=linprog(c,A_ub=csr_matrix(Aub),b_ub=np.zeros(sides*n),
                   A_eq=csr_matrix(Aeq),b_eq=beq,
                   bounds=[(None,None)]*(2*n)+[(0.,None)],method='highs')
    if not solved.success or solved.x is None or not isfinite(solved.x[-1]):
        raise ValueError('O problema de equilíbrio H–Mz não convergiu no otimizador linear.')
    values=solved.x
    force_error=max(abs(values[0:2*n:2].sum()-hx),abs(values[1:2*n:2].sum()-hy))
    moment=sum(x*values[2*i+1]-y*values[2*i] for i,(x,y,_) in enumerate(nodes))
    moment_error=abs(moment-mz)
    expected=max(1.,abs(hx),abs(hy),abs(mz)/char_length)
    if (force_error>max(2e-6,2e-7*expected) or
        moment_error>char_length*max(2e-6,2e-7*expected)):
        raise ValueError('Resíduo de equilíbrio do programa linear excessivo.')
    if solved.x[-1] < -1e-9:
        raise ValueError('Mobilização negativa inválida no programa linear.')
    return max(0.,float(solved.x[-1])),float(force_error),float(moment_error)


def solve_friction_interaction(nodes: Sequence[tuple[float,float,float]],
                               hx: float, hy: float, mz: float, *,
                               sides: int=16) -> FrictionInteraction:
    """Compute conservative lower/upper mobilization bounds for nodal friction.

    nodes: (x-xN, y-yN, Ti) with x/y [m], Ti [kN]; H [kN], Mz [kNm].
    A pass means feasible for the *assumed* nodal local friction disks ONLY.
    Never return a regulatory status 'OK'.
    """
    if sides<8 or sides>64 or sides%4:
        raise ValueError('Aproximação da interface: lados múltiplos de 4 entre 8 e 64.')
    if not nodes or not all(isfinite(float(z)) for row in nodes for z in row):
        raise ValueError('Nós de atrito ausentes/não finitos.')
    if not all(isfinite(float(v)) for v in (hx,hy,mz)):
        raise ValueError('Solicitações H–Mz não finitas.')
    if any(v<0 for _,_,v in nodes):
        raise ValueError('Capacidade tangencial nodal negativa.')
    if len(nodes)>10000:
        return FrictionInteraction(None,None,sides,'NÃO CALCULADO','Malha demasiado grande para a auditoria LP.')
    if sum(v for _,_,v in nodes)<=1e-12:
        if hypot(hx,hy)+abs(mz)>1e-10:
            return FrictionInteraction(float('inf'),float('inf'),sides,
                                       'ALERTA — SEM RESISTÊNCIA TANGENCIAL',
                                       'Resultante tangencial sem capacidade local disponível.')
        return FrictionInteraction(0.,0.,sides,'MODELO LOCAL — VIÁVEL, VERIFICAR',
                                   'Sem procura tangencial; não constitui aprovação EC7.')
    try:
        outer,err_f_out,err_m_out=_lp(nodes,hx,hy,mz,sides=sides,internal=False)
        inner,err_f_in,err_m_in=_lp(nodes,hx,hy,mz,sides=sides,internal=True)
    except (ImportError,ValueError,RuntimeError,MemoryError,OverflowError) as exc:
        return FrictionInteraction(None,None,sides,'NÃO CALCULADO',
                                   f'Auditoria combinada indisponível: {exc}')
    if outer>inner+max(1e-7,1e-7*inner):
        return FrictionInteraction(None,None,sides,'NÃO CALCULADO',
                                   'Otimização inconsistente: limite exterior superior ao interior.')
    if outer>1.+1e-7:
        status='ALERTA — CAPACIDADE LOCAL INSUFICIENTE'
    elif inner<=1.-1e-7:
        status='MODELO LOCAL — VIÁVEL, VERIFICAR'
    else:
        status='INCERTEZA POLIGONAL — VERIFICAR'
    msg=('Equilíbrio conjunto Hx/Hy/Mz com atrito nodal idealizado; '
         'limites por polígonos inscrito/circunscrito. '
         'Não é resistência GEO regulamentar, nem prova de DA1 ou de interações geotécnicas reais.')
    return FrictionInteraction(outer,inner,sides,status,msg,
        max(err_f_out,err_f_in),max(err_m_out,err_m_in))
