"""Necessary static admissibility check of vertical soil contact for strap footings.

This is NOT an elastic soil model, a pressure prediction, a sufficient condition
for stability, or an EC7 bearing resistance verification. An LP finds the
lowest possible peak compressive pressure among all piecewise-constant pressure
fields satisfying global vertical force and two overturning moment balances.

If this lower bound exceeds a project-specified gross SLS pressure limit, no
compressive-only pressure distribution can satisfy that limit for the prescribed
geometry/actions. The reverse is NOT an approval: soil compatibility and
structural resistance remain to be established.
"""
from __future__ import annotations
from dataclasses import dataclass
from math import isfinite
from typing import Sequence, Tuple
import numpy as np


@dataclass(frozen=True)
class VerticalContactFeasibility:
    status: str
    q_min_peak_kpa: float | None  # limite inferior CERTIFICADO de qmax continuo
    q_limit_kpa: float | None
    discretized_min_peak_kpa: float | None
    force_residual_kN: float | None
    moment_s_residual_kNm: float | None
    moment_t_residual_kNm: float | None
    detail: str


def _positive_affine_integral(poly: Sequence[Tuple[float, float]],
                              lam: Sequence[float]) -> float:
    """Integral EXACT (up to floating-point) of max(0,lambda·[1,s,t])."""
    def f(pt): return lam[0]+lam[1]*pt[0]+lam[2]*pt[1]
    vertices=[tuple(map(float,p)) for p in poly]
    clipped=[]
    for a,b in zip(vertices,vertices[1:]+vertices[:1]):
        fa,fb=f(a),f(b)
        if fa>=0:clipped.append(a)
        if (fa<0 and fb>0) or (fa>0 and fb<0):
            q=fa/(fa-fb)
            clipped.append((a[0]+q*(b[0]-a[0]),a[1]+q*(b[1]-a[1])))
    if len(clipped)<3:return 0.
    # Integrate affine field exactly over triangles from the first vertex.
    p0=np.asarray(clipped[0]);value=0.
    for i in range(1,len(clipped)-1):
        p1=np.asarray(clipped[i]);p2=np.asarray(clipped[i+1])
        area=abs(float(np.linalg.det(np.column_stack((p1-p0,p2-p0)))))/2.
        value+=area*(f(p0)+f(p1)+f(p2))/3.
    return float(value)


def minimum_peak_pressure(
    polygons: Sequence[Sequence[Tuple[float, float]]],
    *,
    origin: Tuple[float, float],
    axis_s: Tuple[float, float],
    required_N_kN: float,
    required_Ns_kNm: float,
    required_Nt_kNm: float,
    pressure_limit_kpa: float | None = None,
    n: int = 10,
) -> VerticalContactFeasibility:
    """LP feasibility for two convex quadrilateral pads, cells of uniform pressure.

    Coordinates of pad corners must be consistently ordered and correspond to
    rectangular/parallelogram footprints. Normal forces only; neither uplift
    anchors nor horizontal/torsional friction are included.
    """
    vals = (origin[0], origin[1], axis_s[0], axis_s[1], required_N_kN,
            required_Ns_kNm, required_Nt_kNm)
    if not all(isfinite(float(x)) for x in vals) or len(polygons) != 2 or not 2 <= n <= 30:
        raise ValueError('Dados geométricos inválidos para equilíbrio espacial.')
    if pressure_limit_kpa is not None and (not isfinite(pressure_limit_kpa) or pressure_limit_kpa <= 0):
        raise ValueError('Limite de pressão deve ser positivo.')
    if required_N_kN <= 0:
        return VerticalContactFeasibility('SEM COMPRESSÃO', None, pressure_limit_kpa, None, None, None, None,
                                           'Resultante vertical não compressiva.')
    try:
        from scipy.optimize import linprog
    except ImportError:
        return VerticalContactFeasibility('INDISPONÍVEL', None, pressure_limit_kpa, None, None, None, None,
                                           'Instale SciPy para executar a verificação independente.')
    areas, ss, ts = [], [], []
    ox, oy = origin
    sx,sy = axis_s
    tx,ty = -sy,sx
    for poly in polygons:
        if len(poly) != 4:
            raise ValueError('Cada contorno deve ter exatamente quatro vértices.')
        p0,p1,p2,p3 = (np.asarray(p,float) for p in poly)
        ex = p1-p0; ey = p3-p0
        area = abs(float(np.linalg.det(np.column_stack((ex,ey)))))
        if area <= 0 or not np.allclose(p0+ex+ey,p2,rtol=1e-9,atol=1e-9):
            raise ValueError('O contorno não é um paralelogramo válido.')
        a = area/n**2
        for i in range(n):
            for j in range(n):
                point = p0 + ex*(i+.5)/n + ey*(j+.5)/n
                xx, yy = point - np.array([ox,oy])
                areas.append(a)
                ss.append(xx*sx+yy*sy)
                ts.append(xx*tx+yy*ty)
    A=np.asarray(areas)
    ns=len(A)
    # Minimize auxiliary scalar q_* with q_i <= q_* and q_i >= 0.
    eq=np.zeros((3,ns+1))
    eq[0,:ns]=A
    eq[1,:ns]=A*np.asarray(ss)
    eq[2,:ns]=A*np.asarray(ts)
    y=np.array([required_N_kN,required_Ns_kNm,required_Nt_kNm],float)
    ub=np.zeros((ns,ns+1))
    ub[np.arange(ns),np.arange(ns)]=1.
    ub[:,-1]=-1.
    objective=np.zeros(ns+1)
    objective[-1]=1.
    solved=linprog(objective,A_ub=ub,b_ub=np.zeros(ns),A_eq=eq,b_eq=y,
                   bounds=[(0,None)]*(ns+1),method='highs',options={'primal_feasibility_tolerance':1e-8,
                                                                      'dual_feasibility_tolerance':1e-8})
    if not solved.success:
        return VerticalContactFeasibility('NÃO CERTIFICADO' if solved.status==2 else 'NÃO CONVERGIU',
                                           None,pressure_limit_kpa,None,None,None,None,
                                           'O campo de pressões compressivas não equilibra as resultantes, '
                                           'ou o solucionador não convergiu: '+solved.message)
    calc=eq@solved.x
    residue=calc-y
    peak=float(solved.x[-1])
    # O ótimo discreto NÃO é um limite inferior rigoroso do contínuo.
    # Certificado dual: para QUALQUER q(x)>=0, com q(x)<=qmax,
    # lambda·b <= qmax * integral(max(0,lambda·[1,s,t])) dA.
    # A integral é calculada exatamente (área e momentos poligonais),
    # sem depender da discretização. Portanto lambda·b / integral é
    # um verdadeiro limite inferior necessário do pico de pressão.
    dual=np.asarray(solved.eqlin.marginals,float)
    numerator=float(dual@y)
    denominator=0.
    for poly in polygons:
        local=[((x-ox)*sx+(y-oy)*sy,(x-ox)*tx+(y-oy)*ty) for x,y in poly]
        denominator+=_positive_affine_integral(local,dual)
    certified=max(0.,numerator/denominator) if denominator>1e-12 else 0.
    # O certificado deve ser <= ótimo discreto, sujeito a erro numérico.
    certified=min(certified,peak)
    lim=pressure_limit_kpa
    if lim is not None and certified>lim*(1+1e-7):
        status='LIMITE IMPOSSÍVEL — CERTIFICADO'
        description=(f'Limite inferior rigoroso qmax >= {certified:.2f} kPa, '
                     f'superior a {lim:.2f} kPa, certificado por desigualdade '
                     'de equilíbrio com integração exata do contorno.')
    else:
        status='NÃO PROVADO INVIÁVEL — NÃO APROVADO'
        description=(f'Limite inferior certificado qmax >= {certified:.2f} kPa; '
                     f'ótimo discreto {peak:.2f} kPa. Não garante deformações '
                     'compatíveis, resistência EC7, corte horizontal, torção ou EC2.')
    return VerticalContactFeasibility(status,certified,lim,peak,float(residue[0]),
                                     float(residue[1]),float(residue[2]),description)
