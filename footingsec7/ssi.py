"""Interação ELS de duas sapatas rígidas ligadas por uma viga Euler–Bernoulli.

Sistema no plano longitudinal da viga: [w1, θ1, w2, θ2], w positivo
para baixo, θ=dw/ds. Sapatas de largura B paralela à viga, comprimento
transversal L. Solo Winkler fornecido pelo projetista (kN/m³):

    q(x) = k_s max(0, w + θ x)

Os resultantes e as tangentes consistentes do contacto são integrados
ANALITICAMENTE no intervalo comprimido. A resolução usa Newton amortecido,
controlo do equilíbrio global e falha explícita para cargas incompatíveis
com a área de apoio. A viga NÃO tem apoio do solo e é não fendilhada.

Não constitui determinação normativa de assentamentos EC7, contacto 3D,
consolidação nem verificação de armaduras ou regiões D segundo EC2.
"""
from __future__ import annotations
from dataclasses import dataclass
from math import isfinite
import numpy as np


@dataclass(frozen=True)
class SSIResult:
    w_edge_mm: float
    w_inner_mm: float
    rotation_edge_mrad: float
    rotation_inner_mrad: float
    differential_mm: float
    q_edge_min_kpa: float
    q_edge_max_kpa: float
    q_inner_min_kpa: float
    q_inner_max_kpa: float
    r_edge_kN: float
    r_inner_kN: float
    soil_m_edge_kNm: float
    soil_m_inner_kNm: float
    beam_end_forces: tuple[float, float, float, float]
    force_error_kN: float
    moment_error_kNm: float
    full_contact: bool
    note: str
    contact_edge_ratio: float = 1.0
    contact_inner_ratio: float = 1.0
    iterations: int = 0
    converged: bool = True
    method: str = 'Winkler unilateral 1D'


def _contact(w: float, theta: float, B: float, transverse_L: float,
             ks: float):
    """R, M, tangent 2x2, a_fração, q_max for no-tension 1D contact.

    Integrals over compressed interval [a,b]:
      R=kL∫(w+theta*x)dx, M=kL∫x(w+theta*x)dx,
      K=kL[[∫dx,∫x dx],[∫x dx,∫x² dx]].
    """
    half = B / 2.0
    left, right = -half, half
    ql = w - theta * half
    qr = w + theta * half
    # Piecewise, with true zero traction in the open segment.
    if ql <= 0.0 and qr <= 0.0:
        return np.zeros(2), np.zeros((2, 2)), 0., 0.
    if ql < 0.0 or qr < 0.0:
        crossing = -w / theta
        if ql <= 0:
            left = max(left, min(right, crossing))
        else:
            right = max(left, min(right, crossing))
    i0 = right - left
    i1 = (right * right - left * left) / 2
    i2 = (right**3 - left**3) / 3
    weighted = ks * transverse_L
    result = weighted * np.array([w*i0+theta*i1, w*i1+theta*i2])
    tangent = weighted * np.array([[i0,i1],[i1,i2]])
    return result, tangent, i0/B, ks*max(0.,ql,qr)


def ssi_equivalent_nodal_loads(*, center_distance: float, N_edge: float,
                               N_inner: float, W_edge: float, W_inner: float,
                               M_edge: float, M_inner: float,
                               edge_column_offset: float, beam_weight: float,
                               beam_weight_position: float) -> np.ndarray:
    """Cargas nodais consistentes [V1,M1,V2,M2]; positivo para baixo."""
    L=center_distance
    a=beam_weight_position/L
    shape=np.array([1-3*a*a+2*a**3,L*(a-2*a*a+a**3),
                    3*a*a-2*a**3,L*(-a*a+a**3)])
    return (np.array([N_edge+W_edge,N_edge*edge_column_offset+M_edge,
                      N_inner+W_inner,M_inner],dtype=float)+beam_weight*shape)


def solve_strap_ssi(*, center_distance: float, beam_b: float, beam_h: float,
                   Ecm_MPa: float, ks_edge: float, ks_inner: float,
                   B_edge: float, L_edge: float, B_inner: float, L_inner: float,
                   N_edge: float, N_inner: float, W_edge: float, W_inner: float,
                   M_edge: float, M_inner: float, edge_column_offset: float,
                   beam_weight: float, beam_weight_position: float,
                   tolerance: float=1e-8, max_iterations: int=100) -> SSIResult:
    """Resolve o contacto unilateral para ações ELS com equilíbrio rigoroso.

    Os módulos ks são entradas independentes: σadm não permite inferi-los.
    Uma solução sem compressão ou com resultante exterior às duas sapatas
    é rejeitada explicitamente, sem fingir que convergiu.
    """
    values = (center_distance,beam_b,beam_h,Ecm_MPa,ks_edge,ks_inner,
              B_edge,L_edge,B_inner,L_inner,N_edge,N_inner,W_edge,W_inner,
              M_edge,M_inner,edge_column_offset,beam_weight,beam_weight_position,
              tolerance)
    if not all(isfinite(float(x)) for x in values):
        raise ValueError('Interação: introduza apenas valores finitos.')
    if min(center_distance,beam_b,beam_h,Ecm_MPa,ks_edge,ks_inner,
           B_edge,L_edge,B_inner,L_inner,tolerance) <= 0:
        raise ValueError('Interação: dimensões, Ecm, ks e tolerância devem ser positivos.')
    if not isinstance(max_iterations,int) or max_iterations < 1:
        raise ValueError('Interação: número de iterações inválido.')
    if not 0 <= beam_weight_position <= center_distance:
        raise ValueError('Interação: posição do peso da viga fora da distância entre sapatas.')

    L = center_distance
    EI = (Ecm_MPa*1000) * (beam_b*beam_h**3/12)  # kNm²
    kb = EI/L**3*np.array([
        [12,6*L,-12,6*L],
        [6*L,4*L**2,-6*L,2*L**2],
        [-12,-6*L,12,-6*L],
        [6*L,2*L**2,-6*L,4*L**2]], dtype=float)
    a = beam_weight_position/L
    shape = np.array([1-3*a*a+2*a**3,L*(a-2*a*a+a**3),
                      3*a*a-2*a**3,L*(-a*a+a**3)])
    F = ssi_equivalent_nodal_loads(center_distance=L,
        N_edge=N_edge,N_inner=N_inner,W_edge=W_edge,W_inner=W_inner,
        M_edge=M_edge,M_inner=M_inner,edge_column_offset=edge_column_offset,
        beam_weight=beam_weight,beam_weight_position=beam_weight_position)
    total_force = float(F[0]+F[2])
    total_moment = float(F[1]+F[3]+L*F[2])
    if total_force <= 0:
        raise ValueError('Interação unilateral: resultante vertical não compressiva. '
                         'O modelo sem ancoragens não consegue equilibrar as ações.')
    xr = total_moment/total_force
    xmin, xmax = -B_edge/2, L+B_inner/2
    # In the strict limit, contact tends to a line with infinite pressure.
    if xr <= xmin+1e-9 or xr >= xmax-1e-9:
        raise ValueError('Interação unilateral: resultante vertical fora da zona resistente '
                         'das duas sapatas. Requer outro modelo/implantação; não há equilíbrio '
                         'finito em compressão sem ancoragens.')

    def response(d):
        v1,t1,ratio1,q1 = _contact(d[0],d[1],B_edge,L_edge,ks_edge)
        v2,t2,ratio2,q2 = _contact(d[2],d[3],B_inner,L_inner,ks_inner)
        soil = np.array([*v1,*v2])
        kt = np.zeros((4,4),dtype=float)
        kt[:2,:2] = t1
        kt[2:,2:] = t2
        return soil,kt,ratio1,ratio2,q1,q2

    # Contact-integral solution is an accurate initial guess, where applicable.
    Kfull = np.diag([ks_edge*B_edge*L_edge,
                     ks_edge*L_edge*B_edge**3/12,
                     ks_inner*B_inner*L_inner,
                     ks_inner*L_inner*B_inner**3/12])
    try:
        d = np.linalg.solve(kb+Kfull,F)
    except np.linalg.LinAlgError as exc:
        raise ValueError('Interação: rigidez inicial singular.') from exc

    # Starting with gross compression avoids singular tangents for two pads
    # simultaneously out of contact; backtracking ensures decreasing energy.
    def energy(d):
        elastic = .5*float(d @ kb @ d) - float(F @ d)
        for start,B,T,k in ((0,B_edge,L_edge,ks_edge),(2,B_inner,L_inner,ks_inner)):
            w,theta = d[start:start+2]
            ql,qr = w-theta*B/2, w+theta*B/2
            if ql>=0 and qr>=0:
                integral = B*w*w + B**3/12*theta*theta
            elif ql<=0 and qr<=0:
                integral = 0.
            else:
                # Exact ∫positive(w+theta*x)^2 dx, compressed triangular wedge.
                apex = max(ql,qr)
                length = min(B,apex/abs(theta))
                integral = apex*apex*length/3.
            elastic += .5*k*T*integral
        return elastic

    scale = max(1.,float(np.linalg.norm(F,ord=np.inf)))
    converged = False
    count = 0
    for count in range(1,max_iterations+1):
        soil,kt,*_ = response(d)
        residual = kb@d + soil - F
        relative = float(np.linalg.norm(residual,ord=np.inf))/scale
        if relative < tolerance:
            converged = True
            break
        try:
            delta = np.linalg.solve(kb+kt,-residual)
        except np.linalg.LinAlgError as exc:
            raise ValueError('Interação unilateral: tangente singular; provável instabilidade '
                             'ou perda de contacto incompatível com as ações.') from exc
        if not np.all(np.isfinite(delta)):
            raise ValueError('Interação unilateral: incremento não finito.')
        current_energy = energy(d)
        directional = float(residual @ delta)
        step = 1.
        for _ in range(44):
            trial = d + step*delta
            if energy(trial) <= current_energy + 1e-4*step*directional:
                d = trial
                break
            step *= .5
        else:
            raise ValueError('Interação unilateral: a pesquisa de passo não convergiu; '
                             'não utilizar deslocamentos/pressões.')
    if not converged:
        raise ValueError(f'Interação unilateral: não convergiu em {max_iterations} '
                         'iterações; resultado não utilizável.')

    reaction,_,ratio1,ratio2,qmax1,qmax2 = response(d)
    beam_force = kb@d-beam_weight*shape
    force_error = float(reaction[0]+reaction[2]-total_force)
    moment_error = float(reaction[1]+reaction[3]+reaction[2]*L-total_moment)
    mscale = max(1.,abs(total_moment),abs(total_force*L))
    if abs(force_error)>max(tolerance,1e-8)*10*scale or abs(moment_error)>max(tolerance,1e-8)*10*mscale:
        raise ArithmeticError('Interação unilateral: falha no fecho independente de equilíbrio.')

    full = min(ratio1,ratio2)>=1-1e-9
    if full:
        note=('Contacto integral em compressão no modelo unilateral. '
              'Deslocamentos estimativos dependentes de ks; ELS geotécnico ainda por verificar.')
    else:
        note=(f'Contacto parcial sem tração fictícia: área comprimida '
              f'bordo={100*ratio1:.1f}%, interior={100*ratio2:.1f}%. '
              'Pressões e assentamentos estimativos do modelo Winkler; '
              'verificar rotações, redistribuição e ELS geotécnico por método independente.')
    qmin1 = 0. if ratio1<1-1e-9 else ks_edge*min(d[0]-d[1]*B_edge/2,d[0]+d[1]*B_edge/2)
    qmin2 = 0. if ratio2<1-1e-9 else ks_inner*min(d[2]-d[3]*B_inner/2,d[2]+d[3]*B_inner/2)
    return SSIResult(float(1000*d[0]),float(1000*d[2]),
                     float(1000*d[1]),float(1000*d[3]),float(1000*(d[2]-d[0])),
                     float(max(0.,qmin1)),float(qmax1),float(max(0.,qmin2)),float(qmax2),
                     float(reaction[0]),float(reaction[2]),
                     float(reaction[1]),float(reaction[3]),
                     tuple(float(x) for x in beam_force),
                     force_error,moment_error,full,note,
                     float(ratio1),float(ratio2),count,True)
