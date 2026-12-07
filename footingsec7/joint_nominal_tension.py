"""Optimistic nominal-section axial/biaxial equilibrium screen, NOT EC2 design.

Positive normal force is tensile (force on receiver towards the beam span).
Compression is unconstrained in magnitude and may act anywhere in the gross
rectangle. No concrete tensile stress, no shear/torsion, no compatibility.
A feasible relaxed solution is not a physical section or an STM solution.
"""
from math import isfinite
import numpy as np
from scipy.optimize import linprog


def _vector(value,n):
    a=np.asarray(value,dtype=float)
    if a.shape!=(n,) or not np.isfinite(a).all():
        raise ValueError('Vetor inválido.')
    return a


def nominal_actions(wrench,span_direction):
    """Wrench about nominal centroid; transverse axis z_global cross span."""
    w=_vector(wrench,6); d=_vector(span_direction,2)
    if abs(np.linalg.norm(d)-1)>1e-8:raise ValueError('Direção não unitária.')
    u=np.array([*d,0.]); v=np.array([-d[1],d[0],0.])
    return dict(N_kN=float(w[:3]@u),Mt_kNm=float(w[3:]@v),Mz_kNm=float(w[5]),
                Vt_kN=float(w[:3]@v),Vz_kN=float(w[2]),Torsion_kNm=float(w[3:]@u))


def tension_lower_bound(N,Mt,Mz,b,h):
    """Exact lower bound with arbitrary tensile/compressive resultants in gross rectangle.
    |Mt| <= h/2*(T+C), |Mz| <= b/2*(T+C), N=T-C.
    The bound is attained in this relaxation (no strength or area limits).
    """
    N,Mt,Mz,b,h=map(float,(N,Mt,Mz,b,h))
    if not all(map(isfinite,(N,Mt,Mz,b,h))) or min(b,h)<=0:raise ValueError('Secção/ações inválidas.')
    return max(0.,N,N/2+abs(Mt)/h,N/2+abs(Mz)/b)


def relaxed_bar_equilibrium(N,Mt,Mz,b,h,bars):
    """bars: (transverse coordinate m, height relative to centre m, limit kN).
    Minimise peak tensile force/limit; compression is an unlimited nonnegative
    combination of four corner forces. No proof of concrete stresses or hooks.
    The four corners span all possible compressive-resultant centroids.
    """
    low=tension_lower_bound(N,Mt,Mz,b,h)
    a=np.asarray(bars,float)
    if a.ndim!=2 or a.shape[1]!=3 or not len(a) or not np.isfinite(a).all():raise ValueError('Varões inválidos.')
    if np.any(a[:,2]<=0) or np.any(abs(a[:,0])>=b/2) or np.any(abs(a[:,1])>=h/2):raise ValueError('Limites/posições de varões inválidos.')
    if len(set(map(tuple,a[:,:2])))!=len(a):raise ValueError('Varões repetidos.')
    n=len(a); corners=[(y,z) for y in (-b/2,b/2) for z in (-h/2,h/2)]
    # Scale moment equations by half-section dimensions (all equations in kN).
    A=np.array([[1,z/(h/2),-y/(b/2)] for y,z,_ in a]+[[-1,-z/(h/2),y/(b/2)] for y,z in corners]).T
    A=np.column_stack([A,np.zeros(3)]); target=np.array([N,Mt/(h/2),Mz/(b/2)])
    ub=np.zeros((n,n+5));ub[:,:n]=np.eye(n);ub[:,-1]=-a[:,2]
    cost=np.zeros(n+5);cost[-1]=1.
    sol=linprog(cost,A_ub=ub,b_ub=np.zeros(n),A_eq=A,b_eq=target,bounds=(0,None),method='highs')
    if not sol.success or sol.x is None:raise RuntimeError('Equilíbrio relaxado não resolvido: '+str(sol.message))
    x=sol.x;tol=max(1e-6,1e-9*max(1.,np.max(abs(target))))
    if not np.isfinite(x).all() or np.max(abs(A@x-target))>tol or np.min(x)<-tol or np.max(ub@x)>tol or sum(x[:n])<low-tol:
        raise RuntimeError('Resíduos/limites do equilíbrio relaxado inválidos.')
    # Independent analytical certificate: compression resultant must lie in
    # the gross rectangle. All coefficients of tension in these inequalities
    # are nonnegative, so saturation of all bar bounds is the most permissive.
    y,z,cap=a.T
    ratios=[N/sum(cap), (Mt+h/2*N)/sum(cap*(h/2+z)),
            (-Mt+h/2*N)/sum(cap*(h/2-z)),
            (Mz+b/2*N)/sum(cap*(b/2-y)),
            (-Mz+b/2*N)/sum(cap*(b/2+y))]
    certificate=max(0.,*ratios)
    if abs(x[-1]-certificate)>max(1e-8,1e-8*certificate):
        raise RuntimeError('Otimização e certificado analítico divergentes.')
    residual=(A@x-target)*[1,h/2,b/2]
    return dict(min_peak_ratio=float(x[-1]),analytical_ratio=float(certificate),tension_lower_bound_kN=low,
                witness_tension_kN=x[:n].tolist(),witness_compression_kN=x[n:n+4].tolist(),
                residual_N_Mt_Mz=residual.tolist(),
                relaxed_within_limits=bool(x[-1]<=1+1e-8),ec2_design_eligibility='NÃO')
