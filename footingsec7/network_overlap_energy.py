"""Elastic beam overlap diagnostic; never modifies stiffness or qualifies design.

For nodally applied equivalent gravity loads, restore the elastic end forces
(Ku) before integrating strain energy. Only axial and two bending modes are
allocated to the footprint; torsion is deliberately not spatially allocated.
"""
from math import isfinite
import numpy as np
from shapely.geometry import box
from shapely.geometry.polygon import orient
from .foundation_network import NetworkError
from .network_concrete_weight import moments, equivalent_load

_G,_W=np.polynomial.legendre.leggauss(5)


def _integral(poly, a, b, c, d):
    """Integrate (a+b*x+c*y+d*x*y)^2 by Green's theorem."""
    if poly.is_empty: return 0.
    if poly.geom_type != 'Polygon':
        return sum(_integral(g,a,b,c,d) for g in getattr(poly,'geoms',()))
    total=0.
    p=orient(poly,sign=1.)
    for ring in [p.exterior,*p.interiors]:
        for (x0,y0),(x1,y1) in zip(ring.coords,list(ring.coords)[1:]):
            x=x0+(x1-x0)*(_G+1)/2; y=y0+(y1-y0)*(_G+1)/2
            A=a+c*y; B=b+d*y
            total+=(y1-y0)/2*np.dot(_W,A*A*x+A*B*x*x+B*B*x**3/3)
    return float(total)


def overlap_energy(*, length, width, height, E_MPa, net_polygon, end_A, end_B, density, factor):
    """kNm of beam strain energy, on nominal and already allocated footprints.

    Assumes straight, prismatic elastic Euler-Bernoulli member, common
    midplane/height, and weight variant 2343 (no element distributed loads).
    Normal stress = N/A + My*z/Iy - Mz*y/Iz in local axes. The signs follow
    positive section actions on the +x face. No shell stress equivalence assumed.
    """
    L,b,h,E=map(float,(length,width,height,E_MPa)); E*=1000
    if not all(isfinite(x) and x>0 for x in (L,b,h,E,density)) or not isfinite(factor) or factor<0:
        raise NetworkError('Energia: parâmetros inválidos.')
    if not net_polygon.is_valid: raise NetworkError('Energia: polígono inválido.')
    full=box(0,-b/2,L,b/2)
    if net_polygon.difference(full).area>1e-8: raise NetworkError('Energia: polígono fora da viga.')
    net=net_polygon.intersection(full); over=full.difference(net)
    f0=np.asarray(end_A,dtype=float); f1=np.asarray(end_B,dtype=float)
    if f0.shape!=(6,) or f1.shape!=(6,) or not np.isfinite(np.r_[f0,f1]).all(): raise NetworkError('Energia: torçores inválidos.')
    ea,eb,*_=equivalent_load(dict(integrals=moments(net),density=density,length=L,direction=(1.,0.)),factor)
    f0=f0+ea; f1=f1+eb
    n,vy,vz,t,my,mz=f0
    expected=np.array([-n,-vy,-vz,-t,-my-vz*L,-mz+vy*L])
    if not np.allclose(expected,f1,atol=2e-6,rtol=1e-7): raise NetworkError('Energia: força elástica não fecha sem carga distribuída.')
    A=b*h; Iy=b*h**3/12; Iz=h*b**3/12
    def integrate(p):
        # z integration cancels the cross term involving My.
        axial_bend_y=h*_integral(p,-n/A,0.,mz/Iz,-vy/Iz)
        bend_z=h**3/12*_integral(p,-my/Iy,-vz/Iy,0.,0.)
        return (axial_bend_y+bend_z)/(2*E)
    total=integrate(full); u_net=integrate(net); u_over=integrate(over)
    # independent closed-form full-section integral
    def square_linear(a,z):return L*(a*a+a*z+z*z)/3
    ref=(L*n*n/A+square_linear(-my,f1[4])/Iy+square_linear(-mz,f1[5])/Iz)/(2*E)
    tol=1e-10*max(1.,ref)
    if min(total,u_net,u_over)<-tol or abs(total-ref)>tol or abs(total-u_net-u_over)>tol:
        raise NetworkError('Energia: fecho integral incompatível.')
    return dict(nominal_area_m2=full.area,overlap_area_m2=over.area,nominal_energy_kNm=max(0.,total),
        overlap_energy_kNm=max(0.,u_over),net_energy_kNm=max(0.,u_net),
        overlap_fraction=(max(0.,u_over)/total if total>1e-14 else None),
        reference_error_kNm=abs(total-ref),closure_error_kNm=abs(total-u_net-u_over),
        elastic_end_A=f0.tolist(),elastic_end_B=f1.tolist(),
        design_eligible=False)
