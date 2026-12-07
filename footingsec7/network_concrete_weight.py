"""Experimental weight-only variant: coplanar prisms, exact polygon integrals.
No change in beam/plate stiffness, soil, fill or structural qualification.
Beam overlaps outside plates are allocated by sorted beam name (explicit convention).
"""
from math import hypot, isfinite
import numpy as np
from shapely.geometry import Polygon, box
from shapely.geometry.polygon import orient
from shapely.ops import unary_union
from shapely.affinity import affine_transform
from .network_interfaces import boundary
from .foundation_network import NetworkError

_G,_W=np.polynomial.legendre.leggauss(4)

def moments(poly):
    """Integrals of x^0..3, y*x^0..1 over local polygon, exact Green quadrature."""
    out=np.zeros(6)
    if poly.is_empty:return out
    if poly.geom_type!='Polygon':
        if hasattr(poly,'geoms'):
            for g in poly.geoms:out+=moments(g)
        return out
    p=orient(poly,sign=1.)
    for ring in [p.exterior,*p.interiors]:
        for (x0,y0),(x1,y1) in zip(ring.coords,list(ring.coords)[1:]):
            x=x0+(x1-x0)*(_G+1)/2;y=y0+(y1-y0)*(_G+1)/2
            dy=(y1-y0)/2
            out[:4]+=dy*np.array([np.dot(_W,x**(k+1)/(k+1)) for k in range(4)])
            out[4:]+=dy*np.array([np.dot(_W,y*x**(k+1)/(k+1)) for k in range(2)])
    return out


def plan_weight(pads,beams):
    if not pads or not beams or any(b.internal_rib for b in beams):raise NetworkError('Peso união experimental: requer placas e vigas exteriores, sem nervuras.')
    h=pads[0].h;gamma=pads[0].gamma_kN_m3
    if min(h,gamma)<=0 or not all(isfinite(x) for x in (h,gamma)) or any(abs(o.h-h)>1e-8 or abs(o.gamma_kN_m3-gamma)>1e-8 for o in (*pads,*beams)):
        raise NetworkError('Peso união experimental: altura e densidade comuns necessárias.')
    if len({b.name for b in beams})!=len(beams) or any(not b.name for b in beams):raise NetworkError('Peso união: nomes de vigas únicos necessários.')
    ps=[Polygon(boundary(p)) for p in pads];covered=unary_union(ps)
    if not all(p.is_valid for p in ps) or sum(p.area for p in ps)-covered.area>1e-7:raise NetworkError('Peso união: placas devem estar previamente fundidas.')
    plate=covered;lookup={p.name:p for p in pads};rows={};full=[]
    for i,b in sorted(enumerate(beams),key=lambda v:v[1].name):
        p,z=lookup[b.start],lookup[b.end];a=(b.start_x,b.start_y) if b.start_node else (p.x,p.y);c=(b.end_x,b.end_y) if b.end_node else (z.x,z.y)
        L=hypot(c[0]-a[0],c[1]-a[1]);dx=(c[0]-a[0])/L;dy=(c[1]-a[1])/L
        if not isfinite(L) or min(L,b.b)<=0:raise NetworkError('Peso união: viga degenerada.')
        # local x, y = along, left. Rotate/translate rectangle to global.
        footprint=affine_transform(box(0,-b.b/2,L,b.b/2),[dx,-dy,dy,dx,*a]);full.append(footprint)
        outside=footprint.difference(plate);net=footprint.difference(covered);covered=covered.union(footprint)
        local=affine_transform(net,[dx,dy,-dy,dx,-dx*a[0]-dy*a[1],dy*a[0]-dx*a[1]])
        m=moments(local)
        if abs(m[0]-net.area)>1e-7:raise NetworkError('Peso união: integração de área incompatível.')
        rows[i]=dict(name=b.name,length=L,direction=(dx,dy),origin=a,polygon=local,integrals=m,
            nominal_area=footprint.area,plate_overlap_area=footprint.area-outside.area,beam_overlap_area=outside.area-net.area,net_area=net.area,density=h*gamma)
    expected=unary_union([plate,*full]);area=plate.area+sum(r['net_area'] for r in rows.values())
    if abs(area-expected.area)>1e-7:raise NetworkError('Peso união: fecho global de áreas falhou.')
    # Compare independently integrated global first moments as well as area.
    for k in (0,1):
        calc=plate.area*plate.centroid.coords[0][k]
        for r in rows.values():
            d=r['direction'];m=r['integrals'];calc+=r['origin'][k]*m[0]+d[k]*m[1]+(-d[1] if k==0 else d[0])*m[4]
        if abs(calc-expected.area*expected.centroid.coords[0][k])>1e-6:raise NetworkError('Peso união: primeiro momento global incompatível.')
    return rows,dict(plate_volume_m3=plate.area*h,nominal_beam_volume_m3=sum(r['nominal_area'] for r in rows.values())*h,
        overlap_plate_volume_m3=sum(r['plate_overlap_area'] for r in rows.values())*h,overlap_beam_volume_m3=sum(r['beam_overlap_area'] for r in rows.values())*h,
        net_beam_volume_m3=sum(r['net_area'] for r in rows.values())*h,union_volume_m3=expected.area*h,
        allocation='Ordem lexicográfica de nomes: placas prioritárias; interseções viga-viga atribuídas à primeira viga.',
        beams=[{k:v for k,v in r.items() if k not in ('polygon','integrals')} for r in rows.values()])


def equivalent_load(row,factor):
    """Consistent Euler-Bernoulli nodal loads, incl. transverse gravity eccentricity."""
    A,X,X2,X3,Y,XY=row['integrals']*row['density']*factor;L=row['length']
    a=np.array([0,0,-(A-3*X2/L**2+2*X3/L**3),-(Y-XY/L),X-2*X2/L+X3/L**2,0.])
    b=np.array([0,0,-(3*X2/L**2-2*X3/L**3),-XY/L,-X2/L+X3/L**2,0.])
    dx,dy=row['direction'];R=np.array([[dx,-dy,0],[dy,dx,0],[0,0,1]])
    def glob(v):return np.r_[R@v[:3],R@v[3:]]
    return a,b,glob(a),glob(b)


def section_at(row,factor,end_A,x):
    L=row['length'];x=max(0.,min(L,float(x)))
    cut=row['polygon'].intersection(box(-1,-1e6,x,1e6)) if x<L else row['polygon']
    W,X,_,_,Y,_=moments(cut)*row['density']*factor
    n,vy,vz,t,my,mz=end_A
    return (-n,-vy,-vz+W,-t+Y,-my-vz*x+x*W-X,-mz+vy*x)


def recover_sections(row,factor,a,b):
    L=row['length'];last=np.array(section_at(row,factor,a,L));res=last-np.array(b)
    if not np.allclose(last,b,atol=1e-6,rtol=1e-7):raise NetworkError(f'Peso união: balanço da viga {row["name"]} incompatível: {res}')
    xs={0.,L}
    # Shear is monotonic for positive downward gravity; its zero locates My extremum.
    if a[2]>0 and last[2]>0:
        from scipy.optimize import brentq
        xs.add(brentq(lambda x:section_at(row,factor,a,x)[2],0,L))
    return [dict(x_m=x,section='A' if x==0 else 'B' if x==L else 'VZ=0',actions=section_at(row,factor,a,x)) for x in sorted(xs)],res.tolist()
