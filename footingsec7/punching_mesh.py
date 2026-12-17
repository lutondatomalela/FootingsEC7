"""Area-conserving reconstruction from actual Q4 connectivity.
Each physical element is partitioned into four subregions with the actual
integrals of its shape functions as areas. Constant pressure per nodal
region preserves each spring reaction; first moments are a reconstruction,
not the discrete nodal moments. No extrapolation across free edges.
"""
import numpy as np
import shapely
from shapely.geometry import Polygon
from .network_adaptive_mesh import tributaries as quad_areas


def physical_base(p):
    return Polygon(p.footprint_local) if p.footprint_local is not None else shapely.box(-p.B/2,-p.L/2,p.B/2,p.L/2)


def _partition(xy, weights):
    def point(u,v):
        return (1-u)*(1-v)*xy[0]+u*(1-v)*xy[1]+u*v*xy[2]+(1-u)*v*xy[3]
    def rect(u0,u1,v0,v1):
        return Polygon([point(u0,v0),point(u1,v0),point(u1,v1),point(u0,v1)])
    def split(f,target):
        # Along either natural coordinate the Jacobian of Q4 is affine,
        # hence the strip area is quadratic. Three evaluations suffice.
        f0,fm,f1=f(0.),f(.5),f(1.)
        A=2*(f1+f0-2*fm);B=f1-f0-A
        lo,hi=0.,1.
        for _ in range(45):
            mid=(lo+hi)/2
            if f0+B*mid+A*mid*mid<target:lo=mid
            else:hi=mid
        return (lo+hi)/2
    u=split(lambda t:rect(0,t,0,1).area,weights[0]+weights[3])
    vleft=split(lambda t:rect(0,u,0,t).area,weights[0]);vright=split(lambda t:rect(u,1,0,t).area,weights[1])
    return [rect(0,u,0,vleft),rect(u,1,0,vright),rect(u,1,vright,1),rect(0,u,vleft,1)]


def recover_cells(p, rows, mesh, xy, *, allow_triangles=False):
    ids={int(r['node']):i for i,r in enumerate(rows)}
    if len(ids)!=len(rows):raise ValueError('Nós de contacto duplicados.')
    pieces=[[] for _ in rows];elements=[]
    for tags in mesh:
        if len(tags) not in ((3,4) if allow_triangles else (4,)) or len(set(tags))!=len(tags) or any(t not in ids for t in tags):raise ValueError('Conectividade de casca incompatível com o contacto ou formulação não autorizada.')
        indices=[ids[t] for t in tags];coords=xy[indices];g=Polygon(coords)
        if not g.is_valid or g.area<=0:raise ValueError('Elemento de contacto inválido.')
        if len(tags)==3:
            # Native linear T3: the median-dual control polygon has exactly
            # integral(N_i)=A/3. No reconstruction of first moment is imposed.
            centre=coords.mean(axis=0);weights=np.full(3,g.area/3)
            parts=[Polygon([coords[i],(coords[i]+coords[(i+1)%3])/2,centre,(coords[i]+coords[(i-1)%3])/2]) for i in range(3)]
        else:weights=quad_areas(coords);parts=_partition(coords,weights)
        if not np.allclose([v.area for v in parts],weights,rtol=1e-8,atol=1e-10):raise ValueError('Partição de casca não conservativa.')
        for i,v in zip(indices,parts):pieces[i].append(v)
        elements.append(g)
    if any(not v for v in pieces):raise ValueError('Nó sem elemento tributário.')
    base=physical_base(p);union=shapely.union_all(elements)
    tol=max(1e-8,base.area*1e-8)
    if union.symmetric_difference(base).area>tol or abs(sum(g.area for g in elements)-base.area)>tol:raise ValueError('Malha não cobre a placa física sem sobreposições.')
    cells=np.array([shapely.union_all(v) for v in pieces],dtype=object)
    if not np.allclose(shapely.area(cells),[r['area_m2'] for r in rows],rtol=1e-6,atol=1e-9):raise ValueError('Áreas tributárias da malha não coincidem com as molas.')
    return cells
