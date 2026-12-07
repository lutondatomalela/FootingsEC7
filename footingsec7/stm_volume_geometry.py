"""Exact planar half-space geometry for rectangular STM compression volumes.
Small explicit engineering models only. Overlap is a geometric condition,
not a stress-field or concrete resistance calculation. Units m, m³.
"""
from itertools import combinations,product
import numpy as np
from scipy.spatial import ConvexHull,QhullError


def box(center,axes,half_sizes):
    c=np.asarray(center,float);R=np.asarray(axes,float);h=np.asarray(half_sizes,float)
    if c.shape!=(3,) or R.shape!=(3,3) or h.shape!=(3,) or not np.isfinite(np.r_[c,R.ravel(),h]).all() or np.any(h<=0) or not np.allclose(R.T@R,np.eye(3),atol=1e-8,rtol=0):
        raise ValueError('Volume retangular STM inválido.')
    vertices=c+np.asarray(list(product((-1,1),repeat=3)))*h@R.T
    return dict(center=c,axes=R,half=h,vertices=vertices)


def contains(v,points,tol=1e-8):
    return bool(np.all(abs((np.asarray(points)-v['center'])@v['axes'])<=v['half']+tol))


def intersection(a,b):
    """Vertices and volume of common convex polyhedron. Empty/lower-dimensional
    intersections have zero volume. Recenter to avoid global-coordinate loss.
    """
    if np.any(np.minimum(a['vertices'].max(0),b['vertices'].max(0))<np.maximum(a['vertices'].min(0),b['vertices'].min(0))-1e-9):return np.empty((0,3)),0.
    o=(a['center']+b['center'])/2
    mats=[];bounds=[]
    for z in (a,b):
        n=np.r_[z['axes'].T,-z['axes'].T]
        mats.append(n);bounds.append(np.tile(z['half'],2)+n@(z['center']-o))
    A=np.vstack(mats);B=np.concatenate(bounds);vs=[]
    for ids in combinations(range(len(B)),3):
        rows=A[list(ids)];rhs=B[list(ids)]
        if abs(np.linalg.det(rows))<1e-10:continue
        x=np.linalg.solve(rows,rhs)
        if np.max(A@x-B)<=1e-9 and not any(np.linalg.norm(x-y)<=1e-9 for y in vs):vs.append(x)
    if len(vs)<4:return np.asarray(vs).reshape(-1,3)+o,0.
    q=np.asarray(vs)
    if np.linalg.matrix_rank(q-q[0],tol=1e-9)<3:return q+o,0.
    try:volume=float(ConvexHull(q).volume)
    except QhullError as exc:raise ValueError('Interseção de volumes STM não resolvida.') from exc
    return q+o,volume
