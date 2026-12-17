"""Consistent uniform line loads on physical convex Q4 meshes.
Split at element boundaries; integrate shape functions on each open interval.
A line coincident with an element edge is integrated once, never twice.
"""
import numpy as np
from shapely.geometry import LineString, Polygon
from shapely.strtree import STRtree
from .network_adaptive_mesh import quad_weights
from .foundation_network import NetworkError


def triangle_weights(corners,point):
    xy=np.asarray(corners,float);a,b,c=xy
    try:uv=np.linalg.solve(np.column_stack([b-a,c-a]),np.asarray(point,float)-a)
    except np.linalg.LinAlgError:return None
    weights=np.r_[1-uv.sum(),uv]
    if not np.isfinite(weights).all() or min(weights)<-1e-8:return None
    weights=np.maximum(weights,0.)
    return weights/weights.sum()


def line_mesh(p0, p1, corners, tree=None):
    p0=np.asarray(p0,float);p1=np.asarray(p1,float);v=p1-p0;L=float(np.linalg.norm(v))
    if not np.isfinite(np.r_[p0,p1]).all() or L<1e-8:
        raise NetworkError('Integração linear: troço inválido.')
    line=LineString([p0,p1]);tree=tree if tree is not None else STRtree([Polygon(c) for c in corners]);intervals=[]
    for i in sorted(map(int,tree.query(line))):
        g=tree.geometries[i].intersection(line)
        for part in getattr(g,'geoms',(g,)):
            if part.geom_type!='LineString' or part.length<1e-12:continue
            ts=[float(np.dot(np.asarray(x)-p0,v)/L**2) for x in part.coords]
            lo,hi=max(0.,min(ts)),min(1.,max(ts))
            if hi-lo>1e-12:intervals.append((lo,hi,i))
    stops=sorted([0.,1.]+[x for a,b,i in intervals for x in (a,b)])
    unique=[]
    for x in stops:
        if not unique or x-unique[-1]>1e-10:unique.append(x)
    unique[-1]=1.
    gauss,weights=np.polynomial.legendre.leggauss(4)
    out=[]
    for a,b in zip(unique,unique[1:]):
        mid=(a+b)/2
        candidates=[i for lo,hi,i in intervals if lo-1e-10<=mid<=hi+1e-10]
        if not candidates:raise NetworkError('Integração linear: troço não coberto pela malha física.')
        i=min(candidates)
        for g,w in zip(gauss,weights):
            t=mid+float(g)*(b-a)/2;point=p0+t*v;shape=(triangle_weights(corners[i],point) if len(corners[i])==3 else quad_weights(corners[i],point))
            if shape is None:raise NetworkError('Integração linear: função de forma não recuperada.')
            out.append((i,shape,float(w)*(b-a)/2))
    if abs(sum(x[2] for x in out)-1.)>1e-9:raise NetworkError('Integração linear: comprimento não conservado.')
    return out
