"""Local exact-geometry mesh for rectangular pads with near-coincident stations.
Delaunay triangles are subdivided into three convex quadrilaterals; no displaced
physical connection, duplicate soil area or rigid proxy. Experimental; quality
and equilibrium checks are mandatory, and section recovery requires validation.
"""
from math import hypot, sqrt
import numpy as np
from .foundation_network import NetworkError


def shape(u,v):
    n=np.array([(1-u)*(1-v),u*(1-v),u*v,(1-u)*v])
    d=np.array([[-(1-v),-(1-u)], [1-v,-u], [v,u], [-v,1-u]])
    return n,d


def quad_weights(corners,point):
    xy=np.asarray(corners,dtype=float);target=np.asarray(point,dtype=float)
    u=v=.5
    for _ in range(16):
        n,d=shape(u,v);r=n@xy-target
        if np.linalg.norm(r)<1e-10:break
        try:du,dv=np.linalg.solve(xy.T@d,r)
        except np.linalg.LinAlgError:return None
        u-=du;v-=dv
        if max(abs(u),abs(v))>10:return None
    n,_=shape(u,v)
    if np.linalg.norm(n@xy-target)>1e-8 or not (-1e-8<=u<=1+1e-8 and -1e-8<=v<=1+1e-8):return None
    return np.maximum(n,0.)/np.maximum(n,0.).sum()


def tributaries(corners):
    xy=np.asarray(corners,dtype=float);a=np.zeros(4)
    for u in (.5-.5/sqrt(3),.5+.5/sqrt(3)):
        for v in (.5-.5/sqrt(3),.5+.5/sqrt(3)):
            n,d=shape(u,v);J=xy.T@d;det=np.linalg.det(J)
            if det<=1e-9:raise NetworkError('Malha adaptativa: Jacobiano não positivo ou célula degenerada.')
            c=np.linalg.norm(J[:,0])*np.linalg.norm(J[:,1])
            if det/c<.12:raise NetworkError('Malha adaptativa: ângulo/Jacobiano de qualidade insuficiente.')
            a+=n*det/4
    return a


def adaptive_rectangle(B,L,nx,ny,positions):
    from scipy.spatial import Delaunay
    # Use reasonably isotropic seeds, with exact physical anchors first.
    step=max(min(B/nx,L/ny),max(B,L)/32)
    nxx=max(2,min(24,round(B/step)));nyy=max(2,min(32,round(L/step)))
    hx=B/nxx;hy=L/nyy
    points=[]
    def add(x,y):
        for i,(a,b) in enumerate(points):
            if hypot(x-a,y-b)<1e-8:return i
        points.append((float(x),float(y)));return len(points)-1
    for x in (-B/2,B/2):
        for y in (-L/2,L/2):add(x,y)
    center=add(0.,0.)
    joins={(i,side):add(x,y) for i,side,x,y in positions if i>=0}
    # True near-coincident physical points are not silently merged.
    if any(hypot(a-c,b-d)<.01 for i,(a,b) in enumerate(points) for c,d in points[i+1:]):
        raise NetworkError('Malha adaptativa: pontos físicos distintos a menos de 10 mm; rever ligação.')
    anchors=list(points)
    for i in range(nxx+1):
        for j in range(nyy+1):
            x=-B/2+i*hx;y=-L/2+j*hy
            boundary=i in (0,nxx) or j in (0,nyy)
            # Keep boundary corners; avoid tiny triangles near physical nodes.
            if any(hypot(x-a,y-b)<.35*min(hx,hy) for a,b in anchors):continue
            add(x,y)
    # Refine the border opposite a nearby physical point only if it is on it.
    tri=Delaunay(np.asarray(points));faces=[];areas={}
    for inds in tri.simplices:
        ids=list(map(int,inds));a,b,c=[np.array(points[i]) for i in ids]
        if np.linalg.det(np.column_stack((b-a,c-a)))<0:ids[1],ids[2]=ids[2],ids[1]
        mids=[add(*((np.array(points[ids[i]])+np.array(points[ids[(i+1)%3]]))/2)) for i in range(3)]
        g=add(*np.mean([points[i] for i in ids],axis=0))
        for i in range(3):
            q=(ids[i],mids[i],g,mids[(i-1)%3]);weights=tributaries([points[t] for t in q])
            for k,v in zip(q,weights):areas[k]=areas.get(k,0.)+float(v)
            faces.append(q)
    if abs(sum(areas.values())-B*L)>1e-8*max(1,B*L):raise NetworkError('Malha adaptativa: área não conservada.')
    if any(k not in areas for k in [center,*joins.values()]):raise NetworkError('Malha adaptativa: ligação sem elemento.')
    return points,faces,areas,center,joins
