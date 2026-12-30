"""Interior edge exchanges, keeping nodes and physical plate boundaries fixed."""
from dataclasses import replace
import numpy as np

def measure(xy,faces):
    t=xy[faces];u=t[:,1]-t[:,0];v=t[:,2]-t[:,0]
    twice=u[:,0]*v[:,1]-u[:,1]*v[:,0]
    if not np.all(twice>0):raise ValueError('Nonpositive triangle')
    return twice/2,((t-np.roll(t,1,1))**2).sum(2).max(1)/twice

def improve(m,threshold=50):
    if not threshold>1:raise ValueError('Invalid threshold')
    f=m.faces.copy();area,q=measure(m.xy,f)
    edges={}
    def sides(t):
        a,b,c=map(int,t)
        return [tuple(sorted(e)) for e in [(a,b),(b,c),(c,a)]]
    for i,t in enumerate(f):
        for e in sides(t):edges.setdefault(e,set()).add(i)
    if any(len(v)>2 for v in edges.values()):raise ValueError('Nonmanifold mesh')
    log=[]
    for _ in range(50):
        prev=len(log)
        for i in np.argsort(-q):
            if q[i]<=threshold:continue
            for e in sides(f[i]):
                if len(edges[e])!=2:continue
                j=next(iter(edges[e]-{i}))
                if m.thickness[i]!=m.thickness[j]:continue
                a,b=e;c,=set(f[i])-set(e);d,=set(f[j])-set(e)
                if edges.get(tuple(sorted((c,d)))):continue
                cand=np.array([[c,d,a],[d,c,b]])
                try:A,Q=measure(m.xy,cand)
                except ValueError:
                    cand=cand[:,::-1]
                    try:A,Q=measure(m.xy,cand)
                    except ValueError:continue
                if Q.max()>=.999*max(q[i],q[j]) or abs(A.sum()-area[i]-area[j])>1e-10:continue
                log.append([int(i),int(j),float(max(q[i],q[j])),float(Q.max())])
                for k in (i,j):
                    for key in sides(f[k]):edges[key].remove(k)
                f[[i,j]]=cand;area[[i,j]]=A;q[[i,j]]=Q
                for k in (i,j):
                    for key in sides(f[k]):edges.setdefault(key,set()).add(k)
                break
        if prev==len(log):break
    return replace(m,faces=f,area=area),log
