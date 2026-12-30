"""Reconstruct resultants from interface nodal forces in mesh coordinates."""
import numpy as np


def balance(xy,beam,end,local):
    """Compare local beam-end wrenches with the nodal transfer about its centroid."""
    xy=np.asarray(xy,float)
    loads=np.asarray(local,float)
    if (end not in (0,1) or loads.ndim!=2 or loads.shape[1]!=6 or not len(loads)
            or xy.ndim!=2 or xy.shape[1]!=2 or not np.isfinite(loads).all()):
        raise ValueError('Invalid end actions or coordinates')
    ends=np.asarray(beam['face_xy'],float)
    v=ends[1]-ends[0]
    if np.linalg.norm(v)<=0:
        raise ValueError('Zero span')
    x,y=v/np.linalg.norm(v)
    Q=np.array([[x,y,0],[-y,x,0],[0,0,1]])
    ref=(loads.reshape(-1,2,3)@Q).reshape(-1,6)
    result=np.zeros_like(ref)
    nodes=set()
    for block in beam['interface'][end]['blocks']:
        j=block['node']
        if type(j)!=int or not 0<=j<len(xy) or j in nodes:
            raise ValueError('Invalid interface node')
        nodes.add(j)
        f=ref@np.asarray(block['B'],float)
        arm=np.r_[xy[j]-ends[end],beam['h']/2]
        result+=f
        result[:,3:]+=np.cross(arm,f[:,:3])
    if not nodes or not np.isfinite(result).all():
        raise ValueError('Invalid interface transfer')
    err=abs(result-ref)
    return dict(force_kN=float(err[:,:3].max()),moment_kNm=float(err[:,3:].max()))
