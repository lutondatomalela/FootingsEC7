"""Experimental geometric local-feature grading for native line meshes.

Only boundary subdivisions; native OpenSees still generates all FE cells.
A physical constraint is never moved, joined or removed. The factor and
budget are predeclared; failure does not retry with a relaxed quality gate.
"""
from collections import Counter
from math import ceil,dist
import numpy as np
from shapely.geometry import LineString,Point
from .foundation_network import NetworkError
from .network_native_conforming import _key,_edge

POLICY='NATIVE_LINE_FEATURE_GRADING_DEV37_1'

def grade_by_features(plan,h,max_nodes=60000,*,factor=.8):
    if factor not in (.25,.5,.8):raise NetworkError('Feature grading: only the explicit diagnostic policies are supported.')
    coords=dict(plan['coordinates']);old_steps=plan['steps'];original=list(old_steps)
    geometries={e:LineString([coords[k] for k in e]) for e in original}
    anchors=[Point(q) for q in plan['anchors']];steps={};parts={};added=0
    def register(v):
        q=tuple(map(float,v));k=_key(q)
        if k in coords and dist(q,coords[k])>2e-10:raise NetworkError('Feature grading: coordinate collision.')
        coords.setdefault(k,q);return k
    for e in original:
        a,b=e;g=geometries[e];va,vb=np.array(coords[a]),np.array(coords[b]);d=vb-va;L=np.linalg.norm(d);u=d/L
        obstacles=[]
        for f,other in geometries.items():
            if set(e)&set(f):continue
            # Ignore all segments lying on the same straight physical line.
            if max(abs(u[0]*(coords[k][1]-va[1])-u[1]*(coords[k][0]-va[0])) for k in f)<=1e-9:continue
            if g.distance(other)<h/factor:obstacles.append(other)
        for q in anchors:
            if 1e-9<g.distance(q)<h/factor:obstacles.append(q)
        def split_interval(x,y,depth=0):
            nonlocal added
            vx,vy=np.array(coords[x]),np.array(coords[y]);length=dist(vx,vy);s=min(old_steps[e],length/2)
            if not obstacles:target=s
            else:
                sub=LineString([vx,vy]);sep=min(sub.distance(o) for o in obstacles);target=min(s,factor*sep)
            if target<1e-8 or depth>35:raise NetworkError('Feature grading: unresolved near-coincident constraints.')
            # Native lines generate uniform nodes. Split the constraint
            # geometrically only where the local size needs to vary.
            if s<=target*(1+1e-10) or length<=4*target:
                k=_edge(x,y);steps[k]=target;return [k]
            z=register((vx+vy)/2);added+=1
            if added+len(original)>max_nodes:raise NetworkError('Feature grading: boundary subdivision budget exceeded.')
            return split_interval(x,z,depth+1)+split_interval(z,y,depth+1)
        parts[e]=split_interval(a,b)
    edges=[[q for e in es for q in parts[e]] for es in plan['domain_edges']]
    # Conservative count, checked again by the native mesher after allocation.
    estimated=int(ceil(3*plan['poly'].area/h**2+sum(ceil(dist(coords[a],coords[b])/s)+1 for (a,b),s in steps.items())+len(plan['anchors'])+100*len(plan['domains'])))
    if estimated>max_nodes:raise NetworkError(f'Feature grading: preventive budget exceeded ({estimated}>{max_nodes}).')
    return dict(plan,coordinates=coords,steps=steps,domain_edges=edges,estimated=estimated,feature_grading=dict(policy=POLICY,factor=factor,old_segments=len(original),new_segments=len(steps),new_geometric_stations=added,min_step_m=min(steps.values())))
