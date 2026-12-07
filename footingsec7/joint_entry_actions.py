"""Concomitant beam-entry resultants, including distributed self-weight.
The cut is the first perpendicular plane wholly outside the receiving pad
in plan, not an oblique concrete interface or 3D stress field. The short
stub is part of the free body; its model weight is not a new project load.
"""
from math import isfinite
import numpy as np
from shapely.geometry import Point, Polygon
from .beam_span_actions import uniform_span_actions


def exterior_station(base, centre, direction, width, span):
    p=np.asarray(centre,float); d=np.asarray(direction,float)
    if p.shape!=(2,) or d.shape!=(2,) or not np.isfinite(np.r_[p,d,width,span]).all() or min(width,span)<=0 or abs(np.linalg.norm(d)-1)>1e-8:
        raise ValueError('Geometria de estação inválida.')
    if base.geom_type!='Polygon' or not base.is_valid or not base.equals(base.convex_hull) or not base.buffer(1e-8).covers(Point(p)):
        raise ValueError('Domínio recetor convexo e centro contido necessários.')
    v=np.array([-d[1],d[0]]); extent=max(np.linalg.norm(np.array(q)-p) for q in base.exterior.coords)+width+1.
    strip=Polygon([p-extent*d-width/2*v,p+extent*d-width/2*v,p+extent*d+width/2*v,p-extent*d+width/2*v]); overlap=base.intersection(strip)
    if overlap.geom_type!='Polygon' or overlap.area<=0:raise ValueError('Sem interseção física de área.')
    s=max(float((np.asarray(q)-p)@d) for q in overlap.exterior.coords)
    if not 1e-8<s<span-1e-8:raise ValueError('Plano exterior fora do vão modelado.')
    return s


def recover_entry_action(row, side, base, width_m):
    """Return signed global action of the outer beam on the enlarged free body.

    Compare both nominal local/global endpoints independently and close all
    six components after adding the actual uniformly distributed stub weight.
    Assumes straight, horizontal, non-composite beam with local z global Z.
    """
    if side not in ('A','B') or row.get('internal_rib') is not False:raise ValueError('Extremidade ou viga exterior inválida.')
    a,b=(np.asarray(row['global_'+k],float) for k in ('A','B'))
    L=float(row['span_m']); w=float(row['uniform_weight_kN_m']); width=float(width_m)
    if a.shape!=(2,) or b.shape!=(2,) or not np.isfinite(np.r_[a,b,L,w,width]).all() or min(L,width)<=0 or w<0 or abs(np.linalg.norm(b-a)-L)>max(1e-8,1e-8*L):raise ValueError('Vão ou peso incompatível.')
    d=(b-a)/L; R=np.array([[d[0],-d[1],0.],[d[1],d[0],0.],[0.,0.,1.]])
    def glob(v):return np.r_[R@v[:3],R@v[3:]]
    def close(a,b):
        if a.shape!=(6,) or b.shape!=(6,) or not np.isfinite(np.r_[a,b]).all() or not np.allclose(a,b,rtol=1e-7,atol=1e-6):raise ValueError('Equilíbrio/transformação 6D incompatível.')
    ea,eb=(np.asarray(row['end_'+k],float) for k in ('A','B'))
    uniform_span_actions(ea,eb,L,w)
    for key,v in [('A',ea),('B',eb)]:close(glob(v),np.asarray(row['global_force_'+key],float))
    sign=1 if side=='A' else -1; p=a if side=='A' else b
    s=exterior_station(base,p,sign*d,width,L); x=s if side=='A' else L-s
    n,vy,vz,t,my,mz=ea
    section=np.array([-n,-vy,-vz+w*x,-t,-my-vz*x+w*x*x/2,-mz+vy*x]); cut=sign*glob(section)
    cut_xy=p+sign*d*s; dr=np.r_[cut_xy-p,0.]; Fw=np.array([0.,0.,-w*s]); W=np.r_[Fw,np.cross(dr/2,Fw)]
    moved=np.r_[cut[:3],cut[3:]+np.cross(dr,cut[:3])]; nominal=-np.asarray(row['global_force_'+side],float); residual=moved+W-nominal
    close(moved+W,nominal)
    return dict(beam=row['name'],side=side,member=row['start' if side=='A' else 'end'],station_from_node_m=s,station_from_A_m=x,cut_xy_m=cut_xy.tolist(),nominal_xy_m=p.tolist(),weight_kN_m=w,section_local_6d=section.tolist(),action_cut_global_6d=cut.tolist(),stub_weight_global_6d_at_node=W.tolist(),nominal_action_global_6d=nominal.tolist(),residual_6d=residual.tolist(),scope='Corte perpendicular exterior à sapata em planta; torsor de viga elástica, não campo 3D ou face de interface; sem dimensionamento STM.')
