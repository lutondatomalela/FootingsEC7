"""Exact local section resultants of a straight elastic beam under uniform -local Z load.
Nodal resisting forces are not section forces: section at A = -end_A, at B = end_B.
All units kN, m, kNm. No smoothing or independent mixing of action components.
"""
from math import isfinite


def uniform_span_actions(end_A,end_B,length,weight_per_m,*,rtol=1e-7,atol=1e-6):
    a,b=tuple(map(float,end_A)),tuple(map(float,end_B))
    L,w=float(length),float(weight_per_m)
    if len(a)!=6 or len(b)!=6 or not all(isfinite(x) for x in (*a,*b,L,w)) or L<=0 or w<0:
        raise ValueError('Dados inválidos da viga uniforme.')
    def at(x):
        n,vy,vz,t,my,mz=a
        return (-n,-vy,-vz+w*x,-t,-my-vz*x+w*x*x/2,-mz+vy*x)
    residual=tuple(x-y for x,y in zip(at(L),b))
    if any(abs(r)>atol+rtol*max(abs(u),abs(v),abs(w*L),abs(w*L*L),1.) for r,u,v in zip(residual,at(L),b)):
        raise ValueError(f'Equilíbrio da viga distribuída incompatível: {residual}')
    xs={0.,L}
    if w>0 and 0<a[2]/w<L:xs.add(a[2]/w)
    return [dict(x_m=x,section=('A' if x==0 else 'B' if x==L else 'VZ=0'),actions=at(x)) for x in sorted(xs)],residual


def beam_action_points(row):
    """Use physical concomitant span extrema; historic results retain ends only."""
    if row.get('span_sections'):
        return [(p['actions'],f"{p['section']} (x={p['x_m']:.6g} m)") for p in row['span_sections']]
    return [(row['end_'+k],k) for k in ('A','B') if len(row.get('end_'+k,()))==6]
