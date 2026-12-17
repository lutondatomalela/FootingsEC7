"""Qualification of fixed physical section traces; not an equilibrium correction."""
import numpy as np
POLICY='FIXED_CUT_THREE_MESH_1'
def qualify(levels, *, rtol=.05, atol=.01):
    if len(levels)<3 or not 0<rtol<1 or atol<=0:raise ValueError('Três níveis e tolerâncias positivas necessários.')
    if len({l['geometry'] for l in levels})!=1:raise ValueError('Secção física alterada.')
    def within(a,b):
        a,b=np.asarray(a,float),np.asarray(b,float)
        if a.shape!=(6,) or b.shape!=(6,) or not np.isfinite(np.r_[a,b]).all():raise ValueError('Torsor inválido.')
        return (abs(a-b)<=np.maximum(atol,rtol*np.maximum(abs(a),abs(b))))
    refined=all(b['elements']>a['elements'] and b['max_area']<a['max_area']-1e-12 for a,b in zip(levels,levels[1:]))
    deltas=[within(a['trace'],b['trace']).tolist() for a,b in zip(levels,levels[1:])]
    balance=[np.logical_and.reduce([within(l['trace'],-np.asarray(v,float)) for v in l['external']]).tolist() for l in levels]
    qualified=refined and all(all(x) for x in deltas+balance)
    return dict(policy=POLICY,strict_refinement=refined,successive_within=deltas,independent_balance_within=balance,qualified_sample=qualified,design_eligible=False,rtol=rtol,atol=atol)
