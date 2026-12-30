"""Audit per-variant stiffness iterations against the fixed-profile catalogue."""
from math import isfinite


def key(v):
    return v['kind'],v['case'],v['tag'],v['factor']


def geometry(result):
    fields=('name','start','end','b','h','clear_length')
    rows=[tuple(b[k] for k in fields) for b in result['beam_geometry']]
    if not rows or len(set(r[0] for r in rows))!=len(rows):
        raise ValueError('Missing or duplicate beam')
    return sorted(rows)


def coverage(reference, runs, layout_id, *, tolerance=.001):
    """runs contains (mesh, layout_id, final residual, single-case analysis).
    The caller must supply a consistent layout identity and solver evidence.
    """
    if not layout_id or not reference or not 0<tolerance<1:
        raise ValueError('Missing study definition')
    expected={}
    for mesh,result in reference.items():
        expected[mesh]={key(v) for v in result['variants']}
        if not expected[mesh] or len(expected[mesh])!=len(result['variants']):
            raise ValueError('Invalid reference catalogue')
    if len(set(map(frozenset,expected.values())))!=1:
        raise ValueError('Inconsistent action sets across meshes')
    seen={m:set() for m in reference}
    for mesh,identity,residual,result in runs:
        if mesh not in reference or identity!=layout_id or not 0<=residual<tolerance:
            raise ValueError('Wrong mesh, layout or unconverged profile')
        v,=result['variants']
        a,=result['audit']
        k=key(v)
        if k not in expected[mesh] or k in seen[mesh]:
            raise ValueError('Unknown or repeated variant')
        if (geometry(result)!=geometry(reference[mesh]) or
                set(v['beams'])!={b['name'] for b in result['beam_geometry']}):
            raise ValueError('Inconsistent beam definition')
        if v['relaxed'] or a['index']!=0 or not isfinite(a['tolerance']) or not all(
                0<=a[x]<a['tolerance'] for x in ('max_dof_residual','max_stiffness_error')):
            raise ValueError('Failed final audit')
        for b in result['beam_geometry']:
            p=b.get('iy_segments')
            if not p or not all(0<x<=1 for x in p):
                raise ValueError('Missing or invalid stiffness profile')
        seen[mesh].add(k)
    missing={m:sorted(expected[m]-seen[m]) for m in reference}
    return dict(complete=not any(missing.values()),missing=missing,
                common=sorted(set.intersection(*seen.values())),
                count=sum(map(len,seen.values())),design_eligible=False)
