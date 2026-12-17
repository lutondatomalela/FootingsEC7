"""R03C top-reference reaction adapter and consistent point/line load transfer.
The legacy input signs are explicit; no inference of combination classes.
A point action may represent a wall end, not necessarily a physical column.
"""
from dataclasses import dataclass
import numpy as np
from shapely.geometry import LineString


@dataclass(frozen=True)
class Source:
    owner: str
    identifier: str
    start: tuple
    end: tuple | None
    actions: np.ndarray  # shape (cases,6), RH global, kN/kNm, at the common top


def catalogue_sources(entries,pads,reaction_rows,cases,*,action_reference_policy):
    if action_reference_policy!='footing_top':raise ValueError('Explicit footing-top action reference required')
    cases=list(cases)
    if not cases or len(set(cases))!=len(cases):raise ValueError('Invalid case catalogue')
    rows={}
    for r in reaction_rows:
        if not r['active']:continue
        key=(r['node'],r['case'])
        if key in rows:raise ValueError('Duplicate active reaction')
        rows[key]=r
    out=[];seen=set();line_segments={}
    def append(n,identifier,a,b,v,kind):
        v=np.asarray(v,float);a=np.asarray(a,float);b=None if b is None else np.asarray(b,float)
        if v.shape!=(len(cases),6) or a.shape!=(2,) or (b is not None and b.shape!=(2,)) or not np.isfinite(np.r_[v.ravel(),a,[] if b is None else b]).all():raise ValueError('Invalid action source')
        if kind=='point':
            if identifier in seen:raise ValueError('Duplicate point action source')
            seen.add(identifier)
        else:
            # Tributary line-load IDs may cover consecutive half-segments.
            # Preserve the physical lengths, reject repeated/overlapping spans.
            line=LineString([a,b]);previous=line_segments.setdefault(identifier,[])
            if any(owner!=n or line.equals(old) or line.intersection(old).length>1e-8 for owner,old in previous):raise ValueError('Duplicated or ambiguous line action span')
            previous.append((n,line))
        out.append(Source(n,identifier,tuple(a),None if b is None else tuple(b),v))
    for n,e in entries.items():
        m=pads[n];t=np.deg2rad(m['angle_deg']);R=np.array([[np.cos(t),np.sin(t)],[-np.sin(t),np.cos(t)]]);center=np.array([m['x'],m['y']])
        def point(node,pt):
            v=[]
            for c in cases:
                r=rows[node,c];v.append([-r['FX'],-r['FY'],-r['FZ'],r['MX'],-r['MY'],-r['MZ']])
            append(n,node,pt,None,v,'point')
        if e['kind']=='isolated':
            if len(e['nodes'])!=1:raise ValueError('Isolated source must have exactly one node')
            g=e['geometry'];point(e['nodes'][0],center+np.array([g['column_offset_x'],g['column_offset_y']])@R)
        elif e['kind']=='combined':
            for a in e['extended']['supports']:point(a['node'],center+np.array([a['x'],a['y']])@R)
        elif e['kind'] in ('strip','core'):
            x=e['extended']
            if not x['core_line_cases'] or not x['walls']:raise ValueError('Explicit distributed wall actions required')
            for w in x['walls']:
                a,b=np.array([[w['x1'],w['y1']],[w['x2'],w['y2']]])@R+center;L=np.linalg.norm(b-a)
                records=x['core_line_cases'][w['source_id']];z={r['case']:r for r in records}
                if len(z)!=len(records) or set(z)!=set(cases) or L<=1e-10:raise ValueError('Incomplete line action cases')
                v=np.array([[z[c]['Hx_per_m'],z[c]['Hy_per_m'],-z[c]['N_per_m'],-z[c]['Mx_per_m'],z[c]['My_per_m'],z[c]['Mz_per_m']] for c in cases])*L
                append(n,w['source_id'],a,b,v,'line')
            for a in e.get('confirmed_point_supports',[]):
                if not a['confirmed_independent']:raise ValueError('Point action provenance unconfirmed')
                point(a['node'],a['xyz'][:2])
        else:raise ValueError('Unsupported physical action catalogue type')
    return out


def distribute(transfer,sources,ncases):
    """Return nodal loads and per-source equilibrium evidence at mesh origin."""
    F=np.zeros((ncases,transfer.N,6));evidence=[]
    for source in sources:
        v=np.asarray(source.actions,float)
        if v.shape!=(ncases,6) or not np.isfinite(v).all():raise ValueError('Invalid source cases')
        I,W=transfer.weights(source.start,source.end);pt=np.asarray(source.start,float)
        if source.end is not None:pt=(pt+source.end)/2
        local=pt-transfer.mesh.origin
        expected=v.copy();expected[:,3:]+=np.cross(np.r_[local,0.],v[:,:3])
        weighted=v[:,None,:]*W[None,:,None];actual=weighted.sum(1);actual[:,3:]+=np.cross(np.c_[transfer.xy[I],np.zeros(len(I))],weighted[:,:,:3]).sum(1)
        err=float(np.max(abs(actual-expected)))
        if err>max(1e-7,1e-8*np.max(abs(expected))):raise ValueError('Action wrench not conserved')
        F[:,I,:]+=weighted;evidence.append(dict(owner=source.owner,identifier=source.identifier,max_wrench_error=err))
    return F,evidence
