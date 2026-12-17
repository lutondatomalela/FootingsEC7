"""Private Gate 4A helpers for finite-width beam-shell joints.
No design credit and no production solver integration. All forces are measured,
not residual corrections. A rigid cross section is a kinematic hypothesis.
"""
import numpy as np


def wrench_at_origin(coordinates, vectors, origin):
    p=np.asarray(coordinates,float); v=np.asarray(vectors,float); o=np.asarray(origin,float)
    if p.ndim!=2 or p.shape[1]!=3 or v.shape!=(len(p),6) or o.shape!=(3,) or not len(p) or not all(np.isfinite(a).all() for a in (p,v,o)):
        raise ValueError('Torsor 3D: dados inválidos.')
    return np.r_[v[:,:3].sum(0),(v[:,3:]+np.cross(p-o,v[:,:3])).sum(0)]


def validate_groups(groups, coords):
    """Disjoint stars only: no master/slave chain or duplicate constraints."""
    masters=set(groups); slaves=set();out={}
    for m, ns in groups.items():
        if m not in coords or len(ns)<2 or len(set(ns))!=len(ns):raise ValueError('Grupo MPC incompleto/duplicado.')
        if set(ns)&(masters|slaves) or any(n not in coords for n in ns):raise ValueError('MPC sobreposto, encadeado ou nó inexistente.')
        p=np.asarray([coords[n] for n in ns],float)
        if p.shape!=(len(ns),3) or not np.isfinite(p).all() or len(np.unique(p,axis=0))!=len(p) or np.linalg.norm(np.ptp(p,axis=0))<=1e-8:
            raise ValueError('Grupo MPC sem largura física.')
        slaves.update(ns);out[m]=tuple(ns)
    return out


def line_nodes(coords, edges, origin, tangent, width, tol=1e-8):
    """Verify a fixed physical line is fully covered by existing native edges."""
    o=np.asarray(origin,float);t=np.asarray(tangent,float); w=float(width)
    if o.shape!=(2,) or t.shape!=(2,) or not np.isfinite(np.r_[o,t,w]).all() or w<=0 or abs(np.linalg.norm(t)-1)>tol:raise ValueError('Linha física inválida.')
    n=np.array([-t[1],t[0]]);sel=[]
    for tag,xy in coords.items():
        r=np.asarray(xy,float)-o;s=float(r@t)
        if abs(r@n)<=tol and abs(s)<=w/2+tol:sel.append((s,tag))
    sel.sort(); es={frozenset(e) for e in edges}
    if len(sel)<2 or abs(sel[0][0]+w/2)>tol or abs(sel[-1][0]-w/2)>tol or any(b[0]-a[0]<=tol or frozenset((a[1],b[1])) not in es for a,b in zip(sel,sel[1:])):raise ValueError('Linha física não conforme ou incompleta.')
    return tuple(i for _,i in sel)


def audit_star(ops, master, slaves, beam_ends, *, tolerance=1e-4):
    """Recover actual slave reactions and independent beam end vectors.
    No loads or other elements on the master except the listed beams.
    Returns measured wrench, compatibility and independent residual.
    """
    o=np.asarray(ops.nodeCoord(master),float);p=[ops.nodeCoord(n) for n in slaves]
    r=[ops.nodeReaction(n) for n in slaves]; actual=wrench_at_origin(p,r,o)
    beam=np.zeros(6)
    for tag,end in beam_ends:
        f=np.asarray(ops.eleForce(tag),float)
        if end not in (0,1) or f.shape!=(12,) or int(ops.eleNodes(tag)[end])!=master:raise ValueError('Proveniência da extremidade inválida.')
        beam+=f[6*end:6*(end+1)]
    u=np.asarray(ops.nodeDisp(master),float); compat=0.
    for n,x in zip(slaves,p):
        v=np.asarray(ops.nodeDisp(n),float)
        compat=max(compat,float(np.max(abs(v[:3]-u[:3]-np.cross(u[3:],np.asarray(x)-o)))),float(np.max(abs(v[3:]-u[3:]))))
    residual=actual+beam
    return dict(interface_wrench=actual.tolist(),beam_end_resisting=beam.tolist(),residual=residual.tolist(),compatibility=compat,passed=bool(np.max(abs(residual))<=tolerance and compat<=1e-9),design_eligible=False)


def triangle_weights(points, origin):
    """Strictly interior coplanar embedding; no extrapolation or degenerate support."""
    p=np.asarray(points,float);o=np.asarray(origin,float)
    if p.shape!=(3,2) or o.shape!=(2,) or not np.isfinite(np.r_[p.ravel(),o]).all():raise ValueError('Triângulo de ligação inválido.')
    d=(p[1:]-p[0]).T
    if abs(np.linalg.det(d))<=1e-8 or np.linalg.cond(d)>25:raise ValueError('Triângulo de ligação degenerado.')
    v=np.linalg.solve(d,o-p[0]);w=np.r_[1-v.sum(),v]
    if np.min(w)<=1e-8:raise ValueError('Âncora não é interior ao triângulo de ligação.')
    return w


def plan_embedded(pads,beams,specs):
    """One master per exact physical anchor; all ends at that anchor included.
    Inputs are explicit diagnostic triangles in global coordinates, not inferred
    connection dimensions. Never infer a triangle for a missing beam end.
    """
    from .network_interfaces import boundary
    from shapely.geometry import Polygon
    from collections import defaultdict
    by={p.name:p for p in pads};ends=defaultdict(list)
    for i,b in enumerate(beams):
        if b.internal_rib:raise ValueError('Nervuras não qualificadas nesta ligação.')
        for side,member,x,y in [('A',b.start,b.start_x,b.start_y),('B',b.end,b.end_x,b.end_y)]:
            if not b.start_node:x,y=by[member].x,by[member].y
            ends[(member,round(x,8),round(y,8))].append((i,side))
    groups=[];points=defaultdict(list);seen=set()
    for i,s in enumerate(specs):
        member=s['pad'];o=np.asarray(s['anchor'],float);p=np.asarray(s['triangle'],float);w=triangle_weights(p,o);key=(member,*np.round(o,8));factor=float(s['penalty_factor'])
        if member not in by or key not in ends or key in seen or not np.isfinite(factor) or not 1<=factor<=100:raise ValueError('Ligação experimental sem identidade/penalização explícita.')
        if not Polygon(boundary(by[member])).buffer(1e-8).covers(Polygon(p)):raise ValueError('Triângulo de ligação fora da placa.')
        # Distinct experimental supports cannot overlap in a common pad. Shared
        # beam ends at one anchor always use one connector, not multiple copies.
        for g in groups:
            if g['pad']==member and Polygon(g['triangle']).intersection(Polygon(p)).area>1e-10:raise ValueError('Triângulos de ligação sobrepostos.')
        seen.add(key);points[member].extend(p.tolist());groups.append(dict(pad=member,anchor=o.tolist(),triangle=p.tolist(),weights=w.tolist(),beam_ends=ends[key],master=900000+i,element=850000+i,penalty=float(factor*by[member].Ecm_MPa*1000),penalty_factor=factor,design_eligible=False))
    if not groups:raise ValueError('Plano de ligação vazio.')
    return groups,dict(points)


def resolve_embedded(groups,pads,nodes,junctions):
    """Recover actual native retained nodes; never generate FE connectivity."""
    ix={p.name:k for k,p in enumerate(pads)};out=[];mapping=dict(junctions)
    for g in groups:
        candidates=[n for n in nodes if n.pad==ix[g['pad']]];ret=[]
        for q in g['triangle']:
            found=[n.tag for n in candidates if np.linalg.norm(np.array([n.x,n.y])-q)<=1e-8]
            if len(found)!=1:raise ValueError('Ligação: ponto retido sem nó nativo único.')
            ret.append(found[0])
        for key in g['beam_ends']:
            anchor=[n for n in candidates if n.tag==junctions[key]]
            if len(anchor)!=1 or np.linalg.norm(np.array([anchor[0].x,anchor[0].y])-g['anchor'])>1e-8:raise ValueError('Ligação: âncora de viga alterada.')
            mapping[key]=g['master']
        out.append({**g,'retained':ret})
    return out,mapping


def audit_embedded(ops,groups,tolerance=1e-4):
    """Direct resisting vector of each native connector, independent beam ends."""
    rows=[]
    for g in groups:
        tags=[g['master'],*g['retained']];tag=g['element'];o=[*g['anchor'],0.]
        if list(ops.eleNodes(tag))!=tags:raise ValueError('Conectividade de ligação alterada.')
        f=np.asarray(ops.eleForce(tag),float).reshape(4,6);coords=[ops.nodeCoord(t) for t in tags]
        balance=wrench_at_origin(coords,f,o);transfer=wrench_at_origin(coords[1:],-f[1:],o);beam=np.zeros(6)
        for i,side in g['beam_ends']:
            e=500000+i;j=0 if side=='A' else 1
            if ops.eleNodes(e)[j]!=g['master']:raise ValueError('Ligação sem extremidade rastreada.')
            beam+=np.asarray(ops.eleResponse(e,'globalForce'))[6*j:6*(j+1)]
        u=np.asarray(ops.nodeDisp(g['master']));v=np.asarray([ops.nodeDisp(t)[:3] for t in g['retained']]);p=np.asarray(g['triangle'])-g['anchor'];c=np.linalg.solve(np.c_[np.ones(3),p],v);expected=np.r_[c[0],c[2,2],-c[1,2],(c[1,1]-c[2,0])/2]
        residual=transfer+beam
        passed=bool(max(np.max(abs(balance)),np.max(abs(residual)),np.max(abs(f[0]+beam)))<=tolerance)
        rows.append({**g,'master_wrench':f[0].tolist(),'retained_applied':(-f[1:]).tolist(),'transfer':transfer.tolist(),'beam_end_resisting':beam.tolist(),'balance':balance.tolist(),'residual':residual.tolist(),'master_gap':(u-expected).tolist(),'master_response':u.tolist(),'passed':passed})
    return rows


def require_cut_outside_supports(groups,pad,origin,normal):
    """Point-equivalent beam wrench valid for complementary domains only if
    every actual diagnostic support is wholly on one side of the physical cut.
    Interior/tangential crossings are blocked, not repartitioned arbitrarily.
    """
    o=np.asarray(origin,float);n=np.asarray(normal,float)
    if o.shape!=(2,) or n.shape!=(2,) or not np.isfinite(np.r_[o,n]).all() or abs(np.linalg.norm(n)-1)>1e-8:raise ValueError('Plano de corte inválido.')
    for g in groups:
        if g['pad']!=pad:continue
        p=np.asarray(g['triangle'],float);triangle_weights(p,g['anchor']);d=(p-o)@n
        if min(d)<=1e-8 and max(d)>=-1e-8:raise ValueError('Corte atravessa/toca suporte de ligação experimental; região D não qualificada.')
