"""One-sided native interface wrench on an actually conforming cut.

No stress extrapolation or residual redistribution. Sum native resisting
forces at common nodes from only the elements of the selected half-domain.
Subtract the independently attributed external actions at those nodes.
Contact/area loads at common nodes are attributed by the actual element
tributary shares; line/point loads by archived element identity. A physical
point/line coincident with the cut must be blocked by PlateField.cut before
calling this diagnostic. Never use as EC2 resistance or a production result.
"""
from collections import Counter
import numpy as np
from .native_weak_flux import NativeBandField,wrenches
from .nodal_cut_reference import NodalCaseIndex

POLICY='NATIVE_CONFORMING_INTERFACE_WRENCH_1'
EPS=1e-8

def interface_wrenches(rows,case,pad,origin,normal,*,physical_cut,diagnostic_embedded=False):
    return _interface_wrenches(rows,case,pad,origin,normal,physical_cut=physical_cut,diagnostic_embedded=diagnostic_embedded,region_d=False)


def diagnostic_region_d_wrenches(rows,case,pad,origin,normal,*,hybrid_cut):
    """Explicit diagnostic only; actual nodal connector forces on each side.

    This is not a continuous connection traction nor an EC2 region D check.
    No connector load coincident with the cut may be apportioned.
    """
    if hybrid_cut.get('status')!='REGIÃO D — REFERÊNCIA HÍBRIDA DIAGNÓSTICA' or hybrid_cut.get('design_eligible') is not False or hybrid_cut.get('region_d_diagnostic') is not True:
        raise ValueError('Region D requires explicit hybrid reference.')
    return _interface_wrenches(rows,case,pad,origin,normal,physical_cut=hybrid_cut,diagnostic_embedded=True,region_d=True)


def _interface_wrenches(rows,case,pad,origin,normal,*,physical_cut,diagnostic_embedded,region_d):
    if physical_cut.get('status')!=('REGIÃO D — REFERÊNCIA HÍBRIDA DIAGNÓSTICA' if region_d else 'RESULTANTE — POR VERIFICAR') or 'sides' not in physical_cut:raise ValueError('Physical cut not evaluable (including coincident physical actions).')
    o=np.asarray(origin,float);n=np.asarray(normal,float)
    if o.shape!=(2,) or n.shape!=(2,) or not np.isfinite(np.r_[o,n]).all() or abs(np.linalg.norm(n)-1)>EPS:raise ValueError('Invalid cut.')
    # Independent validation of real element vectors and rigid-body equilibrium.
    field=NativeBandField(rows);nodes=field.nodes;ids=list(nodes);xy=np.asarray([nodes[t] for t in ids]);ix={t:i for i,t in enumerate(ids)};d=(xy-o)@n
    half_nodes=[set(),set()];shares=np.zeros((2,len(ids)));native=np.zeros((2,len(ids),6));owner={};element_nodes={};half_edges=[Counter(),Counter()]
    for r in rows:
        tag=r['element'];jj=np.array([ix[t] for t in r['node_tags']]);dist=d[jj];x=xy[jj]
        if dist.min()<-EPS and dist.max()>EPS:raise ValueError('Cut crosses an element interior.')
        if max(abs(dist))<=EPS:raise ValueError('Degenerate element on cut.')
        side=int(dist.max()>EPS);owner[tag]=side;element_nodes[tag]=set(jj.tolist());half_nodes[side].update(jj.tolist())
        half_edges[side].update(tuple(sorted((a,b))) for a,b in zip(jj,np.roll(jj,-1)))
        if len(jj)==4 and np.linalg.norm(x[2]-x[1]-x[3]+x[0])>EPS:raise ValueError('Non-affine Q4 tributary shares unsupported.')
        xx=x-x[0];area=float(abs(np.sum(xx[:,0]*np.roll(xx[:,1],-1)-xx[:,1]*np.roll(xx[:,0],-1)))/2)
        if area<=0:raise ValueError('Nonpositive tributary area.')
        shares[side,jj]+=area/len(jj);native[side,jj]+=np.asarray(r['global_nodal_forces'],float)
    common=np.array(sorted(half_nodes[0]&half_nodes[1]),int)
    if len(common)<2 or np.any(abs(d[common])>EPS) or not half_nodes[0] or not half_nodes[1]:raise ValueError('No shared conforming interface.')
    shared_edges=set(half_edges[0])&set(half_edges[1]);edge_nodes={j for e in shared_edges for j in e};length=sum(np.linalg.norm(xy[a]-xy[b]) for a,b in shared_edges)
    width=float(physical_cut.get('width_m',0.))
    if edge_nodes!=set(common) or not np.isfinite(width) or width<=0 or abs(length-width)>max(1e-7,1e-8*width) or any(half_edges[s][e]!=1 for s in (0,1) for e in shared_edges):raise ValueError('Native shared edges do not cover the physical cut.')
    # Use archived loads and real measured reactions, not a reconstruction
    # of nodal forces from an equilibrium correction.
    index=NodalCaseIndex(case,diagnostic_embedded=diagnostic_embedded)
    if region_d and not any(g['pad']==pad for g in index.embedded):raise ValueError('Region D without measured connector.')
    if index.embedded and not region_d:
        from .native_joint_wrench import require_cut_outside_supports
        require_cut_outside_supports(index.embedded,pad,o,n)
    point={p['node']:p for p in index.points[pad]}
    if set(point)!=set(ids) or not index.horizontal:raise ValueError('Contact identity / 6D unavailable.')
    ap=np.array([point[t]['area_m2'] for t in ids]);total_area=shares.sum(axis=0)
    if not np.allclose(total_area,ap,rtol=1e-7,atol=1e-9) or np.any(ap<=0):raise ValueError('Native tributary shares do not recover archived areas.')
    ratios=shares/ap;ground=np.array([[point[t]['soil_Rx_kN'],point[t]['soil_Ry_kN'],point[t]['soil_R_kN'],0.,0.,0.] for t in ids]);external=ratios[:,:,None]*ground[None,:,:]
    for r in index.loads[pad]:
        i=ix[r['node']];v=np.array([r['Hx_kN'],r['Hy_kN'],-r['N_kN'],-r['Mx_kNm'],r['My_kNm'],r['Mz_kNm']]);shape=r['shape']
        if shape=='area':external[:,i]+=ratios[:,i,None]*v
        elif shape in ('point','line'):
            tag=r['shell_tag']
            if tag not in owner or i not in element_nodes[tag]:raise ValueError('Archived element identity missing for point/line load.')
            external[owner[tag],i]+=v
        else:raise ValueError('Unknown load shape.')
    for pos,v in index.beams[pad]:
        if pos is None:raise ValueError('Internal rib unsupported.')
        match=np.flatnonzero(np.max(abs(xy-pos),axis=1)<=EPS)
        if len(match)!=1:raise ValueError('Beam node not uniquely found.')
        i=int(match[0]);sides=[s for s in (0,1) if i in half_nodes[s]]
        if len(sides)!=1:raise ValueError('Beam end on interface; no arbitrary partition.')
        external[sides[0],i]+=v
    independent=index.field(pad,o)
    # Direct global conservation per node using original contact archive order.
    archive_order={p['node']:i for i,p in enumerate(index.points[pad])};external0=independent.total[[archive_order[t] for t in ids]]
    if not np.allclose(external.sum(axis=0),external0,rtol=1e-8,atol=1e-7):raise ValueError('Allocated actions fail nodal conservation.')
    result=[]
    for s,sign in enumerate((-1,1)):
        resist=wrenches(xy[common],native[s,common],o).sum(axis=0);allocated=wrenches(xy[common],external[s,common],o).sum(axis=0);transfer=allocated-resist
        ext=wrenches(xy,external[s],o).sum(axis=0);phys=np.array(next(v['wrench_global'] for v in physical_cut['sides'] if v['side']==sign))
        err=transfer-phys;lim=np.maximum(.01,.05*np.maximum(abs(transfer),abs(phys)));res=transfer-ext;numtol=np.maximum(1e-5,1e-7*abs(wrenches(xy,external[s],o)).sum(axis=0))
        result.append(dict(side=sign,transfer=transfer.tolist(),native_interface_resisting=resist.tolist(),allocated_interface_actions=allocated.tolist(),external_allocated=ext.tolist(),physical_external=phys.tolist(),discrete_residual=res.tolist(),discrete_equilibrium=bool(np.all(abs(res)<=numtol)),physical_residual=err.tolist(),physical_equilibrium=bool(np.all(abs(err)<=lim)),within=(abs(err)<=lim).tolist()))
    if region_d:
        for side in result:
            side['hybrid_external']=side.pop('physical_external');side['hybrid_residual']=side.pop('physical_residual');side['hybrid_equilibrium']=side.pop('physical_equilibrium')
    return dict(policy='NATIVE_REGION_D_HYBRID_DIAGNOSTIC_1' if region_d else POLICY,region_d_diagnostic=region_d,shared_node_count=len(common),shared_edge_count=len(shared_edges),shared_edge_length_m=float(length),sides=result,design_eligible=False)
