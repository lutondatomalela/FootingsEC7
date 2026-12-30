"""Integrated R03C elastic analysis; no regulatory resistance approval.
Explicit variant classes, permanent-load factors, mesh and soil/fill assumptions.
Loads are existing combined reactions at the common top (kN/kNm, m, rad).
One independent component per call. OpenSeesPy is process-global: no threads.
"""
from dataclasses import dataclass
import numpy as np
import shapely as s
from .r03c_registry import read_registry
from .r03c_geometry import mesh_component, Transfer
from .r03c_actions import catalogue_sources, distribute
from .r03c_assembly import assemble
from .r03c_contact import quadrature, ContactSystem

CLASSES = ('ELU', 'ELS_C', 'ELS_F', 'ELS_QP')


@dataclass(frozen=True)
class Variant:
    case: str
    kind: str
    tag: str
    factor: float


def validate_variants(variants, cases):
    variants = tuple(variants)
    if not cases or len(set(cases)) != len(cases) or not variants:
        raise ValueError('Empty or duplicate case catalogue')
    if (any(v.case not in cases or v.kind not in CLASSES or not isinstance(v.tag,str)
            or not v.tag.strip() or isinstance(v.factor,bool) or not np.isfinite(v.factor)
            or v.factor < 0 for v in variants)
            or {v.case for v in variants} != set(cases)
            or len({(v.case,v.kind,v.tag) for v in variants}) != len(variants)):
        raise ValueError('Invalid or incomplete explicit variant catalogue')
    if any(len({v.kind for v in variants if v.case==c})!=1 for c in cases):
        raise ValueError('Conflicting classes for source case')
    return variants


def wrench(load, xy):
    return np.r_[load[:,:3].sum(0),load[:,3:].sum(0)+np.cross(np.c_[xy,np.zeros(len(xy))],load[:,:3]).sum(0)]


def reference_fill(h, *, unit_weight, depth, thickness_cap):
    """Explicit capped-thickness backfill law used in the reference.
    Caller must justify its geometry: it is not a general soil-cover model.
    """
    if not np.isfinite([unit_weight,depth,thickness_cap]).all() or min(unit_weight,depth,thickness_cap)<0 or thickness_cap>depth:
        raise ValueError('Invalid reference fill assumptions')
    return unit_weight*(depth-np.where(h>thickness_cap,thickness_cap,h))


def _boundary_samples(transfer,polygon):
    """Barycentric weights for clipped T3 vertices not covered by the nodal scan."""
    ids=transfer.tree.query(polygon.boundary,predicate='intersects')
    ids=ids[~s.covers(polygon,transfer.cells[ids])]
    cuts=s.intersection(transfer.cells[ids],polygon)
    keep=s.area(cuts)>1e-12
    xy,owners=s.get_coordinates(cuts[keep],return_index=True)
    elements=ids[keep][owners]
    local=xy-transfer.tri[elements,0]
    uv=np.einsum('ijk,ik->ij',transfer.inv[elements],local)
    weights=np.column_stack((1-uv.sum(axis=1),uv))
    if not np.isfinite(weights).all() or np.any(weights < -1e-6) or np.any(weights > 1+1e-6):
        raise ValueError('Invalid clipped triangle coordinates')
    weights=np.clip(weights,0.,1.)
    weights/=weights.sum(axis=1,keepdims=True)
    return transfer.fs[elements],weights


def _max_compression(vertical,node_mask,samples):
    nodes,weights=samples
    low=vertical[node_mask].min(initial=0.)
    if len(nodes):
        low=min(low,np.einsum('ij,ij->i',vertical[nodes],weights).min())
    return float(max(0.,-low))


def _mesh_diagnostic(mesh):
    """Report quality on failure only. Never change the supplied discretization."""
    tri=mesh.xy[mesh.faces]
    edges=np.linalg.norm(tri-np.roll(tri,1,axis=1),axis=2)
    longest=edges.max(axis=1)
    altitude=2*mesh.area/longest
    i=int(np.argmin(altitude))
    x,y=tri[i].mean(axis=0)+mesh.origin
    return (f'Malha com {len(tri)} triângulos. Altura mínima {1000*altitude[i]:.6g} mm '
            f'no triângulo {i+1} (centro global X={x:.4f} m, Y={y:.4f} m). '
            f'Razão máxima entre lado maior e altura {np.max(longest/altitude):.6g}.')


def analyze_component(project, names, cases, variants, *, step, soil_kt, soil_mu,
                      concrete_weight, fill_pressure, refinement=None,
                      grid_shift=(0.,0.), single_divisions=12,
                      standalone_properties=None, progress=None, recovery_cases=None, beam_stiffness=None):
    """Rebuild, assemble and solve every variant; abort on any failed state.
    fill_pressure(mesh) returns one kPa value per triangle (mandatory).
    Identical (source case, permanent factor) trajectories are solved once.
    Returned beam end forces are signed local 12-component end actions,
    not beam design checks. Pressure is positive in compression.
    recovery_cases: optional variant indices for nodal force audit; if supplied,
    recover elastic shell resultants for all variants using fresh displacements.
    """
    cases=list(cases); variants=validate_variants(variants,cases)
    plan=read_registry(project,standalone_properties=standalone_properties)
    names=list(names)
    if names not in plan.components:
        raise ValueError('Select a complete component in registry order')
    props={(plan.pads[n]['Ecm_MPa'],plan.pads[n]['nu'],plan.pads[n]['ks_kN_m3']) for n in names}
    if len(props)!=1:raise ValueError('Mixed material or soil stiffness not implemented')
    E,nu,kz=next(iter(props))
    mesh=mesh_component(plan.pads,plan.plate_groups,names,step=step,refinement=refinement,grid_shift=grid_shift,single_divisions=single_divisions)
    T=Transfer(mesh)
    sources=catalogue_sources({n:plan.entries[n] for n in names},plan.pads,project['reaction_table']['rows'],cases,action_reference_policy=project['action_reference_policy'])
    F,action_evidence=distribute(T,sources,len(cases))
    # Explicit study-only input. Never apply modifiers from an imported file.
    modifiers = {} if beam_stiffness is None else beam_stiffness
    if not isinstance(modifiers, dict) or set(modifiers) - {b['name'] for b in plan.beams}:
        raise ValueError('Unknown beam for stiffness study')
    for values in modifiers.values():
        if not isinstance(values, dict) or set(values) - {'iy_ratio', 'j_ratio', 'iy_segments'}:
            raise ValueError('Invalid stiffness keys')
        ratios = values.get('iy_segments', ())
        if 'iy_segments' in values and ('iy_ratio' in values or
                not isinstance(ratios, (tuple,list)) or not 1 <= len(ratios) <= 40):
            raise ValueError('Invalid segment profile')
        factors = [v for k,v in values.items() if k != 'iy_segments'] + list(ratios)
        if any(type(x) not in (int, float) or not 0 < x <= 1 for x in factors):
            raise ValueError('Invalid beam stiffness ratio')
    beams=[]
    for b in plan.beams:
        if b['start'] in names:
            if b['end'] not in names:raise ValueError('Incomplete beam component')
            z=T.beam(b['start'],b['end'],b['axis_xy'],b=b['b'],h=b['h']);z['name']=b['name']
            z.update(modifiers.get(b['name'], {}))
            beams.append(z)
    fill=np.asarray(fill_pressure(mesh),float)
    S,dead,beam_models=assemble(mesh.xy,mesh.faces,mesh.area,mesh.thickness,beams,E=E*1000,nu=nu,unit_weight=concrete_weight,fill_pressure=fill)
    A,G,points=quadrature(mesh.xy,mesh.faces,mesh.area,mesh.thickness)
    solver=ContactSystem(S,A,G,points,kz=kz,kt=soil_kt,mu=soil_mu)
    masks={n:s.intersects_xy(mesh.polygons[n].buffer(1e-8),*points[:,:2].T) for n in names}
    maskv={n:s.intersects_xy(mesh.polygons[n].buffer(1e-7),*mesh.xy.T) for n in names}
    boundary={n:_boundary_samples(T,mesh.polygons[n]) for n in names}
    ownership=np.full(len(A),-1,int)
    for i,n in enumerate(names):ownership[(ownership<0)&masks[n]]=i
    if np.any(ownership<0):raise ValueError('Unassigned soil quadrature point')
    cached={}; results=[]; U=[]; index={c:i for i,c in enumerate(cases)}
    for i,v in enumerate(variants):
        key=(v.case,v.factor)
        if key not in cached:
            f=F[index[v.case]]+v.factor*dead
            try:r=solver.solve(f.ravel(),wrench(f,mesh.xy))
            except (RuntimeError,ValueError) as exc:
                detail=f'Component analysis failed at {v.case}/{v.tag}: {exc}'
                if isinstance(exc,RuntimeError):
                    detail+=f'. Grupo {", ".join(names)}. {_mesh_diagnostic(mesh)}'
                raise RuntimeError(detail) from exc
            u=r['u'];x,y,w,z,t,_=solver.contact(u);p=r['pressure'];vertical=u.reshape(-1,6)[:,2]
            pads={}
            for k,n in enumerate(names):
                mask,mv=masks[n],maskv[n];own=ownership==k
                compression=_max_compression(vertical,mv,boundary[n])
                pads[n]=dict(qmax_kPa=float(max(p[mask].max(),kz*compression)),qmax_gauss_kPa=float(p[mask].max()),settle_mm=1000*compression,contact_pct=float(100*A[mask&(w<0)].sum()/A[mask].sum()),reaction_partition_kN=float(p[own]@A[own]),slip_pct=float(100*A[mask&(t<1-1e-8)&(w<0)].sum()/A[mask].sum()))
            end={b['name']:((K@(M@u)-v.factor*fd).reshape(4,3)@Q.T).ravel().tolist() for b,(M,K,fd,Q) in zip(beams,beam_models)}
            cached[key]=(u,dict(pads=pads,beams=end,applied_wrench=wrench(f,mesh.xy).tolist(),equilibrium_error=r['equilibrium_error'],residual=r['residual'],relaxed=r['relaxed']))
        u,row=cached[key]; U.append(u);results.append(dict(case=v.case,kind=v.kind,tag=v.tag,factor=v.factor,**row))
        if progress is not None:progress(i+1,len(variants))
    out=dict(mesh=mesh,variants=results,u=np.stack(U),sources=action_evidence,unique_solves=len(cached),cases=cases,design_eligible=False,beam_geometry=beams,source_actions=sources,dead_kpa=concrete_weight*mesh.thickness+fill,contact_parameters=dict(kz=kz,kt=soil_kt,mu=soil_mu),concrete_weight=concrete_weight)
    if recovery_cases is not None:
        from .r03c_recovery import recover
        inds=tuple(recovery_cases)
        if not inds or any(type(i)!=int or not 0<=i<len(variants) for i in inds) or len(set(inds))!=len(inds):
            raise ValueError('Invalid native force audit indices')
        stress,forces=recover(mesh.xy+mesh.origin,mesh.faces,mesh.thickness,out['u'].reshape(len(variants),len(mesh.xy),6),E=E*1000,nu=nu,force_cases=inds)
        audit=[]
        for i,k in enumerate(inds):
            v=variants[k];u=out['u'][k];ff=forces[i].copy()
            ff[:,:,3]+=mesh.thickness[:,None]/2*ff[:,:,1]
            ff[:,:,4]-=mesh.thickness[:,None]/2*ff[:,:,0]
            nodal=np.zeros_like(dead);np.add.at(nodal,mesh.faces.ravel(),ff.reshape(-1,6))
            elastic=nodal.ravel()
            for M,K,fd,Q in beam_models:elastic=elastic+M.T@(K@(M@u))
            x,y,w,z,t,_=solver.contact(u)
            contact=sum(g.T@(A*q) for g,q in zip(G,[solver.kt*x*t,solver.kt*y*t,z]))
            load=(F[index[v.case]]+v.factor*dead).ravel()
            err=float(np.max(abs(elastic+contact-load)))
            stiffness_error=float(np.max(abs(elastic-S@u)))
            tol=max(1e-5,1e-7*np.linalg.norm(load))
            if err>tol or stiffness_error>tol:raise RuntimeError(f'Native recovery equilibrium rejected: {v.case}/{v.tag}')
            audit.append(dict(index=k,max_dof_residual=err,max_stiffness_error=stiffness_error,tolerance=float(tol)))
        out.update(stress=stress,force_audit=audit)
    return out
