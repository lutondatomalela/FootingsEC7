"""Experimental mixed-thickness monolithic network with physical bottom contact.
All structural cells must be supplied by native OpenSees geometry. Explicit
common-bottom or explicit common-top alignment. No inference of load elevations or
load reference; all nodal actions are referred to z=0 and transported to
midsurface masters. Each physical base node and any thin midsurface node
is directly constrained to its master (no chained MP constraints).
"""
from collections import defaultdict
from time import perf_counter
import numpy as np
from .foundation_network import NetworkError
from .opensees_runtime import OPENSEES_LOCK,load_opensees
from .network_continuous_solver import wrench


def base_kinematics(xy,faces,thickness):
    xy=np.asarray(xy,float);th=np.asarray(thickness,float)
    if xy.ndim!=2 or xy.shape[1]!=2 or not np.isfinite(xy).all() or len(faces)!=len(th) or not np.isfinite(th).all() or min(th)<=0:raise NetworkError('Base contact: invalid geometry/thickness.')
    N=len(xy);groups=defaultdict(set)
    for f,h in zip(faces,th):
        if len(set(f))!=3 or any(k<0 or k>=N for k in f):raise NetworkError('Base contact: T3 cells required.')
        for k in f:groups[k].add(float(h))
    if set(groups)!=set(range(N)):raise NetworkError('Base contact: unused structural nodes.')
    coords={i+1:np.r_[q,max(groups[i])/2] for i,q in enumerate(xy)};masters={i+1:i+1 for i in range(N)};surface={(i,max(groups[i])):i+1 for i in range(N)};pairs={};base={}
    for i in range(N):
        for h in sorted(groups[i]):
            if (i,h) not in surface:
                tag=len(coords)+1;coords[tag]=np.r_[xy[i],h/2];surface[(i,h)]=tag;pairs[tag]=i+1;masters[tag]=i+1
        tag=len(coords)+1;coords[tag]=np.r_[xy[i],0.];base[i]=tag;pairs[tag]=i+1;masters[tag]=i+1
    if set(pairs)&set(pairs.values()):raise NetworkError('Base contact: chained constraints.')
    return coords,masters,pairs,base,[tuple(surface[(k,float(h))] for k in f) for f,h in zip(faces,th)]


def top_kinematics(xy,faces,thickness,contacts):
    """z positive upwards, common top at zero; base is at -h of each cell.
    Only create base nodes used by a quadrature point. Every slave has a
    direct offset to one master, also at thickness transitions.
    """
    coords,masters,pairs,_,conn=base_kinematics(xy,faces,thickness)
    # Rebuild tags, omitting unused bottom nodes, without changing T3 cells.
    N=len(xy);used=set(v for f in conn for v in f);oldnew={old:i+1 for i,old in enumerate(sorted(used))}
    assert all(oldnew[i]==i for i in range(1,N+1))
    new={oldnew[i]:np.r_[coords[i][:2],-coords[i][2]] for i in sorted(used)}
    m={oldnew[i]:masters[i] for i in used};p={oldnew[i]:pairs[i] for i in used if i in pairs}
    conn=[tuple(oldnew[v] for v in f) for f in conn];base={}
    active=sorted({int(i) for _,i,_,_,_ in contacts})
    for i in active:
        h=float(thickness[i])
        for v in faces[i]:
            if (v,h) not in base:
                tag=len(new)+1;new[tag]=np.r_[xy[v],-h];base[v,h]=tag;p[tag]=int(v)+1;m[tag]=int(v)+1
    assert not set(p)&set(p.values())
    b={i:tuple(base[v,float(thickness[i])] for v in faces[i]) for i in active}
    return new,m,p,b,conn


def to_master(force,origin,master):
    f=np.array(force,float,copy=True);f[3:]+=np.cross(np.asarray(origin)-np.asarray(master),f[:3]);return f


def _native_residual(ops, coords, masters, n):
    """After ops.reactions(), project the native unbalanced forces to retained DOFs.

    Transformation constraints do not condense the reported slave reactions.
    Add the rigid offset moments once. OpenSees has already included shell,
    embedding and external loads in each nodal reaction.
    """
    tags = list(coords)
    r = np.asarray([ops.nodeReaction(t) for t in tags], dtype=float)
    if r.shape != (len(tags), 6) or not np.isfinite(r).all():
        raise NetworkError("Base contact: invalid OpenSees structural reactions.")
    retained = [masters[t] for t in tags]
    arms = np.asarray([coords[t] - coords[m] for t, m in zip(tags, retained)])
    r[:, 3:] += np.cross(arms, r[:, :3])
    residual = np.zeros((n, 6))
    np.add.at(residual, np.asarray(retained) - 1, r)
    return residual


def _confirm_contact_state(ops, pattern, contacts, force_tol):
    """Two predetermined static solves at the same final load, never a retry.

    Contact3D may change the reported ground forces after the final commit.
    Record the initial state change and require repeatability on the final
    two commits. The full physical audit still runs on the returned state.
    """
    def snapshot():
        factor = float(ops.getLoadFactor(pattern))
        if not np.isfinite(factor) or abs(factor - 1.) > 1e-10:
            raise NetworkError("Contact3D: fator de carga final inválido.")
        ops.reactions()
        force = np.asarray([ops.nodeReaction(g) for _, g, _, _ in contacts], float)
        disp = np.asarray([ops.nodeDisp(a) for a, _, _, _ in contacts], float)
        if (force.shape != (len(contacts), 3) or disp.shape != force.shape
                or not len(contacts) or not np.isfinite(force).all() or not np.isfinite(disp).all()):
            raise NetworkError("Contact3D: estado de contacto inválido.")
        return force, disp

    force, disp = snapshot()
    ops.integrator('LoadControl', 0.)
    changes = []
    for _ in range(2):
        if ops.analyze(1) != 0:
            raise NetworkError("Contact3D: falha a carga constante.")
        new_force, new_disp = snapshot()
        changes.append(dict(iterations=int(ops.testIter()),
                            reaction_change_kN=float(np.max(abs(new_force - force))),
                            displacement_change_m=float(np.max(abs(new_disp - disp)))))
        force, disp = new_force, new_disp
    if changes[-1]['reaction_change_kN'] > force_tol or changes[-1]['displacement_change_m'] > 1e-8:
        raise NetworkError(f"Contact3D: estado final instável a carga constante {changes[-1]}.")
    return changes


def solve_base_contact(xy,faces,thickness,contacts,pads,A,friction_contact,*,steps=40,penalty_factor=1.,alignment="common_bottom",backend="UmfPack",profile=False,ground_mode="shared_fixed",contact_method="ASDimplex"):
    return solve_base_contact_batch(xy,faces,thickness,contacts,pads,[(A,steps)],friction_contact,penalty_factor=penalty_factor,alignment=alignment,backend=backend,profile=profile,ground_mode=ground_mode,contact_method=contact_method)[0]


def solve_base_contact_batch(xy,faces,thickness,contacts,pads,cases,friction_contact,*,penalty_factor=1.,alignment="common_bottom",backend="UmfPack",profile=False,on_result=None,ground_mode="shared_fixed",contact_method="ASDimplex"):
    """Independent cases, with domain reuse only for ASDimplex. Each case must pass the same
    equilibrium and constitutive-law checks as a fresh domain. No superposition.
    Failure aborts; no reuse of a rejected contact state.
    """
    if not cases or not .1<=penalty_factor<=10 or any(type(steps) is not int or not 1<=steps<=100 for _,steps in cases):raise NetworkError('Base contact: invalid numerical controls.')
    if contact_method not in ("ASDimplex", "Contact3D"):
        raise NetworkError("Contacto nativo inválido.")
    options = dict(penalty_factor=penalty_factor, alignment=alignment, backend=backend,
                   profile=profile, ground_mode=ground_mode, contact_method=contact_method)
    args = (xy, faces, thickness, contacts, pads, friction_contact)
    if contact_method == "ASDimplex":
        return _solve_domain(*args, cases=cases, on_result=on_result, **options)
    # Do not assume that Contact3D resets frictional history like ASDimplex.
    # Solve each load path in its own domain without retry or fallback.
    results = []
    for index, case in enumerate(cases):
        result, = _solve_domain(*args, cases=[case], on_result=None, **options)
        if on_result is None:
            results.append(result)
        else:
            on_result(index, result)
            del result
    return results


def _solve_domain(xy,faces,thickness,contacts,pads,friction_contact,*,cases,on_result,
                  penalty_factor,alignment,backend,profile,ground_mode,contact_method):
    from .network_opensees3d import _install_friction_contact
    xy=np.asarray(xy,float);N=len(xy)
    if alignment=="common_bottom":
        coords,masters,pairs,base,conn=base_kinematics(xy,faces,thickness);base_conn={i:tuple(base[v] for v in f) for i,f in enumerate(faces)}
    elif alignment=="common_top":coords,masters,pairs,base_conn,conn=top_kinematics(xy,faces,thickness,contacts)
    else:raise NetworkError('Base contact: explicit alignment required.')
    if backend not in ('UmfPack','PythonSparseSchur'):raise NetworkError('Unsupported native solver backend')
    if ground_mode not in ('individual_fix','shared_fixed'):raise NetworkError('Unsupported ground restraint mode')
    friction_contact.validate();interfaces=[friction_contact.for_pad(p.name) for p in pads];props={(p.Ecm_MPa,p.nu) for p in pads}
    if len(props)!=1:raise NetworkError('Base contact: mixed elastic materials not implemented.')
    E,nu=props.pop();results=[]
    ops=load_opensees();start=perf_counter();timings={};ct=[]
    with OPENSEES_LOCK:
        try:
            ops.wipe();ops.model('basic','-ndm',3,'-ndf',6)
            for i,q in coords.items():ops.node(i,*q)
            for slave,master in pairs.items():ops.rigidLink('beam',master,slave)
            hs={float(h):i+1 for i,h in enumerate(sorted(set(thickness)))}
            for h,i in hs.items():ops.section('ElasticMembranePlateSection',i,E*1000,nu,h,0.)
            for i,(f,h) in enumerate(zip(conn,thickness),1):ops.element('ASDShellT3',i,*f,hs[float(h)])
            timings['shell_s']=perf_counter()-start;start=perf_counter();ops.model('basic','-ndm',3,'-ndf',3);nn=len(coords);ne=len(faces)
            ground_master=nn+2*len(contacts)+1
            if ground_mode=="shared_fixed":
                ops.node(ground_master,0.,0.,0.);ops.fix(ground_master,1,1,1)
            for j,(k,i,pt,w,S) in enumerate(contacts):
                k=int(k);i=int(i);S=np.asarray(S,float);pt=np.asarray(pt,float);f=faces[i]
                if w<=0 or len(S)!=3 or min(S)<-1e-8 or max(abs(S@xy[list(f)]-pt))>1e-8 or abs(S.sum()-1)>1e-8:raise NetworkError('Base contact: invalid physical quadrature.')
                z=coords[base_conn[i][0]][2];a=nn+2*j+1;g=a+1;e=ne+2*j+1;c=e+1;ops.node(a,*pt,z);ops.node(g,*pt,z)
                if ground_mode=="shared_fixed":ops.equalDOF(ground_master,g,1,2,3)
                else:ops.fix(g,1,1,1)
                ops.element('ASDEmbeddedNodeElement',e,a,*base_conn[i],'-K',E*1000*penalty_factor)
                _install_friction_contact(ops, contact_method, c, g, a, pads[k].ks_kN_m3*w,
                                          interfaces[k].kt_kN_m3*w, interfaces[k].mu)
                ct.append((a,g,e,c))
            timings['contact_s']=perf_counter()-start
            if profile:print('assembly',timings,flush=True)
            for case_index,(A,steps) in enumerate(cases):
                A=np.asarray(A,float)
                if A.shape!=(N,6) or not np.isfinite(A).all():raise NetworkError('Base contact: invalid loads.')
                reset_disp=reset_force=0.
                if case_index:
                    reset_start=perf_counter();ops.wipeAnalysis();ops.remove('loadPattern',case_index);ops.remove('timeSeries',case_index);ops.reset();ops.setTime(0.)
                    # No reuse unless all physical and auxiliary nodes and element
                    # force vectors are clean. The constitutive law is separately
                    # validated on the next case.
                    reset_disp=max((max(abs(v) for v in ops.nodeDisp(i)) for i in ops.getNodeTags()),default=0.)
                    reset_force=max((max(abs(v) for v in ops.eleForce(i)) for i in ops.getEleTags()),default=0.)
                    if reset_disp>1e-12 or reset_force>1e-8:raise NetworkError(f'Native domain reset failed {reset_disp:g}/{reset_force:g}')
                    timings={'shell_s':0.,'contact_s':0.,'reset_s':perf_counter()-reset_start}
                scale=max(1.,np.sum(abs(A[:,:3])));extent=max(1.,np.linalg.norm(xy,axis=1).max());tol=max(1e-6,1e-8*scale);atol=max(1e-5,1e-7*scale)
                applied=wrench(xy,A)
                if applied[2]>=0:raise NetworkError('Base contact: no global compression.')
                applied_mid=np.asarray([to_master(f,[*q,0.],coords[i+1]) for i,(q,f) in enumerate(zip(xy,A))]);test=np.r_[applied_mid[:,:3].sum(0),(np.cross(np.asarray([coords[i+1] for i in range(N)]),applied_mid[:,:3])+applied_mid[:,3:]).sum(0)]
                if max(abs(test-applied))>1e-8:raise NetworkError('Base contact: lost load wrench in transport.')
                start=perf_counter();ops.model('basic','-ndm',3,'-ndf',6);ops.timeSeries('Linear',case_index+1);ops.pattern('Plain',case_index+1,case_index+1)
                for i,f in enumerate(applied_mid,1):
                    if np.any(f):ops.load(i,*f)
                ops.constraints('Transformation');ops.numberer('Plain' if backend=='PythonSparseSchur' else 'RCM');solver=None
                if backend=='PythonSparseSchur':
                    from .native_schur import NativeSchurSolver
                    solver=NativeSchurSolver(ops,[v[0] for v in ct],profile=profile);ops.system('PythonSparse',{'solver':solver,'scheme':'CSR'})
                else:ops.system('UmfPack')
                ops.test('NormUnbalance',tol,80);ops.algorithm('Newton');ops.integrator('LoadControl',1./steps);ops.analysis('Static');iters=0
                for i in range(steps):
                    if ops.analyze(1)!=0:raise NetworkError(f'Base contact: failed at increment {i+1}/{steps}.')
                    iters+=ops.testIter()
                    if profile:print("increment",i+1,perf_counter()-start,solver.log[-1] if solver else None,flush=True)
                confirmation = []
                if contact_method == 'Contact3D':
                    confirmation = _confirm_contact_state(ops, case_index+1, ct, tol)
                    iters += sum(row['iterations'] for row in confirmation)
                timings['solve_s'] = perf_counter() - start
                start = perf_counter()
                if not confirmation:
                    ops.reactions()
                residual = _native_residual(ops, coords, masters, N)
                D = {i: np.asarray(ops.nodeDisp(i)) for i in coords}
                if not np.isfinite(list(D.values())).all():
                    raise NetworkError("Base contact: invalid OpenSees displacements.")
                sw = np.zeros(6)
                rows = []
                max_gap=max_ratio=max_normal=max_friction=max_embed=max_compat=0.
                for slave,master in pairs.items():
                    delta=coords[slave]-coords[master];err=np.r_[D[slave][:3]-D[master][:3]-np.cross(D[master][3:],delta),D[slave][3:]-D[master][3:]];max_compat=max(max_compat,float(max(abs(err))))
                for j,((k,i,pt,w,S),(a,g,e,c)) in enumerate(zip(contacts,ct)):
                    S=np.asarray(S);pt=np.asarray(pt);r=np.asarray(ops.nodeReaction(g));
                    ground = np.asarray(ops.nodeDisp(g))
                    if not np.isfinite(ground).all() or max(abs(ground))>1e-12:
                        raise NetworkError("Ground node moved or invalid displacement")
                    contact_force = np.asarray(ops.eleForce(c))
                    ground_force = contact_force[3:] if contact_method == "Contact3D" else contact_force[:3]
                    if (contact_force.shape != (6,) or not np.isfinite(contact_force).all()
                            or max(abs(r-ground_force))>atol
                            or max(abs(contact_force[:3]+contact_force[3:]))>atol):
                        raise NetworkError("Ground reaction differs from native contact force")
                    du=np.asarray(ops.nodeDisp(a));interp=S@np.asarray([D[b][:3] for b in base_conn[i]]);gap=float(np.linalg.norm(du-interp));normalerr=abs(r[2]-pads[k].ks_kN_m3*w*max(0.,-du[2]));frictionerr=max(0.,np.linalg.norm(r[:2])-interfaces[k].mu*r[2]);max_gap=max(max_gap,gap);max_ratio=max(max_ratio,gap/max(1e-6,np.linalg.norm(du)));max_normal=max(max_normal,float(normalerr));max_friction=max(max_friction,float(frictionerr))
                    if not np.isfinite(np.r_[r,du]).all() or r[2]<-tol or normalerr>tol or frictionerr>tol:raise NetworkError(f'Base contact: violated constitutive law: point={j}, reaction={r.tolist()}, normal_error={normalerr:g}, friction_error={frictionerr:g}, tol={tol:g}.')
                    # Native embedded element force vector: 3 DOF aux + three 6 DOF base nodes.
                    ef=np.asarray(ops.eleForce(e));etags=ops.eleNodes(e)
                    if tuple(etags)!=(a,*base_conn[i]) or len(ef)!=21 or not np.isfinite(ef).all():raise NetworkError(f'Base contact: unexpected native force layout {etags}/{len(ef)}.')
                    # Embedding forces at retained base nodes are opposite to the
                    # reaction interpolated onto them. Independently audit signs.
                    er=ef[3:].reshape(3,6);err=max(float(max(abs(ef[:3]-r))),float(np.max(abs(er[:,:3]+np.outer(S,r)))),float(np.max(abs(er[:,3:]))));max_embed=max(max_embed,err)
                    sw[:3]+=r;sw[3:]+=np.cross(np.r_[pt,coords[base_conn[i][0]][2]],r);rows.append(dict(pad=pads[k].name,cell=int(i),point=pt.tolist(),base_z_m=float(coords[base_conn[i][0]][2]),area_m2=float(w),reaction_kN=r.tolist(),displacement_m=du.tolist(),pressure_kPa=float(r[2]/w)))
                fields=[]
                for i,orig in enumerate(faces,1):
                    raw=np.asarray(ops.eleForce(i)).reshape(3,6)
                    if not np.isfinite(raw).all():raise NetworkError('Base contact: invalid shell forces.')
                    stress=np.asarray(ops.eleResponse(i,'stresses'),float);strain=np.asarray(ops.eleResponse(i,'strains'),float)
                    if stress.shape!=(24,) or strain.shape!=(24,) or not np.isfinite(np.r_[stress,strain]).all():raise NetworkError('Base contact: invalid native field.')
                    fields.append(dict(element=i,nodes=[int(v) for v in orig],global_nodal_forces=raw.tolist(),raw_local_section_resultants=stress.reshape(3,8).tolist(),raw_local_section_deformations=strain.reshape(3,8).tolist()))
                glob=sw+applied;max_res=float(np.max(abs(residual)))
                if max_res>atol or max(abs(glob[:3]))>atol or max(abs(glob[3:]))>max(1e-5,1e-7*scale*extent) or max_embed>atol or max_compat>1e-8 or max_ratio>.005 or max_gap>1e-4:raise NetworkError(f'Base contact: audit rejected: nodal {max_res:g}; global {glob.tolist()}; embedding {max_embed:g}; compatibility {max_compat:g}; gap {max_gap:g}/{max_ratio:g}.')
                timings['recovery_s']=perf_counter()-start
                result=dict(policy='NATIVE_BASE_CONTACT_DEV43',contact_method=contact_method,alignment=alignment,backend=backend,ground_mode=ground_mode,linear_solver_log=solver.log if solver else [],reference_z_m=0.,steps=steps,penalty_factor=penalty_factor,iterations=iters,phase_timings_s=dict(timings),domain_reused=bool(case_index),reset_max_displacement=reset_disp,reset_max_force=reset_force,nodes=N,structural_3d_nodes=len(coords),contact_points=len(ct),offset_constraints=len(pairs),applied_wrench=applied.tolist(),ground_wrench=sw.tolist(),global_residual=glob.tolist(),max_nodal_residual=max_res,max_embedding_force_error=max_embed,max_compatibility_error_m=max_compat,max_embedding_gap_m=max_gap,max_embedding_gap_ratio=max_ratio,max_normal_error_kN=max_normal,max_friction_excess_kN=max_friction,rows=rows,displacements=[D[i+1].tolist() for i in range(N)],element_fields=fields,design_eligible=False)
                result['constant_load_checks'] = confirmation
                if on_result is not None:on_result(case_index,result)
                else:results.append(result)
            return results
        finally:ops.wipe()
