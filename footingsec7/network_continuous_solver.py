"""Experimental all-shell network with physical quadrature contact, no beam
material overlap. Not qualified for design or replacement of legacy solver.
"""
from collections import defaultdict
from math import isfinite
from time import perf_counter
import numpy as np
from .foundation_network import NetworkError, NetworkCaseResult, NetworkResult, _validate
from .opensees_runtime import load_opensees, OPENSEES_LOCK
from .network_continuous_mesh import continuous_mesh
from .calculation_progress import report


def wrench(xy,values):
    v=np.asarray(values,float);r=np.column_stack([xy,np.zeros(len(xy))]);return np.r_[v[:,:3].sum(axis=0),(v[:,3:]+np.cross(r,v[:,:3])).sum(axis=0)]


def _shape(mesh, i, pt):
    a,b,c=mesh['xy'][list(mesh['faces'][i])];uv=np.linalg.solve(np.column_stack([b-a,c-a]),np.asarray(pt)-a);N=np.r_[1-uv.sum(),uv]
    if N.min()<-1e-7:raise NetworkError('Rede T3: interpolação exterior.')
    return N


def prepare_load_transfer(mesh,pads):
    """Reuse only geometry within a single immutable mesh and pad inventory."""
    from functools import lru_cache
    from shapely.geometry import Point,LineString
    from shapely.strtree import STRtree
    cells=mesh['cells']
    tree=STRtree(cells)
    lookup={p.name:i for i,p in enumerate(pads)}
    def interpolate(pt):
        matches=tree.query(Point(pt).buffer(1e-9),predicate='intersects')
        for i in sorted(matches):
            if cells[i].buffer(1e-9).covers(Point(pt)):
                return i,_shape(mesh,i,pt)
        raise NetworkError('Rede T3: fonte sem elemento.')
    @lru_cache(maxsize=2048)
    def weights(pad,shape,x1,y1,x2,y2):
        k=lookup[pad];poly=mesh['plates'][k];wt=defaultdict(float)
        if shape=='area':
            for i,v in enumerate(mesh['pad_weights'][k]/poly.area):
                if v>1e-14:wt[i]+=v
        elif shape=='point':
            pt=(x1,y1)
            if not poly.buffer(1e-8).covers(Point(pt)):raise NetworkError('Rede T3: ponto fora da fundação física.')
            i,N=interpolate(pt)
            for n,w in zip(mesh['faces'][i],N):wt[n]+=w
        elif shape=='line':
            line=LineString([(x1,y1),(x2,y2)])
            if line.length<=1e-10 or line.difference(poly.buffer(1e-8)).length>1e-8:raise NetworkError('Rede T3: linha fora da fundação física.')
            stations=[0.,1.]
            for i in tree.query(line,predicate='intersects'):
                inter=cells[i].intersection(line);parts=list(inter.geoms) if hasattr(inter,'geoms') else [inter]
                for g in parts:
                    if g.is_empty:continue
                    if g.geom_type not in ('LineString','Point'):raise NetworkError('Rede T3: interseção de linha inválida.')
                    for p in g.coords:stations.append(line.project(Point(p),normalized=True))
            stations=sorted(set(round(t,12) for t in stations))
            for a,b in zip(stations,stations[1:]):
                if b-a<=1e-12:continue
                pt=line.interpolate((a+b)/2,normalized=True).coords[0];i,N=interpolate(pt)
                for n,w in zip(mesh['faces'][i],N):wt[n]+=w*(b-a)
        else:raise NetworkError('Rede T3: forma de ação inválida.')
        return tuple(wt.items())

    def transfer(sources,expected,beam_factor):
        return _apply_physical_loads(mesh,pads,sources,expected,beam_factor,weights)
    return transfer


def physical_loads(mesh,pads,sources,expected,beam_factor):
    return prepare_load_transfer(mesh,pads)(sources,expected,beam_factor)


def _apply_physical_loads(mesh,pads,sources,expected,beam_factor,weights):
    from .network_opensees3d import _verify_spatial_resultants,_verify_source_nodal_transfer
    _verify_spatial_resultants(pads,sources,expected)
    xy=mesh['xy'];A=np.zeros((len(xy),6));audit=[]
    for j,s in enumerate(sources):
        if s.shape=='area' and abs(s.Mx_kNm)+abs(s.My_kNm)>1e-10:
            raise NetworkError('Rede T3: momentos de área não distribuíveis.')
        load=np.array([s.Hx_kN,s.Hy_kN,-s.N_kN,-s.Mx_kNm,s.My_kNm,s.Mz_kNm])
        for i,w in weights(s.pad,s.shape,s.x1,s.y1,s.x2,s.y2):
            if w<-1e-8:raise NetworkError('Rede T3: peso negativo de ação.')
            x,y=xy[i];v=load*w;A[i]+=v
            audit.append(dict(source_index=j,source=s.source,shape=s.shape,pad=s.pad,node=i+1,x_m=x,y_m=y,N_kN=-v[2],Mx_kNm=-v[3],My_kNm=v[4],Hx_kN=v[0],Hy_kN=v[1],Mz_kNm=v[5]))
    source_totals=_verify_source_nodal_transfer(pads,sources,audit)
    if not isfinite(beam_factor) or beam_factor<0:raise NetworkError('Rede T3: fator de peso inválido.')
    beam_weight=mesh['free_weights']*pads[0].h*pads[0].gamma_kN_m3*beam_factor
    A[:,2]-=beam_weight
    return A,dict(source_count=len(sources),verified_source_count=len(source_totals),beam_weight_kN=float(beam_weight.sum()),wrench=wrench(xy,A).tolist(),source_audit=audit)


def solve_continuous_case(mesh,pads,A,friction_contact,*,steps=10,penalty_factor=1.,max_iterations=80,contact_dofs=3):
    """ASDShellT3 + physical contact quadrature + penalty embedding. Ground
    coordinates coincide with midsurface (legacy datum; not a base-level
    eccentricity correction). Audit each constitutive law and 6D equilibrium.
    """
    if type(contact_dofs) is not int or contact_dofs not in (3,6):raise NetworkError('Rede T3: graus de liberdade de contacto inválidos.')
    if friction_contact is None:raise NetworkError('Rede T3: exige caracterização tangencial explícita.')
    friction_contact.validate();interfaces=[friction_contact.for_pad(p.name) for p in pads]
    if not isfinite(penalty_factor) or not .1<=penalty_factor<=10 or type(steps) is not int or steps<1 or steps>100:raise NetworkError('Rede T3: parâmetros de contacto inválidos.')
    ops=load_opensees();xy=mesh['xy'];faces=mesh['faces'];n=len(xy);contacts=mesh['contact'];p0=pads[0];A=np.asarray(A,float)
    if A.shape!=(n,6) or not np.all(np.isfinite(A)):raise NetworkError('Rede T3: ações inválidas.')
    applied=wrench(xy,A);scale=max(1.,np.sum(abs(A[:,:3])));extent=max(1.,np.linalg.norm(xy,axis=1).max());tol=max(1e-6,1e-8*scale)
    if applied[2]>=0:raise NetworkError('Rede T3: ações inválidas ou sem compressão global.')
    with OPENSEES_LOCK:
        try:
            phase_start=perf_counter();timings={}
            ops.wipe();ops.model('basic','-ndm',3,'-ndf',6)
            for i,pt in enumerate(xy):ops.node(i+1,*pt,0.)
            ops.section('ElasticMembranePlateSection',1,p0.Ecm_MPa*1000,p0.nu,p0.h,0.)
            for i,q in enumerate(faces):ops.element('ASDShellT3',i+1,*(v+1 for v in q),1)
            timings["shell_assembly_s"]=perf_counter()-phase_start;phase_start=perf_counter()
            ops.model('basic','-ndm',3,'-ndf',contact_dofs)
            for j,(k,i,pt,w,N) in enumerate(contacts):
                if j%1000==0:report("Montagem contacto T3",j,len(contacts),f"Pontos {j}/{len(contacts)}")
                aux=100000+j;ground=200000+j;ops.node(aux,*pt,0.)
                if contact_dofs==6:ops.fix(aux,0,0,0,1,1,1)
                ops.node(ground,*pt,0.);ops.fix(ground,*([1]*contact_dofs))
                ops.element('ASDEmbeddedNodeElement',100000+j,aux,*(v+1 for v in faces[i]),'-K',p0.Ecm_MPa*1000*penalty_factor)
                ops.element('zeroLengthContactASDimplex',200000+j,ground,aux,pads[k].ks_kN_m3*w,interfaces[k].kt_kN_m3*w,interfaces[k].mu,'-orient',0.,0.,1.,'-intType',1)
            timings['contact_assembly_s']=perf_counter()-phase_start;phase_start=perf_counter()
            ops.model('basic','-ndm',3,'-ndf',6)
            ops.timeSeries('Linear',1);ops.pattern('Plain',1,1)
            for i,v in enumerate(A):
                if np.any(v):ops.load(i+1,*v)
            ops.constraints('Plain');ops.numberer('RCM');ops.system('UmfPack');ops.test('NormUnbalance',tol,max_iterations);ops.algorithm('Newton');ops.integrator('LoadControl',1./steps);ops.analysis('Static');iters=0
            timings["analysis_setup_s"]=perf_counter()-phase_start;phase_start=perf_counter()
            for i in range(steps):
                report("Contacto T3",i,steps,f"Incremento {i+1}/{steps}")
                if ops.analyze(1)!=0:raise NetworkError(f'Rede T3: contacto não convergiu no incremento {i+1}/{steps}.')
                iters+=ops.testIter()
            timings["solve_s"]=perf_counter()-phase_start;phase_start=perf_counter()
            ops.reactions();disp=np.asarray([ops.nodeDisp(i+1) for i in range(n)]);soil=np.zeros_like(A);rows=[];soil_wrench=np.zeros(6);max_gap=0.;max_gap_ratio=0.;max_normal=0.;max_friction=0.;normal_penalty_error=0.
            for j,(k,i,pt,w,N) in enumerate(contacts):
                r=np.asarray(ops.nodeReaction(200000+j));du=np.asarray(ops.nodeDisp(100000+j))[:3];ids=list(faces[i]);inter=np.asarray(N)@disp[ids,:3];gap=du-inter
                if not np.all(np.isfinite(np.r_[r,du,gap])):raise NetworkError('Rede T3: contacto não finito.')
                nforce=r[2];expected=pads[k].ks_kN_m3*w*max(0.,-du[2]);normalerr=abs(nforce-expected);frictionerr=max(0.,np.linalg.norm(r[:2])-interfaces[k].mu*nforce)
                if nforce<-tol or normalerr>tol or frictionerr>tol or (len(r)>3 and np.max(abs(r[3:]))>tol):raise NetworkError(f'Rede T3: lei de contacto violada: normal={normalerr:g}, atrito={frictionerr:g}, Rz={nforce:g}, tolerância={tol:g}.')
                max_gap=max(max_gap,float(np.linalg.norm(gap)));max_gap_ratio=max(max_gap_ratio,float(np.linalg.norm(gap)/max(1e-6,np.linalg.norm(du))));max_normal=max(max_normal,float(normalerr));max_friction=max(max_friction,float(frictionerr));normal_penalty_error=max(normal_penalty_error,float(abs(nforce-pads[k].ks_kN_m3*w*max(0.,-inter[2]))))
                soil[ids,:3]+=np.outer(N,r[:3]);soil_wrench[:3]+=r[:3];soil_wrench[3:]+=np.cross(np.r_[pt,0.],r[:3])
                rows.append(dict(pad=pads[k].name,point=j,element=i+1,shape_weights=N,x_m=pt[0],y_m=pt[1],area_m2=w,soil_R_kN=float(nforce),soil_Rx_kN=float(r[0]),soil_Ry_kN=float(r[1]),q_effective_kPa=float(nforce/w),displacement_Z_mm=float(du[2]*1000),displacement_X_mm=float(du[0]*1000),displacement_Y_mm=float(du[1]*1000),mu=interfaces[k].mu,kt_kN_m3=interfaces[k].kt_kN_m3,friction_ratio=float(np.linalg.norm(r[:2])/(interfaces[k].mu*nforce)) if nforce>tol else 0.,embedding_gap_m=float(np.linalg.norm(gap))))
            timings["contact_recovery_s"]=perf_counter()-phase_start;phase_start=perf_counter()
            assembled=np.zeros_like(A);element_fields=[]
            for i,q in enumerate(faces):
                f=np.asarray(ops.eleForce(i+1)).reshape(3,6);assembled[list(q)]+=f
                # The raw discrete element forces are stored without claiming
                # that a sectional continuum field has already been qualified.
                stress=np.asarray(ops.eleResponse(i+1,'stresses'),float)
                strain=np.asarray(ops.eleResponse(i+1,'strains'),float)
                if stress.shape!=(24,) or strain.shape!=(24,) or not np.all(np.isfinite(np.r_[stress,strain])):raise NetworkError('Rede T3: campos de quadratura indisponíveis ou inválidos.')
                element_fields.append(dict(element=i+1,nodes=[k+1 for k in q],global_nodal_forces=f.tolist(),raw_local_section_resultants=stress.reshape(3,8).tolist(),raw_local_section_deformations=strain.reshape(3,8).tolist()))
            residual=assembled-A-soil;glob=soil_wrench+applied
            if np.max(abs(residual))>max(1e-5,1e-7*scale) or np.max(abs(glob[:3]))>max(1e-5,1e-7*scale) or np.max(abs(glob[3:]))>max(1e-5,1e-7*scale*extent):raise NetworkError(f'Rede T3: equilíbrio insuficiente: nodal {np.max(abs(residual)):g}, global {glob.tolist()}.')
            if max_gap_ratio>.005 or max_gap>1e-4:raise NetworkError(f'Rede T3: penalização insuficiente: {max_gap:g} m, {max_gap_ratio:g}.')
            timings["field_recovery_s"]=perf_counter()-phase_start
            return dict(contact_dofs=contact_dofs,phase_timings_s=timings,steps=steps,penalty_factor=penalty_factor,iterations=int(iters),applied_wrench=applied.tolist(),ground_wrench=soil_wrench.tolist(),global_residual=glob.tolist(),max_nodal_residual=float(np.max(abs(residual))),max_embedding_gap_m=max_gap,max_embedding_gap_ratio=max_gap_ratio,max_normal_error_kN=max_normal,max_friction_excess_kN=max_friction,max_normal_penalty_error_kN=normal_penalty_error,rows=rows,displacements=disp.tolist(),element_fields=element_fields,design_eligible=False)
        finally:ops.wipe()


def solve_network_continuous(name,pads,beams,loads,*,sources,beam_dead_factors,friction_contact,step,penalty_factor=1.,max_nodes=8000,contact_dofs=3,workers=1,response_checkpoint_dir=None,joint_extension_m=None,joint_conforming=False,joint_conforming_members=None):
    """Explicit raw alternative to global plate/beam engine; never design.
    All original sources and combinations must be present. No silent fallback.
    """
    _validate(pads,beams,loads,grid=8)
    if joint_extension_m is not None:
        from .continuous_joint_evidence import validate_extension
        validate_extension(joint_extension_m)
    if type(joint_conforming) is not bool or (joint_conforming and joint_extension_m is None):raise NetworkError("Rede T3: secções conformes exigem auditoria de ligações.")
    if joint_conforming_members is not None:
        if not joint_conforming or not isinstance(joint_conforming_members,(list,tuple)) or not joint_conforming_members or any(not isinstance(n,str) or not n for n in joint_conforming_members) or len(set(joint_conforming_members))!=len(joint_conforming_members) or not set(joint_conforming_members)<={p.name for p in pads}:
            raise NetworkError('Rede T3: seleção de placas físicas para secções conformes inválida.')
    if type(workers) is not int or not 1<=workers<=4:raise NetworkError('Rede T3: número de processos deve estar entre 1 e 4.')
    if type(contact_dofs) is not int or contact_dofs not in (3,6):raise NetworkError('Rede T3: graus de liberdade de contacto inválidos.')
    if not isfinite(penalty_factor) or not .1<=penalty_factor<=10:raise NetworkError('Rede T3: parâmetros de contacto inválidos.')
    if not loads or not sources or friction_contact is None:raise NetworkError('Rede T3: ações físicas e contacto explícitos obrigatórios.')
    friction_contact.validate()
    from .continuous_stabilization import experimental_gate
    section_lines=[];planning_errors=0;planned_members=[];requested_members=[]
    if joint_conforming:
        from .network_continuous_sections import joint_region
        requested_members=list(joint_conforming_members) if joint_conforming_members is not None else [p.name for p in pads]
        for p in pads:
            if p.name not in requested_members:continue
            try:_,ports=joint_region(p,pads,beams,joint_extension_m)
            except (NetworkError,ValueError,ArithmeticError):planning_errors+=1;continue
            section_lines.extend(v['line'] for v in ports.values());planned_members.append(p.name)
        if not section_lines:raise NetworkError('Rede T3: nenhuma secção conforme planeável.')
    t_mesh=perf_counter();mesh=continuous_mesh(pads,beams,step,max_nodes=max_nodes,embedded_contact=True,section_lines=section_lines)
    if joint_conforming:mesh['audit'].update(conforming_planning_errors=planning_errors,conforming_requested_members=requested_members,conforming_planned_members=planned_members)
    mesh["audit"]["mesh_build_s"]=perf_counter()-t_mesh
    groups=defaultdict(dict);by_case=defaultdict(list)
    for a in loads:
        if a.pad in groups[a.case,a.kind]:raise NetworkError('Rede T3: combinação duplicada.')
        groups[a.case,a.kind][a.pad]=[a.N_kN,a.Mx_kNm,a.My_kNm,a.Hx_kN,a.Hy_kN,a.Mz_kNm]
    for s in sources:by_case[s.case,s.kind].append(s)
    if set(groups)!=set(by_case) or set(groups)!=set(beam_dead_factors):raise NetworkError('Rede T3: cobertura de casos incompleta.')
    result=NetworkResult(name,[],status='BLOQUEADO',method='EXPERIMENTAL: união contínua ASDShellT3, contacto integrado no plano médio',warnings=['Resultados brutos apenas; EC2/EC7, forças seccionais e cotas verticais por validar.'],mesh_audit=mesh['audit'])
    from .continuous_parallel import independent_cases
    result.mesh_audit['performance']=dict(workers=min(workers,len(groups)),contact_dofs=contact_dofs,state_reuse=False,mesh_reuse_scope='same call only')
    store=None;reused_cases=[];cache_time=0.;store_time=0.
    if response_checkpoint_dir is not None:
        from .response_checkpoint import ResponseStore
        # All numerical geometry and contact quadrature, not just shell mesh
        # tags. Exclude timings, worker count and cache path from identity.
        store=ResponseStore(response_checkpoint_dir,ops_version=load_opensees().version(),continuous_shape=(len(mesh['xy']),len(mesh['faces']),len(mesh['contact'])),model=dict(
            scope='raw_T3_only',pads=pads,beams=beams,step=step,max_nodes=max_nodes,
            geometry=mesh['audit']['geometry_sha256'],xy=mesh['xy'],faces=mesh['faces'],
            contact=mesh['contact'],pad_weights=mesh['pad_weights'],free_weights=mesh['free_weights'],
            friction_contact=friction_contact,penalty_factor=penalty_factor,contact_dofs=contact_dofs,steps=10,max_iterations=80))
    def case_inputs(key):
        return dict(expected=groups[key],sources=by_case[key],beam_factor=beam_dead_factors[key])
    def work_items():
        nonlocal cache_time
        for j,(key,expected) in enumerate(sorted(groups.items())):
            if set(expected)!={p.name for p in pads}:raise NetworkError('Rede T3: combinação concomitante incompleta.')
            report('Rede contínua T3',j,len(groups),str(key))
            if store is not None:
                t=perf_counter();cached=store.load(*key,case_inputs(key));cache_time+=perf_counter()-t
                if cached is not None:
                    result.cases.append(cached);reused_cases.append(list(key));continue
            try:
                t_load=perf_counter();A,load_audit=physical_loads(mesh,pads,by_case[key],expected,beam_dead_factors[key]);load_audit['physical_loads_s']=perf_counter()-t_load
            except NetworkError as exc:yield key,None,None,str(exc)
            else:yield key,A,load_audit,None
    for key,A,load_audit,r,error in independent_cases(mesh,pads,friction_contact,penalty_factor,contact_dofs,work_items(),min(workers,len(groups))):
        case,kind=key
        if error is not None:
            result.cases.append(NetworkCaseResult(case,kind,'BLOQUEADO',error));continue
        try:
            c=NetworkCaseResult(case,kind,'VERIFICAR','Equilíbrio discreto validado; dimensionamento bloqueado.',total_down_kN=-r['applied_wrench'][2],total_up_kN=r['ground_wrench'][2],residual_N_kN=r['global_residual'][2],residual_Mx_kNm=-r['global_residual'][3],residual_My_kNm=r['global_residual'][4],iterations=r['iterations'],contact_points=r['rows'],applied_loads=load_audit.pop('source_audit'))
            c.nodal_equilibrium={k:v for k,v in r.items() if k not in ('rows','displacements','element_fields')};c.nodal_equilibrium['load_audit']=load_audit
            c.nodal_equilibrium['continuous_field']=dict(nodes=[dict(node=i+1,xy=pt.tolist(),displacements=r['displacements'][i],applied_load=A[i].tolist()) for i,pt in enumerate(mesh['xy'])],elements=r['element_fields'],scope='Forças nodais e respostas locais brutas da casca T3; sem qualificação de cortes resistentes.',raw_section_components=['p11','p22','p12','m11','m22','m12','q1','q2'],raw_section_units=['kN/m']*3+['kNm/m']*3+['kN/m']*2,raw_section_frame='Eixos locais OpenSees ASDShellT3; ordem nativa dos três pontos de integração; sem transformação em esforço de corte físico.')
            for p in pads:
                rr=[z for z in r['rows'] if z['pad']==p.name];f=sum(z['soil_R_kN'] for z in rr);area=sum(z['area_m2'] for z in rr);cf=sum(z['area_m2'] for z in rr if z['soil_R_kN']>1e-7)/area
                # No fictitious rotation or center displacement. Report extrema only in raw audit.
                c.horizontal_audit[p.name]=dict(reaction_kN=f,q_max_kPa=max(z['q_effective_kPa'] for z in rr),contact_fraction=cf,settlement_max_mm=max(-z['displacement_Z_mm'] for z in rr))
            if store is not None:
                t=perf_counter();store.save(c,case_inputs(key));store_time+=perf_counter()-t
            result.cases.append(c)
        except NetworkError as exc:result.cases.append(NetworkCaseResult(case,kind,'BLOQUEADO',str(exc)))
    result.cases.sort(key=lambda c:(c.case,c.kind))
    if store is not None:result.mesh_audit["response_checkpoint"]={**store.audit(),"scope":"Resultados brutos T3; sem qualificação EC2/EC7.","reused_cases":reused_cases,"read_s":cache_time,"write_s":store_time,"phase_timings_scope":"Tempos originais para os casos reutilizados; não somar como duração atual."}
    from .continuous_pressure_evidence import attach_pressure_evidence
    attach_pressure_evidence(result,pads)
    if joint_extension_m is not None:
        from .continuous_joint_evidence import attach_joint_evidence
        attach_joint_evidence(result,pads,beams,by_case,beam_dead_factors,joint_extension_m)
    result.mesh_audit["qualification_gate"]=experimental_gate(list(groups),[(c.case,c.kind) for c in result.cases if c.status=="VERIFICAR"])
    result.mesh_audit["qualification_gate"]["coverage_scope"]="Apenas os casos fornecidos ao solver; o catálogo verifica o cadastro integral."
    return result
