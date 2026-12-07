"""Independent extruded 3D solid reference for elastic D-region patches.
No shell rotations or beam sections; true surface tractions, 3 DOF stdBrick.
Not a nonlinear concrete, bond, EC2 or soil resistance model.
"""
from math import isfinite,sqrt
import numpy as np
from .foundation_network import NetworkError
from .opensees_runtime import load_opensees,OPENSEES_LOCK
from .network_interface_patch import MODES


def solid_port_loads(mesh,name,height,layers):
    p=mesh['ports'][name];xy=mesh['xy'];n=len(xy);w=p['width'];u=np.r_[p['u'],0.];v=np.r_[p['v'],0.];z=np.array([0.,0.,1.]);out={}
    for a,b in p['edges']:
        length=np.linalg.norm(xy[b]-xy[a]);dz=height/layers
        for k in range(layers):
            ids=(a+k*n,b+k*n,b+(k+1)*n,a+(k+1)*n)
            for i in ids:out.setdefault(i,np.zeros((3,6)))
            for s in (.5-.5/sqrt(3),.5+.5/sqrt(3)):
                for t in (.5-.5/sqrt(3),.5+.5/sqrt(3)):
                    pos=(1-s)*xy[a]+s*xy[b];eta=(pos-p['center'])@p['v'];zz=-height/2+(k+t)*dz;L=np.zeros((3,6));L[:,:3]=np.column_stack([u,v,z])/(w*height)
                    L[:,3]=z*eta*12/(height*w**3);L[:,4]=u*zz*12/(w*height**3);L[:,5]=-u*eta*12/(height*w**3)
                    N=((1-s)*(1-t),s*(1-t),s*t,(1-s)*t)
                    for i,f in zip(ids,N):out[i]+=L*f*length*dz/4
    R=np.column_stack([u,v,z]);target=np.zeros((6,6));target[:3,:3]=R;target[3:,3:]=R;acc=np.zeros((6,6))
    for i,L in out.items():
        k,j=divmod(i,n);r=np.r_[xy[j]-p['center'],-height/2+k*height/layers];acc[:3]+=L;acc[3:]+=np.cross(r,L.T).T
    if np.max(abs(acc-target))>1e-8:raise NetworkError('Sólidos: torsor de fronteira não conservado.')
    return out


def solve_solid_union(mesh,*,fixed_port,height,E_MPa,nu=.2,layers=2,max_nodes=24000):
    if fixed_port not in mesh['ports'] or len(mesh['ports'])<2 or type(layers) is not int or not 1<=layers<=16 or not all(isfinite(x) and x>0 for x in (height,E_MPa)) or not isfinite(nu) or not 0<=nu<.5:
        raise NetworkError('Sólidos: parâmetros inválidos.')
    xy=mesh['xy'];n=len(xy);nt=n*(layers+1)
    if nt>max_nodes:raise NetworkError('Sólidos: limite experimental de nós.')
    coords=np.array([(*pt,-height/2+k*height/layers) for k in range(layers+1) for pt in xy]);fixed=[i+k*n for k in range(layers+1) for i in mesh['ports'][fixed_port]['nodes']];names=sorted(set(mesh['ports'])-{fixed_port});loads=[solid_port_loads(mesh,name,height,layers) for name in names];cases=[];cols=[];ops=load_opensees()
    faces=[tuple(i+k*n for i in q)+tuple(i+(k+1)*n for i in q) for k in range(layers) for q in mesh['faces']]
    with OPENSEES_LOCK:
        try:
            ops.wipe();ops.model('basic','-ndm',3,'-ndf',3)
            for i,p in enumerate(coords):ops.node(i+1,*p)
            for i in fixed:ops.fix(i+1,1,1,1)
            ops.nDMaterial('ElasticIsotropic',1,E_MPa*1000,nu,0.)
            for i,q in enumerate(faces):ops.element('stdBrick',i+1,*(v+1 for v in q),1)
            ops.constraints('Plain');ops.numberer('RCM');ops.system('UmfPack');ops.algorithm('Linear');ops.integrator('LoadControl',1.);ops.analysis('Static')
            free=np.ones(nt,dtype=bool);free[fixed]=False
            for ni,name in enumerate(names):
                for j,mode in enumerate(MODES):
                    tag=ni*6+j+1
                    if tag>1:ops.remove('loadPattern',tag-1)
                    ops.setTime(0.);ops.timeSeries('Linear',tag);ops.pattern('Plain',tag,tag);A=np.zeros((nt,3))
                    for i,L in loads[ni].items():A[i]=L[:,j];ops.load(i+1,*A[i])
                    if ops.analyze(1)!=0:raise NetworkError('Sólidos: falha de resolução.')
                    d=np.asarray([ops.nodeDisp(i+1) for i in range(nt)]);q=np.concatenate([sum((L.T@d[i] for i,L in ld.items()),np.zeros(6)) for ld in loads]);cols.append(q)
                    ops.reactions();R=np.zeros_like(A)
                    for i in fixed:R[i]=ops.nodeReaction(i+1)
                    total=R+A;glob=np.r_[total.sum(axis=0),np.cross(coords,total).sum(axis=0)]
                    assembled=np.zeros_like(A)
                    for i,f in enumerate(faces):assembled[list(f)]+=np.asarray(ops.eleForce(i+1)).reshape(8,3)
                    nodal=float(np.max(abs((assembled-A-R))));energy=float(q[ni*6+j]/2);work=float(np.sum(assembled*d)/2)
                    if not np.all(np.isfinite(q)) or energy<=0 or max(np.max(abs(glob)),nodal,abs(work-energy)/energy)>1e-6:raise NetworkError(f'Sólidos: equilíbrio/trabalho inválidos {name}/{mode}: {glob.tolist()}, {nodal}, {work}, {energy}.')
                    cases.append(dict(port=name,mode=mode,residual=float(np.max(abs(glob))),nodal_residual=nodal,energy_kNm=energy,internal_work_kNm=work,work_error=abs(work-energy)/energy))
        finally:ops.wipe()
    C=np.asarray(cols).T;scale=np.sqrt(np.outer(np.diag(C),np.diag(C)));norm=C/scale;rec=float(np.max(abs(norm-norm.T)));eig=float(np.linalg.eigvalsh((norm+norm.T)/2).min())
    if rec>1e-6 or eig<=0:raise NetworkError('Sólidos: matriz não recíproca ou não positiva.')
    return dict(fixed_port=fixed_port,ports=names,parameters=dict(height=height,E_MPa=E_MPa,nu=nu),mesh=mesh['audit'],layers=layers,nodes=nt,elements=len(faces),cases=cases,compliance=C.tolist(),reciprocity_error=rec,min_normalized_eigenvalue=eig,design_eligible=False)


def compare_solid_shell(shell,solid):
    if any(shell[k]!=solid[k] for k in ('fixed_port','ports','parameters')) or shell['mesh']['geometry_sha256']!=solid['mesh']['geometry_sha256']:raise NetworkError('Sólidos: geometria/parâmetros incompatíveis.')
    A=np.asarray(solid['compliance'],float);B=np.asarray(shell['compliance'],float)
    if A.shape!=B.shape or not np.all(np.isfinite(A)) or not np.all(np.isfinite(B)) or np.any(np.diag(A)<=0) or np.any(np.diag(B)<=0):raise NetworkError('Sólidos: matriz incompatível.')
    diff=abs(B-A)/np.sqrt(np.outer(np.diag(A),np.diag(A)))
    return dict(max_normalized_difference=float(diff.max()),diagonal_relative_difference=(np.diag(B)/np.diag(A)-1).tolist(),design_eligible=False)


def assess_solid_series(rows,tolerance=.05):
    """Independent in-plane refinement (non-decreasing thickness layers).
    Through-thickness sensitivity must additionally be checked at fixed XY.
    No result qualifies a resistant model or a global mesh.
    """
    if len(rows)<3 or not isfinite(tolerance) or not 0<tolerance<1:raise NetworkError('Sólidos: série insuficiente.')
    ref=rows[0];seen=set();trans=[]
    for r in rows:
        C=np.asarray(r['compliance'],float)
        n=6*len(ref['ports'])
        if C.shape!=(n,n) or not np.all(np.isfinite(C)) or np.any(np.diag(C)<=0) or any(r[k]!=ref[k] for k in ('fixed_port','ports','parameters')) or r['mesh']['geometry_sha256']!=ref['mesh']['geometry_sha256'] or r['mesh']['mesh_sha256'] in seen:raise NetworkError('Sólidos: matriz/proveniência incompatível.')
        norm=C/np.sqrt(np.outer(np.diag(C),np.diag(C)))
        if np.max(abs(norm-norm.T))>1e-6 or np.linalg.eigvalsh((norm+norm.T)/2).min()<=0:raise NetworkError('Sólidos: flexibilidade inválida.')
        seen.add(r['mesh']['mesh_sha256'])
    for a,b in zip(rows,rows[1:]):
        if b['layers']<a['layers'] or not b['mesh']['max_edge_m']<a['mesh']['max_edge_m'] or not b['mesh']['elements']>a['mesh']['elements']:raise NetworkError('Sólidos: refinamento físico inválido.')
        A=np.asarray(a['compliance']);B=np.asarray(b['compliance']);e=float(np.max(abs(B-A)/np.sqrt(np.outer(np.diag(A),np.diag(A)))))
        trans.append(dict(max_error=e,passed=e<=tolerance))
    return dict(transitions=trans,two_stable_transitions=all(r['passed'] for r in trans[-2:]),tolerance=tolerance,mesh_recommended=False,design_eligible=False)
