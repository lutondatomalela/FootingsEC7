"""Experimental conforming shell union, with distributed free-warping ports.
Only coplanar homogeneous plates/beam strips of equal thickness. Local elastic
qualification, not a foundation/contact model or a design acceptance gate.
"""
from collections import Counter
from math import isfinite
import hashlib
import json
import numpy as np
from .foundation_network import NetworkError
from .network_polygon_mesh import _refined_polygon_quads
from .network_adaptive_mesh import shape
from .network_interface_patch import MODES
from .opensees_runtime import load_opensees, OPENSEES_LOCK


def union_mesh(pad, branches, step):
    """branches: name, start/end in local metres, width; ends are load ports.
    Exact union of rectangles and pad; no geometry snapping or buffer repair.
    Reject unsupported holes/disconnected geometry, buried/overlapping ports,
    invalid/poor quality elements, missing material and hanging edges.
    """
    from shapely.geometry import Polygon, Point, LineString
    from shapely.ops import unary_union
    if not isfinite(step) or step<=0 or not branches:
        raise NetworkError('União: passo ou ramos inválidos.')
    base=Polygon(pad)
    if not base.is_valid or base.area<=1e-8:
        raise NetworkError('União: sapata inválida.')
    parts=[base]; ports={}
    for r in branches:
        name=r['name']; a=np.asarray(r['start'],float); b=np.asarray(r['end'],float); w=float(r['width'])
        if not name or name in ports or a.shape!=(2,) or b.shape!=(2,) or not np.all(np.isfinite([a,b])) or not isfinite(w) or w<=0 or np.linalg.norm(b-a)<=1e-8 or not base.covers(Point(a)):
            raise NetworkError('União: ramo inválido ou origem fora da sapata.')
        u=(b-a)/np.linalg.norm(b-a); v=np.array([-u[1],u[0]]); off=v*w/2
        parts.append(Polygon([a-off,b-off,b+off,a+off]))
        ports[name]=dict(center=b, u=u, v=v, width=w, endpoints=[b-off,b+off])
    poly=unary_union(parts)
    if poly.geom_type!='Polygon' or not poly.is_valid or poly.interiors:
        raise NetworkError('União: domínio desconexo ou com furos não suportado.')
    for p in ports.values():
        line=LineString(p['endpoints'])
        if line.difference(poly.boundary.buffer(1e-9)).length>1e-8:
            raise NetworkError('União: secção terminal não pertence ao bordo livre.')
    # Bound seed generation before allocating the regular seed grid.
    xmin,ymin,xmax,ymax=poly.bounds
    estimate=((xmax-xmin)/step+1)*((ymax-ymin)/step+1)+poly.length/step
    if not isfinite(estimate) or estimate>10000:
        raise NetworkError('União: passo excede o limite experimental de geração de sementes.')
    geometry_digest=hashlib.sha256(json.dumps(dict(pad=list(base.exterior.coords),ports={k:dict(center=v['center'].tolist(),u=v['u'].tolist(),width=v['width']) for k,v in ports.items()},union=poly.wkb_hex),sort_keys=True).encode()).hexdigest()
    points,faces,weights,_,_=_refined_polygon_quads(poly,step,[])
    xy=np.asarray(points,float); faces=[tuple(map(int,q)) for q in faces]
    used=set(k for q in faces for k in q)
    edges=Counter(tuple(sorted((a,b))) for q in faces for a,b in zip(q,q[1:]+q[:1]))
    boundary=[e for e,n in edges.items() if n==1]
    if any(n not in (1,2) for n in edges.values()) or len(used)!=len(points):
        raise NetworkError('União: topologia não conforme ou nós órfãos.')
    cells=[Polygon(xy[list(q)]) for q in faces]; merged=unary_union(cells)
    tol=max(1e-8,poly.area*1e-8); gap=poly.symmetric_difference(merged).area; excess=sum(c.area for c in cells)-merged.area
    if gap>tol or abs(excess)>tol or any(not c.is_valid for c in cells):
        raise NetworkError('União: cobertura ou sobreposição inválida.')
    if any(LineString(xy[list(e)]).difference(poly.boundary.buffer(1e-8)).length>1e-8 for e in boundary):
        raise NetworkError('União: bordo interno não conforme.')
    jac=[];edge_lengths=[]
    for q in faces:
        a=xy[list(q)]; edge_lengths.extend(np.linalg.norm(np.roll(a,-1,axis=0)-a,axis=1))
        # Check corners as well as quadrature points; bilinear determinant affine.
        for s in (0.,.5,1.):
            for t in (0.,.5,1.):
                _,d=shape(s,t);J=a.T@d;det=np.linalg.det(J);scaled=det/(np.linalg.norm(J[:,0])*np.linalg.norm(J[:,1]))
                if det<=1e-9 or scaled<.12:raise NetworkError('União: Jacobiano de qualidade insuficiente.')
                jac.append(scaled)
    occupied=set()
    for name,p in ports.items():
        line=LineString(p['endpoints']); es=[e for e in boundary if all(line.distance(Point(xy[k]))<1e-8 for k in e)]
        ns=set(k for e in es for k in e);length=sum(np.linalg.norm(xy[a]-xy[b]) for a,b in es)
        if abs(length-p['width'])>1e-8 or not ns or ns&occupied:
            raise NetworkError('União: secção terminal incompleta ou partilhada.')
        occupied.update(ns);p.update(edges=es,nodes=sorted(ns))
    first=np.array([sum(xy[k,i]*w for k,w in weights.items()) for i in range(2)])
    if abs(sum(weights.values())-poly.area)>tol or np.max(abs(first-poly.area*np.array([poly.centroid.x,poly.centroid.y])))>tol:
        raise NetworkError('União: área/primeiros momentos não conservados.')
    return dict(xy=xy,faces=faces,ports=ports,boundary=boundary,weights=weights,
        audit=dict(geometry_sha256=geometry_digest,mesh_sha256=hashlib.sha256(xy.tobytes()+np.asarray(faces,dtype=np.int64).tobytes()).hexdigest(),area_m2=poly.area,nominal_area_m2=sum(p.area for p in parts),overlap_removed_m2=sum(p.area for p in parts)-poly.area,coverage_error_m2=gap,mesh_overlap_m2=excess,min_scaled_jacobian=float(min(jac)),max_edge_m=float(max(edge_lengths)),min_edge_m=float(min(edge_lengths)),nodes=len(points),elements=len(faces),first_moment_m3=first.tolist(),port_nodes={k:len(v['nodes']) for k,v in ports.items()},design_eligible=False))


def port_loads(mesh, name):
    """Exact work-conjugate nodal load matrix per unit local 6D torsor.
    Uniform force line traction, linear axial/vertical traction for Mz/T,
    distributed shell moment for My. No kinematic constraints at loaded ports.
    """
    p=mesh['ports'][name];xy=mesh['xy'];w=p['width'];u=np.r_[p['u'],0.];v=np.r_[p['v'],0.];z=np.array([0.,0.,1.]); out={k:np.zeros((6,6)) for k in p['nodes']}
    for a,b in p['edges']:
        length=np.linalg.norm(xy[b]-xy[a])
        for t in (.5-.5/np.sqrt(3),.5+.5/np.sqrt(3)):
            pos=(1-t)*xy[a]+t*xy[b];s=(pos-p['center'])@p['v'];L=np.zeros((6,6));L[:3,:3]=np.column_stack([u,v,z])/w
            L[:3,3]=z*s*12/w**3; L[3:,4]=v/w;L[:3,5]=-u*s*12/w**3
            out[a]+=L*length/2*(1-t);out[b]+=L*length/2*t
    result=np.zeros((6,6))
    for k,L in out.items():
        r=np.r_[xy[k]-p['center'],0.];result[:3]+=L[:3];result[3:]+=L[3:]+np.cross(r,L[:3].T).T
    R=np.column_stack([u,v,z]); target=np.zeros((6,6));target[:3,:3]=R;target[3:,3:]=R
    if np.max(abs(result-target))>1e-8:raise NetworkError('União: torsor de fronteira não conservado.')
    return out


def solve_union(mesh, *, fixed_port, height, E_MPa, nu=.2, formulation="ShellMITC4"):
    """Elastic shell patch, one fixed terminal, independent six modes at each
    remaining terminal. Full flexibility matrix and equilibrium; no soil.
    """
    if fixed_port not in mesh['ports'] or len(mesh['ports'])<2 or not all(isfinite(x) and x>0 for x in (height,E_MPa)) or not isfinite(nu) or not 0<=nu<.5:
        raise NetworkError('União: parâmetros elásticos ou apoio inválidos.')
    if formulation not in ('ShellMITC4','ASDShellT3'):raise NetworkError('União: formulação de casca desconhecida.')
    faces=mesh['faces'];audit=mesh['audit']
    if formulation=='ASDShellT3':
        xy=mesh['xy'];tri=[]
        for a,b,c,d in faces:
            alternatives=[[(a,b,c),(a,c,d)],[(a,b,d),(b,c,d)]]
            def quality(ts):
                values=[]
                for t in ts:
                    v=xy[list(t)];e=np.roll(v,-1,axis=0)-v;l=np.linalg.norm(e,axis=1);area=np.linalg.det(np.column_stack((e[0],-e[2])));values.append(area/max(l*np.roll(l,1)))
                return min(values)
            chosen=max(alternatives,key=quality)
            if quality(chosen)<.12:raise NetworkError('União T3: qualidade insuficiente.')
            tri.extend(chosen)
        faces=tri
        lengths=np.concatenate([np.linalg.norm(xy[list(t)]-np.roll(xy[list(t)],1,axis=0),axis=1) for t in faces])
        audit=dict(audit,elements=len(faces),min_edge_m=float(lengths.min()),max_edge_m=float(lengths.max()),mesh_sha256=hashlib.sha256(xy.tobytes()+np.asarray(faces,np.int64).tobytes()).hexdigest())
    ops=load_opensees();xy=mesh['xy'];fixed=mesh['ports'][fixed_port]['nodes']; names=sorted(set(mesh['ports'])-{fixed_port});loads=[port_loads(mesh,n) for n in names];cases=[];cols=[]
    with OPENSEES_LOCK:
        try:
            for ni,name in enumerate(names):
                for j,mode in enumerate(MODES):
                    ops.wipe();ops.model('basic','-ndm',3,'-ndf',6)
                    for k,p in enumerate(xy):ops.node(k+1,*p,0.)
                    for k in fixed:ops.fix(k+1,1,1,1,1,1,1)
                    ops.section('ElasticMembranePlateSection',1,E_MPa*1000,nu,height,0.)
                    for k,q in enumerate(faces):ops.element(formulation,k+1,*(v+1 for v in q),1)
                    ops.timeSeries('Linear',1);ops.pattern('Plain',1,1)
                    external=np.zeros(6); applied=np.zeros((len(xy),6))
                    def accum(res,k,L):
                        res[:3]+=L[:3];res[3:]+=L[3:]+np.cross(np.r_[xy[k],0.],L[:3])
                    for k,L in loads[ni].items():
                        f=L[:,j];ops.load(k+1,*f);accum(external,k,f);applied[k]+=f
                    ops.constraints('Plain');ops.numberer('RCM');ops.system('UmfPack');ops.algorithm('Linear');ops.integrator('LoadControl',1.);ops.analysis('Static')
                    if ops.analyze(1)!=0:raise NetworkError('União: falha de resolução.')
                    q=np.concatenate([sum((L.T@np.asarray(ops.nodeDisp(k+1)) for k,L in ld.items()),np.zeros(6)) for ld in loads]);cols.append(q)
                    ops.reactions();reaction=np.zeros(6)
                    for k in fixed:accum(reaction,k,np.asarray(ops.nodeReaction(k+1)))
                    residual=float(np.max(abs(reaction+external)));energy=float(q[ni*6+j]/2)
                    assembled=np.zeros_like(applied)
                    for k,face in enumerate(faces):
                        assembled[list(face)]+=np.asarray(ops.eleForce(k+1)).reshape(len(face),6)
                    imbalance=assembled-applied
                    free=np.ones(len(xy),dtype=bool);free[fixed]=False
                    nodal=float(np.max(abs(imbalance[free])))
                    fixed_error=float(np.max(abs(imbalance[fixed]-np.asarray([ops.nodeReaction(k+1) for k in fixed]))))
                    internal_work=float(np.sum(assembled*np.asarray([ops.nodeDisp(k+1) for k in range(len(xy))]))/2)
                    if not isfinite(energy) or energy<=0:raise NetworkError('União: energia inválida.')
                    work_error=abs(internal_work-energy)/energy
                    if max(residual,nodal,fixed_error,work_error)>1e-7 or not np.all(np.isfinite(q)) or energy<=0:raise NetworkError('União: resposta ou equilíbrio inválido.')
                    cases.append(dict(port=name,mode=mode,residual=residual,nodal_residual=nodal,fixed_residual=fixed_error,energy_kNm=energy,internal_work_kNm=internal_work,work_error=work_error))
        finally:ops.wipe()
    C=np.asarray(cols).T;scale=np.sqrt(np.outer(np.diag(C),np.diag(C)));norm=C/scale;rec=float(np.max(abs(norm-norm.T)));eig=float(np.linalg.eigvalsh((norm+norm.T)/2).min())
    if rec>1e-7 or eig<=0:raise NetworkError('União: flexibilidade não recíproca ou não positiva.')
    return dict(fixed_port=fixed_port,ports=names,parameters=dict(height=height,E_MPa=E_MPa,nu=nu),mesh=audit,formulation=formulation,cases=cases,compliance=C.tolist(),reciprocity_error=rec,min_normalized_eigenvalue=eig,design_eligible=False)


def assess_union_series(rows,tolerance=.05):
    if len(rows)<3 or not isfinite(tolerance) or not 0<tolerance<1:raise NetworkError('União: série insuficiente.')
    transitions=[]
    n=6*len(rows[0]['ports']);seen=set()
    for r in rows:
        C=np.asarray(r['compliance'],float)
        if C.shape!=(n,n) or not np.all(np.isfinite(C)) or np.any(np.diag(C)<=0):
            raise NetworkError('União: flexibilidade inválida.')
        norm=C/np.sqrt(np.outer(np.diag(C),np.diag(C)))
        if np.max(abs(norm-norm.T))>1e-7 or np.linalg.eigvalsh((norm+norm.T)/2).min()<=0 or r['mesh']['mesh_sha256'] in seen:
            raise NetworkError('União: flexibilidade ou identidade de malha inválida.')
        seen.add(r['mesh']['mesh_sha256'])
    for a,b in zip(rows,rows[1:]):
        if a.get('formulation','ShellMITC4')!=b.get('formulation','ShellMITC4') or any(a[k]!=b[k] for k in ('fixed_port','ports','parameters')) or a['mesh']['geometry_sha256']!=b['mesh']['geometry_sha256'] or abs(a['mesh']['area_m2']-b['mesh']['area_m2'])>1e-8 or abs(a['mesh']['overlap_removed_m2']-b['mesh']['overlap_removed_m2'])>1e-8 or not b['mesh']['max_edge_m']<a['mesh']['max_edge_m'] or not b['mesh']['elements']>a['mesh']['elements']:
            raise NetworkError('União: refinamento/propriedades não comparáveis.')
        A=np.asarray(a['compliance']);B=np.asarray(b['compliance']);e=abs(B-A)/np.sqrt(np.outer(np.diag(A),np.diag(A)))
        transitions.append(dict(max_error=float(e.max()),passed=bool(e.max()<=tolerance)))
    return dict(transitions=transitions,two_stable_transitions=all(t['passed'] for t in transitions[-2:]),tolerance=tolerance,design_eligible=False,mesh_recommended=False)
