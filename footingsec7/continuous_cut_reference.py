"""Independent prismatic benchmark: physically conforming solid face cut,
raw T3 flux on both sides and exact applied-wrench transport. Elastic only.
"""
import numpy as np
from .foundation_network import NetworkError
from .opensees_runtime import load_opensees,OPENSEES_LOCK
from .network_union_shell import port_loads
from .network_solid_reference import solid_port_loads
from .continuous_physical_cuts import PhysicalCutField


def reference_cut_patch(nx,ny,layers,*,L=2.4,b=.4,h=.5,E=30000.,nu=.2):
    if type(nx) is not int or nx<2 or nx%2 or type(ny) is not int or ny<1 or type(layers) is not int or layers<1 or nx*ny*layers>20000 or min(L,b,h,E)<=0 or not 0<=nu<.5:raise NetworkError('Referência de corte: parâmetros inválidos.')
    xy=np.array([(x,y) for x in np.linspace(0,L,nx+1) for y in np.linspace(-b/2,b/2,ny+1)]);n=len(xy)
    idx=lambda i,j:i*(ny+1)+j
    faces=[(idx(i,j),idx(i+1,j),idx(i+1,j+1),idx(i,j+1)) for i in range(nx) for j in range(ny)]
    fixed=[idx(0,j) for j in range(ny+1)];end=[idx(nx,j) for j in range(ny+1)];p=dict(center=np.array([L,0.]),u=np.array([1.,0.]),v=np.array([0.,1.]),width=b,nodes=end,edges=list(zip(end,end[1:])))
    m=dict(xy=xy,faces=faces,ports={'R':p});sl=port_loads(m,'R');bl=solid_port_loads(m,'R',h,layers);tri=[q for a,c,d,e in faces for q in [(a,c,d),(a,d,e)]]
    z=np.array([(*q,-h/2+k*h/layers) for k in range(layers+1) for q in xy]);br=[tuple(i+k*n for i in q)+tuple(i+(k+1)*n for i in q) for k in range(layers) for q in faces];xf=L/2;origin=np.array([xf,0.,0.]);op=load_opensees();out=[]
    with OPENSEES_LOCK:
        try:
            for k,mode in enumerate(('N','Vy','Vz','T','My','Mz')):
                op.wipe();op.model('basic','-ndm',3,'-ndf',6)
                for i,q in enumerate(xy):op.node(i+1,*q,0.)
                for i in fixed:op.fix(i+1,1,1,1,1,1,1)
                op.section('ElasticMembranePlateSection',1,E*1000,nu,h,0.)
                for i,q in enumerate(tri):op.element('ASDShellT3',i+1,*(v+1 for v in q),1)
                op.timeSeries('Linear',1);op.pattern('Plain',1,1)
                for i,f in sl.items():op.load(i+1,*f[:,k])
                op.constraints('Plain');op.numberer('RCM');op.system('UmfPack');op.algorithm('Linear');op.integrator('LoadControl',1.);op.analysis('Static')
                if op.analyze(1)!=0:raise NetworkError('Referência de corte: falha T3.')
                field=dict(raw_section_components=['p11','p22','p12','m11','m22','m12','q1','q2'],nodes=[dict(node=i+1,xy=q.tolist()) for i,q in enumerate(xy)],elements=[dict(element=i+1,nodes=[v+1 for v in q],raw_local_section_resultants=np.array(op.eleResponse(i+1,'stresses')).reshape(3,8).tolist(),global_nodal_forces=np.array(op.eleForce(i+1)).reshape(3,6).tolist()) for i,q in enumerate(tri)])
                shell=PhysicalCutField(field,h).trace([xf,-b/2],[xf,b/2],[1,0],[xf,0]);a=np.eye(6)[k];exact=a.copy();exact[3:]+=np.cross([L-xf,0.,0.],a[:3]);
                op.wipe();op.model('basic','-ndm',3,'-ndf',3)
                for i,q in enumerate(z):op.node(i+1,*q)
                for l in range(layers+1):
                    for i in fixed:op.fix(i+l*n+1,1,1,1)
                op.nDMaterial('ElasticIsotropic',1,E*1000,nu,0.)
                for i,q in enumerate(br):op.element('stdBrick',i+1,*(v+1 for v in q),1)
                op.timeSeries('Linear',1);op.pattern('Plain',1,1)
                for i,f in bl.items():op.load(i+1,*f[:,k])
                op.constraints('Plain');op.numberer('RCM');op.system('UmfPack');op.algorithm('Linear');op.integrator('LoadControl',1.);op.analysis('Static')
                if op.analyze(1)!=0:raise NetworkError('Referência de corte: falha sólido.')
                # Left and right solid subdomain boundary nodal resultants at a
                # conforming physical face, not extrapolated point stresses.
                w=np.zeros((2,6))
                for i,q in enumerate(br):
                    xyz=z[list(q)];on=np.flatnonzero(abs(xyz[:,0]-xf)<1e-10)
                    if not len(on):continue
                    side=int(xyz[:,0].mean()>xf);f=np.array(op.eleForce(i+1)).reshape(8,3)[on];r=xyz[on]-origin
                    w[side]+=(-1 if side else 1)*np.r_[f.sum(axis=0),np.cross(r,f).sum(axis=0)]
                err=float(np.max(abs(w-exact)));sherr=float(np.max(abs(np.asarray([shell['inside_wrench'],shell['outside_wrench']])-exact)))
                if err>1e-6:raise NetworkError('Referência de corte: equilíbrio sólido não demonstrado.')
                out.append(dict(mode=mode,expected=exact.tolist(),solid_inside=w[0].tolist(),solid_outside=w[1].tolist(),solid_max_error=err,shell_inside=shell['inside_wrench'],shell_outside=shell['outside_wrench'],shell_max_error=sherr,shell_jump=shell['jump'],design_eligible=False))
        finally:op.wipe()
    return dict(nx=nx,ny=ny,layers=layers,L_m=L,b_m=b,h_m=h,cut_m=xf,shell_nodes=n,shell_elements=len(tri),solid_nodes=len(z),solid_elements=len(br),cases=out,design_eligible=False)
