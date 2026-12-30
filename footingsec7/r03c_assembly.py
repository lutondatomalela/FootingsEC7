"""Elastic common-top plate/beam assembly from the R03C reference.
Input geometry is already triangulated. Interfaces are physical edge-integrated
6x6 blocks, not point ties. No project names or dimensions are built in.
Units: kN, m. OpenSeesPy is used only for the element stiffness matrices.
"""
import numpy as np
import scipy.sparse as sp


def shift(z):
    D = np.eye(6)
    D[0,4], D[1,3] = z, -z
    return D


def element(points, h, kind='A', b=None, *, E, nu, iy_ratio=1.0,j_ratio=1.0):
    if type(j_ratio) not in (int,float) or not 0<j_ratio<=1 or (kind!='C' and j_ratio!=1):raise ValueError('Invalid torsion ratio')
    if type(iy_ratio) not in (int,float) or not np.isfinite(iy_ratio) or not 0 < iy_ratio <= 1 or (kind!='C' and iy_ratio!=1):
        raise ValueError('Invalid beam Iy ratio')
    import openseespy.opensees as ops
    ops.wipe()
    try:
        ops.model('basic','-ndm',3,'-ndf',6)
        for i,(x,y) in enumerate(points):
            ops.node(i+1,float(x),float(y),0.); ops.mass(i+1,*([1.]*6))
        if kind=='A':
            ops.section('ElasticMembranePlateSection',1,E,nu,h,0.)
            ops.element('ASDShellT3',1,1,2,3,1)
        elif kind=='C':
            ops.geomTransf('Linear',1,0.,0.,1.)
            u,v=sorted([b,h]); J=v*u**3*(1/3-.21*u/v*(1-u**4/(12*v**4)))
            G=E/(2*(1+nu)); A=b*h; Iy=b*h**3/12*iy_ratio; Iz=h*b**3/12
            ops.element('ElasticTimoshenkoBeam',1,1,2,E,G,A,J*j_ratio,Iy,Iz,A*5/6,A*5/6,1)
        else:
            raise ValueError('Unsupported element')
        ops.constraints('Plain'); ops.numberer('Plain'); ops.system('FullGeneral'); ops.algorithm('Linear')
        ops.integrator('GimmeMCK',1.,0.,1.); ops.analysis('Transient')
        if ops.analyze(1,0.)!=0: raise RuntimeError('Element stiffness failed')
        n=len(points)*6; K=np.array(ops.printA('-ret')).reshape(n,n)
        return (K+K.T)/2-np.eye(n)
    finally:
        ops.wipe()


def assemble(xy, fs, ar, h, beams, *, E, nu, unit_weight, fill_pressure):
    """Return S, dead and beam matrices using externally defined fill pressure.
    Beam face_xy is in the same local datum as xy; interfaces have two entries
    with node IDs (zero-based) and displacement matrices B. Beam weight is
    carried by the structure; no springs under clear-span beams in this model.
    Caller must generate, audit and qualify the mesh and interface operators.
    """
    xy,fs,ar,h,fill=np.asarray(xy,float),np.asarray(fs,int),np.asarray(ar,float),np.asarray(h,float),np.asarray(fill_pressure,float)
    N=len(xy); nd=6*N
    if (xy.ndim!=2 or xy.shape[1]!=2 or fs.ndim!=2 or fs.shape[1]!=3 or not len(fs)
            or fs.min()<0 or fs.max()>=N or ar.shape!=(len(fs),) or h.shape!=ar.shape or fill.shape!=ar.shape
            or not np.isfinite(np.r_[xy.ravel(),ar,h,fill,E,nu,unit_weight]).all()
            or min(E,unit_weight)<=0 or not -1<nu<.5 or np.any(ar<=0) or np.any(h<=0) or np.any(fill<0)):
        raise ValueError('Invalid assembly inputs')
    tri=xy[fs];cache={};values=[]
    for t,hh in zip(tri,h):
        D=np.kron(np.eye(3),shift(-hh/2));q=t-t[0];key=(hh,*np.round(q.ravel(),9));K=cache.get(key)
        if K is None:
            K=D.T@element(q,hh,E=E,nu=nu)@D;cache[key]=K
        values.append(K)
    d=(fs[:,:,None]*6+np.arange(6)).reshape(-1,18)
    S=sp.coo_matrix((np.array(values).ravel(),(np.repeat(d,18,1).ravel(),np.tile(d,(1,18)).ravel())),shape=(nd,nd)).tocsc();del values
    qdead=unit_weight*h+fill;dead=np.zeros((N,6));dead[:,2]=-np.bincount(fs.ravel(),weights=np.repeat(qdead*ar/3,3),minlength=N)
    beam_models=[]
    for b in beams:
        ends=np.asarray(b['face_xy'],float);L=float(b['clear_length']);w,hh=float(b['b']),float(b['h'])
        if (ends.shape!=(2,2) or not np.isfinite(np.r_[ends.ravel(),L,w,hh]).all() or min(L,w,hh)<=0
                or abs(np.linalg.norm(ends[1]-ends[0])-L)>1e-7 or len(b['interface'])!=2):
            raise ValueError('Invalid beam geometry')
        v=(ends[1]-ends[0])/L;T=sp.lil_matrix((12,nd))
        for i,face in enumerate(b['interface']):
            seen=set()
            for item in face['blocks']:
                node=item['node'];B=np.asarray(item['B'],float)
                if type(node)!=int or not 0<=node<N or node in seen or B.shape!=(6,6) or not np.isfinite(B).all():
                    raise ValueError('Invalid beam interface block')
                seen.add(node);T[i*6:(i+1)*6,node*6:(node+1)*6]=B
            # Reproduce all six rigid modes, including eccentric centroid.
            for j in range(6):
                uu=np.zeros((N,6));uu[:,j]=1.;target=np.eye(6)[:,j].copy()
                if j>=3:
                    th=np.eye(3)[j-3];uu[:,:3]=np.cross(th,np.c_[xy,np.zeros(N)]);target[:3]=np.cross(th,np.r_[ends[i],-hh/2])
                if np.max(abs(T[i*6:(i+1)*6]@uu.ravel()-target))>1e-7:
                    raise ValueError('Beam interface does not preserve rigid modes')
        T=T.tocsr()
        K,fd=beam_pair(ends,w,hh,E,nu,unit_weight,b)
        S=(S+T.T@sp.csr_matrix(K)@T).tocsc()
        q=unit_weight*w*hh
        added=(T.T@fd).reshape(N,6)
        if abs(added[:,2].sum()+q*L)>1e-6: raise ValueError('Beam weight not conserved')
        dead+=added;Q=np.array([[v[0],v[1],0],[-v[1],v[0],0],[0,0,1.]])
        beam_models.append((T,K,fd,Q))
    return S,dead,beam_models


def beam_pair(ends, width, height, E, nu, unit_weight, options):
    """Condense equal-length native beam segments and their gravity loads."""
    ratios=options.get('iy_segments')
    if 'iy_segments' in options:
        if ('iy_ratio' in options or not isinstance(ratios,(list,tuple))
                or not 1<=len(ratios)<=40):
            raise ValueError('Expected 1..40 Iy ratios without a uniform override')
    else:
        ratios=[options.get('iy_ratio',1.)]
    n=len(ratios)
    step=(ends[1]-ends[0])/n
    length=float(np.linalg.norm(step))
    ey=np.r_[-step[1],step[0],0.]/length
    q=unit_weight*width*height
    local=np.zeros(12)
    local[[2,8]]=-q*length/2
    local[3:6]=ey*q*length**2/12
    local[9:12]=-local[3:6]
    size=6*(n+1)
    K=np.zeros((size,size))
    f=np.zeros(size)
    for i,ratio in enumerate(ratios):
        ix=slice(i*6,i*6+12)
        K[ix,ix]+=element(np.array([[0.,0.],step]),height,'C',width,E=E,nu=nu,
                          iy_ratio=ratio,j_ratio=options.get('j_ratio',1.))
        f[ix]+=local
    if n==1:
        return K,f
    outer=np.r_[0:6,size-6:size]
    inner=np.arange(6,size-6)
    coupling=K[np.ix_(outer,inner)]
    response=np.linalg.solve(K[np.ix_(inner,inner)],np.column_stack((coupling.T,f[inner])))
    reduced=K[np.ix_(outer,outer)]-coupling@response[:,:12]
    return (reduced+reduced.T)/2,f[outer]-coupling@response[:,12]
