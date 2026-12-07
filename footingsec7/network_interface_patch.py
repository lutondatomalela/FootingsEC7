"""Six-component elastic shell/beam interface qualification, not a design model.

A conforming shell-only comparator, a shell-only comparator with rigid section
at the interface, and a disjoint shell + beam. All use the same rigid loaded
end and clamped start. Separate the effect of rigidification from the choice
of element. No soil, cracking, RC resistance or design eligibility.
"""
from math import cos, sin, radians, pi, tanh, isfinite
import numpy as np
from .foundation_network import NetworkError
from .opensees_runtime import OPENSEES_LOCK, load_opensees

MODES = ('N', 'Vy', 'Vz', 'T', 'My', 'Mz')
MODELS = ('shell_free', 'shell_rigid', 'hybrid')


def rectangle_torsion(width, height):
    """Saint-Venant J of a solid rectangular section (m^4), series solution."""
    if not all(isfinite(x) and x > 0 for x in (width, height)):
        raise NetworkError('Secção retangular inválida.')
    a, b = max(width, height), min(width, height)
    return a*b**3/3*(1-192*b/(pi**5*a)*sum(tanh(k*pi*a/(2*b))/k**5 for k in range(1, 200, 2)))


def _solve(ops, *, length, width, height, pad_ratio, nu, E, nx, ny, angle, mode, model, beam_type):
    """Unit local generalized load (kN/kNm). Return work conjugate tip DOFs."""
    c, s = cos(radians(angle)), sin(radians(angle))
    R = np.array([[c,-s,0.],[s,c,0.],[0.,0.,1.]])
    def to_local(v):
        return np.r_[R.T@v[:3], R.T@v[3:]]
    def to_global(v):
        return np.r_[R@v[:3], R@v[3:]]
    dx=length/nx; mid=nx//2; end=nx if model!='hybrid' else mid
    ys=np.linspace(-width/2,width/2,ny+1)
    if pad_ratio>1:
        # Conforming step: extension either side of central beam width.
        shoulder=width*(pad_ratio-1)/2
        nshoulder=max(1,int(np.ceil(shoulder/(width/ny))))
        ys=np.r_[np.linspace(-width*pad_ratio/2,-width/2,nshoulder+1)[:-1],ys,
                 np.linspace(width/2,width*pad_ratio/2,nshoulder+1)[1:]]
    center=int(np.argmin(abs(ys)))
    core=[j for j,y in enumerate(ys) if abs(y)<=width/2+1e-10]
    tags={}; positions={}; left=[]; cut=mid*dx
    def node(i,j):
        key=(i,j)
        if key not in tags:
            tag=len(tags)+1; tags[key]=tag
            p=np.array([i*dx,ys[j],0.]);positions[tag]=p
            ops.node(tag,*(R@p))
            if i==0:ops.fix(tag,1,1,1,1,1,1)
        return tags[key]
    ops.wipe();ops.model('basic','-ndm',3,'-ndf',6)
    ops.section('ElasticMembranePlateSection',1,E,nu,height,0.)
    ntag=100000
    for i in range(end):
        js=list(range(len(ys))) if i<mid else core
        for j,k in zip(js,js[1:]):
            ids=[node(i,j),node(i+1,j),node(i+1,k),node(i,k)]
            ntag+=1;ops.element('ShellMITC4',ntag,*ids,1)
            if i==mid-1:left.append((ntag,ids))
    def rigid_section(i):
        for j in core:
            if j!=center:ops.rigidLink('beam',node(i,center),node(i,j))
    if model!='shell_free':rigid_section(mid)
    if model=='hybrid':
        ops.geomTransf('Linear',1,0.,0.,1.)
        A=width*height;G=E/(2*(1+nu));Iy=width*height**3/12;Iz=height*width**3/12;J=rectangle_torsion(width,height)
        if beam_type=='timoshenko':
            ops.element('ElasticTimoshenkoBeam',900000,node(mid,center),node(nx,center),E,G,A,J,Iy,Iz,5*A/6,5*A/6,1)
        else:ops.element('elasticBeamColumn',900000,node(mid,center),node(nx,center),A,E,G,J,Iy,Iz,1)
    else:rigid_section(nx)
    tip=node(nx,center);f=np.zeros(6);f[MODES.index(mode)]=1.
    ops.timeSeries('Linear',1);ops.pattern('Plain',1,1);ops.load(tip,*to_global(f))
    ops.constraints('Transformation');ops.numberer('RCM');ops.system('UmfPack');ops.algorithm('Linear');ops.integrator('LoadControl',1.);ops.analysis('Static')
    if ops.analyze(1)!=0:raise NetworkError('Interface: falha de resolução OpenSees.')
    q=to_local(np.array(ops.nodeDisp(tip)));ops.reactions()
    def accumulate(result,v,p):
        result[:3]+=v[:3];result[3:]+=v[3:]+np.cross(p,v[:3])
    root=np.zeros(6)
    for (i,j),tag in tags.items():
        if i==0:accumulate(root,to_local(np.array(ops.nodeReaction(tag))),positions[tag])
    expected_root=f.copy();expected_root[3:]+=np.cross([length,0,0],f[:3])
    # Sum resisting forces of all left-side shell elements at the cut;
    # include shoulder nodes, even when outside the beam footprint.
    interface=np.zeros(6)
    for tag,ids in left:
        ef=np.asarray(ops.eleForce(tag)).reshape(4,6)
        for nd,v in zip(ids,ef):
            p=positions[nd]
            if abs(p[0]-cut)<1e-10:
                accumulate(interface,to_local(v),p-np.array([cut,0.,0.]))
    expected_cut=f.copy();expected_cut[3:]+=np.cross([length-cut,0,0],f[:3])
    residual=max(float(np.max(abs(root+expected_root))),float(np.max(abs(interface-expected_cut))))
    if not np.all(np.isfinite(q)) or q[MODES.index(mode)]<=0 or residual>1e-7*max(1.,length):
        raise NetworkError(f'Interface: resposta/fecho inválido ({model}, {mode}, {residual}).')
    return dict(q=q.tolist(),energy_kNm=float(q[MODES.index(mode)]/2),root=root.tolist(),cut=interface.tolist(),residual=residual)


def six_mode_patch(*, length=4., width=.4, height=.1, pad_ratio=1., nu=.2, E_MPa=32000., nx=16, ny=4, angle=0., beam_type='timoshenko'):
    """Run 18 real solves, compare 6x6 compliance and statics.

    Angle rotates the whole geometry in global axes (objectivity check), not
    a skewed physical interface. ny counts divisions over the beam width.
    Errors are numerical diagnostics, never design eligibility.
    """
    if not all(isfinite(v) and v>0 for v in (length,width,height,E_MPa)) or not isfinite(nu) or not 0<=nu<.5 or not isfinite(pad_ratio) or pad_ratio<1 or pad_ratio>4 or not isfinite(angle) or any(type(n) is not int or n<2 or n%2 for n in (nx,ny)) or nx>128 or ny>32 or beam_type not in ('timoshenko','euler'):
        raise NetworkError('Interface: parâmetros inválidos.')
    args=dict(length=length,width=width,height=height,pad_ratio=pad_ratio,nu=nu,E=E_MPa*1000,nx=nx,ny=ny,angle=angle,beam_type=beam_type)
    ops=load_opensees();out={}
    with OPENSEES_LOCK:
        try:
            for model in MODELS:
                cases={mode:_solve(ops,**args,mode=mode,model=model) for mode in MODES}
                C=np.array([cases[mode]['q'] for mode in MODES]).T
                # Nondimensionalize rotations with characteristic length so
                # reciprocity and positive definiteness are checked coherently.
                D=np.diag([1.,1.,1.,length,length,length]);S=D@C@D
                diag=np.sqrt(np.diag(S));norm=S/np.outer(diag,diag)
                reciprocity=float(np.max(abs(norm-norm.T)))
                mineig=float(np.min(np.linalg.eigvalsh((norm+norm.T)/2)))
                if reciprocity>1e-7 or mineig<=0:raise NetworkError('Interface: matriz de flexibilidade inválida.')
                out[model]=dict(cases=cases,compliance=C.tolist(),reciprocity_error=reciprocity,min_normalized_eigenvalue=mineig)
        finally:ops.wipe()
    ref=np.diag(out['shell_free']['compliance']);rigid=np.diag(out['shell_rigid']['compliance']);hybrid=np.diag(out['hybrid']['compliance'])
    return dict(parameters=args,models=out,comparison={mode:dict(rigid_vs_free=float(rigid[i]/ref[i]-1),hybrid_vs_rigid=float(hybrid[i]/rigid[i]-1),hybrid_vs_free=float(hybrid[i]/ref[i]-1)) for i,mode in enumerate(MODES)},design_eligible=False)


def assess_patch_series(series, tolerance=.05):
    """Two successive refinements; full compliance comparison (not only diagonal).

    Compare C_ij against sqrt(C_ii C_jj) of the reference (Cauchy scale).
    This avoids division by near-zero off-diagonal terms and preserves coupling.
    Require all three models to converge AND hybrid to agree with the shell
    reference. The tolerance is internal, not an EC2 criterion. Never grants
    design eligibility or a production mesh recommendation.
    """
    if len(series)<3 or not isfinite(tolerance) or not 0<tolerance<1:
        raise NetworkError('Série: pelo menos três malhas e tolerância válida.')
    def matrix(r, name):
        a=np.asarray(r['models'][name]['compliance'],dtype=float)
        if a.shape!=(6,6) or not np.all(np.isfinite(a)) or np.any(np.diag(a)<=0):
            raise NetworkError('Série: flexibilidade inválida.')
        return a
    def compare(a,b):
        scale=np.sqrt(np.outer(np.diag(a),np.diag(a)))
        e=abs(b-a)/scale
        return dict(max_error=float(e.max()),diagonal_errors={mode:float(e[i,i]) for i,mode in enumerate(MODES)},passed=bool(e.max()<=tolerance))
    params=series[0]['parameters'];previous=None;transitions=[]
    for r in series:
        p=r['parameters']
        if {k:v for k,v in p.items() if k not in ('nx','ny')}!={k:v for k,v in params.items() if k not in ('nx','ny')}:
            raise NetworkError('Série: alteração das propriedades físicas.')
        if previous is not None:
            if any(p[k]<=previous['parameters'][k] for k in ('nx','ny')):
                raise NetworkError('Série: refinamento não crescente nos dois eixos.')
            transitions.append(dict(from_mesh=[previous['parameters']['nx'],previous['parameters']['ny']],to_mesh=[p['nx'],p['ny']],models={name:compare(matrix(previous,name),matrix(r,name)) for name in MODELS}))
        previous=r
    last=series[-1];agreements={name:compare(matrix(last,'shell_free'),matrix(last,name)) for name in ('shell_rigid','hybrid')}
    stable=all(v['passed'] for t in transitions[-2:] for v in t['models'].values())
    return dict(tolerance=tolerance,transitions=transitions,last_agreement=agreements,two_stable_transitions=stable,patch_agreement=stable and all(x['passed'] for x in agreements.values()),design_eligible=False,mesh_recommended=False)


def audit_center_cut(pad_polygon, *, origin, direction, width, length):
    """Plan geometry only: can a perpendicular beam cut partition a plate?

    Compare the beam rectangle from the nominal node to an exterior station
    with the actual pad polygon. A centerline exit is NOT a valid material
    partition when overlap beyond it or missing plate before it exists.
    Requires a single connected intersection of the centerline, starting at
    the origin, and an exterior final station across the entire width.
    """
    from shapely.geometry import Polygon, LineString, Point, box
    if not all(isfinite(x) and x>0 for x in (width,length)):
        raise NetworkError('Corte: dimensões inválidas.')
    p=np.asarray(origin,dtype=float);u=np.asarray(direction,dtype=float)
    if p.shape!=(2,) or u.shape!=(2,) or not np.all(np.isfinite(p)) or not np.all(np.isfinite(u)) or np.linalg.norm(u)<1e-12:
        raise NetworkError('Corte: origem/direção inválida.')
    u=u/np.linalg.norm(u);v=np.array([-u[1],u[0]])
    pts=np.asarray(pad_polygon,dtype=float)
    if pts.ndim!=2 or pts.shape[1]!=2 or not np.all(np.isfinite(pts)):
        raise NetworkError('Corte: polígono inválido.')
    poly=Polygon(np.c_[(pts-p)@u,(pts-p)@v]);tol=1e-8
    if not poly.is_valid or poly.area<=tol or not poly.covers(Point(0,0)):
        raise NetworkError('Corte: origem fora da placa ou polígono inválido.')
    line=poly.intersection(LineString([(0,0),(length,0)]))
    if line.geom_type!='LineString' or line.bounds[0]>tol or line.bounds[2]>=length-tol:
        raise NetworkError('Corte: interseção central não única ou estação não exterior.')
    x=line.bounds[2]
    if poly.intersection(LineString([(length,-width/2),(length,width/2)])).length>tol:
        raise NetworkError('Corte: estação final não exterior a toda a largura.')
    before=box(0,-width/2,x,width/2);after=box(x,-width/2,length,width/2)
    overlap=after.intersection(poly).area;gap=before.difference(poly).area
    return dict(center_exit_m=x,overlap_after_m2=overlap,gap_before_m2=gap,partition_possible=bool(max(overlap,gap)<=tol),design_eligible=False)
