"""Six-component, plane-section shell equilibrium witness (EC2-based trial).

No P99, no independently mixed extrema. N positive tension; M positive top
 tension. Actual four steel levels; compression-only concrete spectral law,
 tensile steel only; conservative net concrete width in bar bands. No
 biaxial confinement enhancement, transverse shear, D regions or adoption.
 A converged witness is conditional on the constitutive idealisation and
 detailing; a numerical failure is NOT proof of insufficient resistance.
"""
from dataclasses import dataclass
from math import sqrt, radians
from functools import lru_cache
import numpy as np
from .foundation import concrete_properties
from .individual_common_design import _base
from .individual_plate_design import FACES

ROOT2=sqrt(2.)
SCOPE=('ELU Nxx/Nyy/Nxy/Mxx/Myy/Mxy concomitantes; secções planas e betão '
       'fendilhado sem tração, compressão principal limitada a nu*fcd, aço '
       'apenas à tração em quatro níveis reais. Testemunho numérico condicional; '
       'não qualifica interação V, regiões D, ancoragem ou adoção.')
POLICY='SHELL_NM_6_COMPATIBLE_1'

@dataclass(frozen=True)
class ShellSection:
    h: float                  # mm
    z: tuple                  # normalized z, Xinf Xsup Yinf Ysup
    area: tuple               # mm2/m
    diameter: tuple
    spacing: tuple
    fcd: float
    fyd: float
    nu: float
    core_bounds: tuple | None = None  # normalized open interval reserved for shear

    @classmethod
    def from_faces(cls,h,faces,materials):
        if set(faces)!=set(FACES):raise ValueError('Inventário de faces incompleto.')
        rows=[faces[f] for f in FACES];a=[_base(r,h) for r in rows]
        if any(v is None or not r.get('candidate_cage_compatible') for r,v in zip(rows,a)):
            return None
        cp=concrete_properties(materials)
        z=tuple(sign*(2*v['d_mm']/h-1) for sign,v in zip((-1,1,-1,1),a))
        return cls(h,z,tuple(v['As_mm2_m'] for v in a),tuple(v['diameter_mm'] for v in a),tuple(v['spacing_mm'] for v in a),cp['fcd'],cp['fyd'],.6*(1-materials.fck/250.))

    def __post_init__(self):
        if any(len(x)!=4 for x in (self.z,self.area,self.diameter,self.spacing)):
            raise ValueError('Quatro níveis reais de aço necessários.')
        if not np.isfinite([self.h,self.fcd,self.fyd,self.nu,*self.z,*self.area,*self.diameter,*self.spacing]).all() or min(self.h,self.fcd,self.fyd,self.nu)<=0 or self.nu>1:
            raise ValueError('Secção/material inválido.')
        if not (self.z[0]<0<self.z[1] and self.z[2]<0<self.z[3]):raise ValueError('Camadas fora das faces correspondentes.')
        if any(a<=0 or p<=0 or s<=p or abs(z)+p/self.h>=1 for a,p,s,z in zip(self.area,self.diameter,self.spacing,self.z)):
            raise ValueError('Armadura fora da secção ou espaçamento inválido.')
        if any(abs(a-np.pi*p*p/4*1000/s)>max(1e-6,1e-7*a) for a,p,s in zip(self.area,self.diameter,self.spacing)):
            raise ValueError('Área de aço não coincide com o catálogo geométrico.')
        if self.core_bounds is not None:
            if len(self.core_bounds)!=2:raise ValueError('Núcleo de corte inválido.')
            a,b=self.core_bounds
            if not np.isfinite([a,b]).all() or not -1<a<0<b<1:raise ValueError('Núcleo de corte sem duas capas positivas.')
            for z,d in zip(self.z,self.diameter):
                if z<0 and z+d/self.h>a+1e-10 or z>0 and z-d/self.h<b-1e-10:raise ValueError('Núcleo de corte invade armadura longitudinal.')
        # Orthogonal layers must not overlap through thickness (touch allowed).
        for i,j in ((0,2),(1,3)):
            if abs(self.z[i]-self.z[j])*self.h/2+1e-7<(self.diameter[i]+self.diameter[j])/2:
                raise ValueError('Sobreposição de camadas ortogonais.')

    @lru_cache(maxsize=256)
    def quadrature(self,order):
        # A constant lower bound on net concrete area in each bar band:
        # chord width <= phi; the union of holes is <= sum(phi/s).
        bands=[(z-d/self.h,z+d/self.h,d/s) for z,d,s in zip(self.z,self.diameter,self.spacing)]
        edges=sorted({-1.,1.,*(x for a,b,_ in bands for x in (a,b)),*(self.core_bounds or ())})
        q,w=np.polynomial.legendre.leggauss(order);zs=[];ws=[]
        for a,b in zip(edges,edges[1:]):
            if b-a<1e-12:continue
            m=(a+b)/2;net=1-sum(r for lo,hi,r in bands if lo<m<hi)
            if net<=0:raise ValueError('Largura líquida não positiva.')
            if self.core_bounds and self.core_bounds[0]<m<self.core_bounds[1]:net=0.
            zs.extend(m+(b-a)*q/2);ws.extend(w*(b-a)*self.h/4*net)
        return np.asarray(zs),np.asarray(ws)


def local_vectors(v,angle_deg):
    v=np.asarray(v,float)
    if v.ndim!=2 or v.shape[1]<6 or not np.isfinite(v).all() or not np.isfinite(angle_deg):raise ValueError('Campo N/M inválido.')
    c,s=np.cos(radians(angle_deg)),np.sin(radians(angle_deg));out=[]
    for i in (0,3):
        x,y,t=v[:,i:i+3].T
        out.extend((x*c*c+y*s*s+2*t*c*s,x*s*s+y*c*c-2*t*c*s,(y-x)*c*s+t*(c*c-s*s)))
    return np.column_stack(out)


def target(v,section):
    v=np.asarray(v,float)
    if v.ndim!=2 or v.shape[1]!=6 or not np.isfinite(v).all():raise ValueError('Seis componentes finitas necessárias.')
    return v*np.array([1,1,ROOT2,2000/section.h,2000/section.h,ROOT2*2000/section.h])


def physical(v,section):
    return v/np.array([1,1,ROOT2,2000/section.h,2000/section.h,ROOT2*2000/section.h])


def eig(e):
    mid=(e[...,0]+e[...,1])/2;dif=(e[...,0]-e[...,1])/2;sh=e[...,2]/ROOT2
    rad=np.hypot(dif,sh)
    # p is projector onto largest principal strain in Mandel coordinates.
    co=np.divide(dif,rad,out=np.ones_like(rad),where=rad>1e-14)
    si=np.divide(sh,rad,out=np.zeros_like(rad),where=rad>1e-14)
    p=np.stack(((1+co)/2,(1-co)/2,si/ROOT2),axis=-1)
    return mid+rad,mid-rad,p


def _concrete(e,fc,tangent):
    ep,em,p=eig(e);m=np.array([1.,1.,0.])-p
    def law(x):
        t=np.clip(-x,0,1);return -fc*t*(2-t),np.where((x>=-1)&(x<=0),2*fc*(1-t),0.)
    sp,dp=law(ep);sm,dm=law(em);s=sp[...,None]*p+sm[...,None]*m
    if not tangent:return s
    a=p[...,None]*p[...,None,:];b=m[...,None]*m[...,None,:]
    cross=np.divide(sp-sm,ep-em,out=(dp+dm)/2,where=ep-em>1e-12)
    return s,dp[...,None,None]*a+dm[...,None,None]*b+cross[...,None,None]*(np.eye(3)-a-b)


def _roots(q,threshold):
    # det(E(z)-threshold I)=0 at constitutive branch changes. Invalid
    # roots go to the left endpoint (zero-length interval, no contribution).
    x,y,t,k,l,r=q.T; x=x-threshold;y=y-threshold
    a=k*l-r*r/2;b=x*l+y*k-t*r;c=x*y-t*t/2
    scale=np.maximum(1e-30,np.maximum(abs(a),np.maximum(abs(b),abs(c))))
    lin=abs(a)<1e-13*scale;disc=b*b-4*a*c
    good=(~lin)&(disc>=0);sq=np.sqrt(np.maximum(disc,0));v=-.5*(b+np.copysign(sq,b))
    r1=np.divide(v,a,out=np.full_like(a,-1),where=good)
    r2=np.divide(c,v,out=np.full_like(a,-1),where=good&(abs(v)>1e-30))
    r1=np.where(lin&(abs(b)>1e-13*scale),np.divide(-c,b,out=np.full_like(b,-1),where=abs(b)>1e-30),r1)
    # If det is identically zero, one principal stays on the threshold;
    # the other can still cross it where the trace is 2*threshold.
    # Adding the trace root generally is harmless (extra integration split).
    rt=np.divide(-(x+y),k+l,out=np.full_like(a,-1),where=abs(k+l)>1e-30)
    return np.clip(np.c_[r1,r2,rt],-1.,1.)

@lru_cache(maxsize=32)
def _legendre(order):return np.polynomial.legendre.leggauss(order)

def _adaptive_quadrature(q,section,order):
    bands=[(z-d/section.h,z+d/section.h,d/s) for z,d,s in zip(section.z,section.diameter,section.spacing)]
    fixed=sorted({-1.,0.,1.,*(x for a,b,_ in bands for x in (a,b)),*(section.core_bounds or ())})
    # Minimum principal gap: split around the rapid rotation of eigenspaces.
    x=(q[:,0]-q[:,1])/2;y=q[:,2]/ROOT2;a=(q[:,3]-q[:,4])/2;b=q[:,5]/ROOT2;den=a*a+b*b
    zm=np.divide(-(x*a+y*b),den,out=np.full_like(x,-1.),where=den>1e-30)
    width=np.divide(np.hypot(x+a*zm,y+b*zm),np.sqrt(den),out=np.zeros_like(x),where=den>1e-30)
    transition=np.clip(np.c_[zm-4*width,zm-width,zm,zm+width,zm+4*width],-1.,1.)
    edges=np.sort(np.c_[np.broadcast_to(fixed,(len(q),len(fixed))),_roots(q,0.),_roots(q,-1.),transition],axis=1)
    mid=(edges[:,1:]+edges[:,:-1])/2;half=(edges[:,1:]-edges[:,:-1])/2;net=np.ones_like(mid)
    for a,b,r in bands:net-=r*((mid>a)&(mid<b))
    if np.any(net<=0):raise ValueError('Largura líquida não positiva.')
    if section.core_bounds:
        a,b=section.core_bounds;net=np.where((mid>a)&(mid<b),0.,net)
    gp,gw=_legendre(order)
    z=(mid[:,:,None]+half[:,:,None]*gp).reshape(len(q),-1)
    w=(half[:,:,None]*net[:,:,None]*(section.h/2)*gw).reshape(len(q),-1)
    return z,w


def section_response(q,section,order=4,*,tangent=False,quadrature=None,adaptive=True):
    """Normalized strain e/0.002, curvature scaled to outer fibre. Returns
    Mandel force and moment/zscale (kN/m); exact equilibrium checked separately.
    Principal strain branch changes split the quadrature support exactly.
    """
    q=np.asarray(q,float)
    if q.ndim!=2 or q.shape[1]!=6 or not np.isfinite(q).all():raise ValueError('Deformações generalizadas inválidas.')
    if adaptive:z,w=_adaptive_quadrature(q,section,order)
    else:
        z,w=quadrature if quadrature is not None else section.quadrature(order)
        z=np.broadcast_to(z,(len(q),len(z)));w=np.broadcast_to(w,z.shape)
    e=q[:,None,:3]+z[:,:,None]*q[:,None,3:]
    r=_concrete(e,section.nu*section.fcd,tangent)
    s=r[0] if tangent else r
    f=np.c_[np.einsum('nzi,nz->ni',s,w),np.einsum('nzi,nz->ni',s,w*z)]
    if tangent:
        k=r[1];k0=np.einsum('nzij,nz->nij',k,w);k1=np.einsum('nzij,nz->nij',k,w*z);k2=np.einsum('nzij,nz->nij',k,w*z*z)
        K=np.concatenate((np.concatenate((k0,k1),axis=2),np.concatenate((k1,k2),axis=2)),axis=1)
    for i,(zz,a) in enumerate(zip(section.z,section.area)):
        j=i//2;v=np.zeros(6);v[j]=1;v[j+3]=zz
        es=q@v;st=np.clip(400*es,0,section.fyd);f+=st[:,None]*v[None,:]*(a/1000)
        if tangent:K+=np.where((es>=0)&(400*es<=section.fyd),400*a/1000,0.)[:,None,None]*np.outer(v,v)
    return (f,K) if tangent else f


def _energy(q,section,order):
    z,w=_adaptive_quadrature(q,section,order);p,m,_=eig(q[:,None,:3]+z[:,:,None]*q[:,None,3:]);fc=section.nu*section.fcd
    def density(e):
        t=np.maximum(-e,0.);u=np.minimum(t,1.);return fc*(u*u-u*u*u/3+np.maximum(t-1.,0.))
    E=np.sum(w*(density(p)+density(m)),axis=1)
    for i,(zz,a) in enumerate(zip(section.z,section.area)):
        j=i//2;e=np.maximum(q[:,j]+zz*q[:,j+3],0.);lim=section.fyd/400;u=np.minimum(e,lim);E+=a/1000*(200*u*u+section.fyd*np.maximum(e-lim,0.))
    return E


def _domain(q):
    # EC2 compression limit 3.5 per mille; two conservative interior pivots
    # at 3h/7 from each face bound compression at 2 per mille.
    e=np.stack((q[:,:3]-q[:,3:],q[:,:3]+q[:,3:]),axis=1)
    p,m,_=eig(e);pc=np.minimum(m[:,0],m[:,1]);pt=np.maximum(p[:,0],p[:,1]);pi=np.minimum(eig(q[:,:3]-q[:,3:]/7)[1],eig(q[:,:3]+q[:,3:]/7)[1])
    # 10 per mille tension is an explicit methodological domain, not epsilon_uk.
    return (pc>=-1.75-1e-8)&(pi>=-1.-1e-8)&(pt<=5.+1e-8),pc*.002,pi*.002,pt*.002


def upper_bound(work,section):
    """Optimistic full gross concrete, steel +/-fyd; convex trapezoid upper
    bound of virtual-work support. If exceeded, infeasible even for this
    enlarged UNCONFINED stress domain (not merely solver nonconvergence)."""
    q=np.asarray(work,float);z=np.linspace(-1,1,9);w=np.full(9,section.h/8);w[[0,-1]]*=.5
    p,m,_=eig(q[:,None,:3]+z[None,:,None]*q[:,None,3:]);out=section.fcd*((np.maximum(-p,0)+np.maximum(-m,0))@w)
    for i,(zz,a) in enumerate(zip(section.z,section.area)):
        j=i//2;out+=section.fyd*a/1000*abs(q[:,j]+zz*q[:,j+3])
    return out


def _outside(T,section):
    # Axis directions, tensile face separating planes and target direction.
    q0=list(np.eye(6))+list(-np.eye(6))
    for j in (0,1):
        for zz in (section.z[2*j],section.z[2*j+1]):
            x=np.zeros(6);x[j]=1;x[j+3]=-1/zz;q0.append(x)
    q=np.array(q0);bounds=upper_bound(q,section)
    excess=np.max(T@q.T-bounds,axis=1)
    unit=T/np.maximum(np.linalg.norm(T,axis=1,keepdims=True),1e-12)
    excess=np.maximum(excess,np.einsum('ij,ij->i',T,unit)-upper_bound(unit,section))
    return excess>np.maximum(1e-5,1e-8*np.linalg.norm(T,axis=1)),np.maximum(excess,0.)


def _iterate(T,section,order,initial=None,max_iter=70):
    n=len(T);scale=np.maximum(1.,np.max(abs(T),axis=1));tol=1e-5+2e-7*scale
    q=np.zeros((n,6)) if initial is None else initial.copy()
    if initial is None:
        z,w=section.quadrature(order);fc=section.nu*section.fcd;K=np.kron(np.array([[w.sum(),w@z],[w@z,w@(z*z)]]),np.eye(3))*2*fc
        for i,(zz,a) in enumerate(zip(section.z,section.area)):
            j=i//2;v=np.zeros(6);v[j]=1;v[j+3]=zz;K+=400*a/1000*np.outer(v,v)
        q=T@np.linalg.inv(K).T
    converged=np.zeros(n,bool);stalled=np.zeros(n,bool);damp=np.full(n,1e-5);stiffness=section.fcd*section.h
    for _ in range(max_iter):
        ix=np.flatnonzero(~(converged|stalled))
        if not len(ix):break
        a=q[ix];f,K=section_response(a,section,order=order,tangent=True);r=T[ix]-f;err=np.max(abs(r),axis=1);ok=err<=tol[ix];converged[ix[ok]]=True
        ix=ix[~ok];a=a[~ok];K=K[~ok]/stiffness;r=r[~ok]/stiffness
        if not len(ix):continue
        base=np.einsum('ij,ij->i',r,r);H=K.swapaxes(1,2)@K;g=np.einsum('nji,nj->ni',K,r);accepted=np.zeros(len(ix),bool)
        for k in range(12):
            j=np.flatnonzero(~accepted)
            if not len(j):break
            step=np.linalg.solve(H[j]+damp[ix[j],None,None]*np.eye(6),g[j,:,None])[...,0]
            step/=np.maximum(1.,np.max(abs(step),axis=1,keepdims=True)/.75)
            trial=a[j]+step;diff=(T[ix[j]]-section_response(trial,section,order=order))/stiffness
            good=np.einsum('ij,ij->i',diff,diff)<base[j]*(1-1e-12)
            q[ix[j[good]]]=trial[good];accepted[j[good]]=True
            damp[ix[j[good]]]=np.maximum(1e-14,damp[ix[j[good]]]*.2)
            damp[ix[j[~good]]]=np.minimum(1e4,damp[ix[j[~good]]]*10)
        # With a fully tensile trial concrete has no shear tangent. Convex
        # energy descent can cross this flat branch. Never force equilibrium.
        j=np.flatnonzero(~accepted)
        if len(j):
            rv=r[j];step=rv/np.maximum(np.max(abs(rv),axis=1,keepdims=True),1e-30)*.25
            e0=_energy(a[j],section,order)-np.einsum('ij,ij->i',T[ix[j]],a[j]);descent=np.einsum('ij,ij->i',rv,step)*stiffness
            for k in range(16):
                jj=np.flatnonzero(~accepted[j]);
                if not len(jj):break
                trial=a[j[jj]]+step[jj]*(.5**k);val=_energy(trial,section,order)-np.einsum('ij,ij->i',T[ix[j[jj]]],trial)
                good=val<=e0[jj]-1e-4*(.5**k)*descent[jj];sel=j[jj[good]];q[ix[sel]]=trial[good];accepted[sel]=True;damp[ix[sel]]=1e-5
        stalled[ix[~accepted]]=True;stalled[ix[np.max(abs(q[ix]),axis=1)>15.]]=True
    residual=section_response(q,section,order=order)-T
    return q,np.max(abs(residual),axis=1)<=tol

def check_batch(v,section,*,chunk=128):
    """Complete classification. Witnesses verified with independent denser
    quadrature; no adverse state inferred solely from nonconvergence."""
    T=target(v,section);n=len(T);q=np.zeros_like(T);res=np.full(n,np.nan);status=np.full(n,'NÃO DEMONSTRADO — SOLVER',dtype='<U64');outside,excess=_outside(T,section);status[outside]='FORA DO LIMITE SUPERIOR N–M'
    for start in range(0,n,chunk):
        i=np.arange(start,min(start+chunk,n));i=i[~outside[i]]
        if not len(i):continue
        x,ok=_iterate(T[i],section,4)
        tol=2e-5+4e-7*np.maximum(1,np.max(abs(T[i]),axis=1))
        # Unsuccessful low-order iterates are not final. Retry near-domain
        # candidates on denser quadrature, regardless of earlier convergence.
        for order,verify in ((8,16),(16,32),(32,64)):
            r=section_response(x,section,order=verify)-T[i]
            need=(np.max(abs(r),axis=1)>tol)&(np.max(abs(x),axis=1)<=7.)
            if not need.any():break
            x[need],_=_iterate(T[i[need]],section,order,initial=x[need],max_iter=40)
        r=section_response(x,section,order=64)-T[i];er=np.max(abs(r),axis=1);res[i]=er;q[i]=x
        valid=er<=tol;domain,*_= _domain(x)
        status[i[valid&~domain]]='NÃO DEMONSTRADO — DOMÍNIO DE EXTENSÕES'
        status[i[valid&domain]]='EQUILÍBRIO N–M SATISFEITO — CONDICIONAL'
    domain,ec,pivot,et=_domain(q)
    return dict(status=status,q=q,residual_normalized_kN_m=res,bound_excess=excess,min_concrete_strain=ec,pivot_strain=pivot,max_tensile_strain=et,design_eligible=False)

SAT='EQUILÍBRIO N–M SATISFEITO — CONDICIONAL'
OUT='FORA DO LIMITE SUPERIOR N–M'
SOLVER='NÃO DEMONSTRADO — SOLVER'
DOMAIN='NÃO DEMONSTRADO — DOMÍNIO DE EXTENSÕES'


def audit_shell_zone(zone,weighted_rows,member,faces,materials,case,kind,*,samples=None):
    """One record per zone/member/case, never sum the common alternatives."""
    if kind!='ELU':return None
    from .individual_field_nm import _samples
    area,tags,gpids,v=samples if samples is not None else _samples(zone,weighted_rows,member)
    n=len(v);r=dict(zone=zone['id'],physical=zone['physical'],element=member['name'],case=case,kind=kind,area_m2=area,samples=n,mean_samples=len(weighted_rows),gauss_samples=4*len(weighted_rows),satisfied=0,outside_upper_bound=0,solver_not_demonstrated=0,strain_domain_not_demonstrated=0,not_evaluable=0,design_eligible=False,adopted=False,scope=SCOPE,policy=POLICY)
    from .annex_f import half_layer_checks, SCOPE as f_scope, POLICY as f_policy
    r.update(annex_f_scope=f_scope,annex_f_policy=f_policy,annex_f_checked=0,annex_f_satisfied=0,annex_f_not_demonstrated=0)
    try:
        if not 12<=materials.fck<=50:raise ValueError('Betão fora do domínio C12–C50 do modelo de extensões.')
        section=ShellSection.from_faces(member['h']*1000,faces,materials)
        if section is None:raise ValueError('Gaiola completa e geometricamente compatível indisponível.')
    except (ValueError,TypeError,KeyError,ArithmeticError) as exc:
        return dict(r,not_evaluable=n,reason=str(exc),status='NÃO AVALIÁVEL')
    local=local_vectors(v,member.get('angle_deg',0.));s=check_batch(local,section);st=s['status']
    keys={SAT:'satisfied',OUT:'outside_upper_bound',SOLVER:'solver_not_demonstrated',DOMAIN:'strain_domain_not_demonstrated'}
    if not set(st)<=set(keys):raise ValueError('Estado de interação desconhecido.')
    sat=st==SAT; r['annex_f_checked']=int(sat.sum())
    if sat.any():
        indices=np.flatnonzero(sat); fv=half_layer_checks(s['q'][indices],section); ok=fv['satisfied'];r['annex_f_satisfied']=int(ok.sum());r['annex_f_not_demonstrated']=int((~ok).sum())
        if (~ok).any():
            j=int(np.flatnonzero(~ok)[0]);i=int(indices[j]);r['annex_f_example']=dict(tag=tags[i],gauss_index=None if gpids[i]<0 else gpids[i],global_concomitant=v[i].tolist(),local_N_M=local[i].tolist(),half_membrane=fv['membrane_resultants'][j].tolist(),half_satisfied=fv['half_satisfied'][j].tolist())
    r['section']=dict(h_mm=section.h,z_normalized=section.z,As_mm2_m=section.area,diameter_mm=section.diameter,spacing_mm=section.spacing,fcd_MPa=section.fcd,fyd_MPa=section.fyd,nu=section.nu)
    for key,field in keys.items():
        mask=st==key;r[field]=int(mask.sum())
        if not mask.any():continue
        metric=s['bound_excess'] if key==OUT else (np.maximum.reduce((-s['min_concrete_strain']/.0035,-s['pivot_strain']/.002,s['max_tensile_strain']/.010)) if key in (SAT,DOMAIN) else s['residual_normalized_kN_m'])
        i=int(np.argmax(np.where(mask,metric,-np.inf)))
        point=dict(tag=tags[i],gauss_index=None if gpids[i]<0 else gpids[i],global_concomitant=v[i].tolist(),local_N_M=local[i].tolist(),metric=float(metric[i]))
        if key!=OUT:
            q=s['q'][i];point.update(normalized_strains=q.tolist(),reconstructed_local_N_M=physical(section_response(q[None,:],section,order=64),section)[0].tolist(),residual_normalized_kN_m=float(s['residual_normalized_kN_m'][i]),min_concrete_strain=float(s['min_concrete_strain'][i]),pivot_strain=float(s['pivot_strain'][i]),max_tensile_strain=float(s['max_tensile_strain'][i]))
        r[field+'_governing']=point
    if sum(r[k] for k in (*keys.values(),'not_evaluable'))!=n:raise ValueError('População de interação divergente.')
    r['status']='LIMITE SUPERIOR EXCEDIDO' if r['outside_upper_bound'] else ('NÃO DEMONSTRADO' if r['solver_not_demonstrated'] or r['strain_domain_not_demonstrated'] or r['annex_f_not_demonstrated'] else 'COMPARAÇÃO SATISFEITA — POR VERIFICAR')
    return r
