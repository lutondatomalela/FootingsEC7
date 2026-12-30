"""H/I reference strip resistance and cracked elastic service screening.
Units mm, MPa, kN/m, kNm/m; tension positive. Normal-strength concrete only.
This reproduces the reference, not a fully qualified EC2 shell check.
"""
from dataclasses import dataclass
from functools import lru_cache
import numpy as np


@dataclass(frozen=True)
class Material:
    fcd: float
    fyd: float
    E: float
    Es: float
    fct: float


def _inputs(h,y,As,mat):
    y,As=np.asarray(y,float),np.asarray(As,float)
    if (y.ndim!=1 or As.shape!=y.shape or not len(y) or h<=0 or np.any(y<=0) or np.any(y>=h)
            or np.any(As<0) or As[0]<=0 or As.sum()>=1000*h or not np.isfinite(np.r_[h,y,As,list(vars(mat).values())]).all()
            or min(vars(mat).values())<=0 or mat.fcd>50 or mat.fyd<.002*mat.Es):raise ValueError('Invalid reference section')
    return y,As


@lru_cache(maxsize=16,typed=True)
def _concrete_basis(h,FCD):
    """Reuse the concrete quadrature across all layouts of this depth and grade."""
    B=1000.
    x=np.r_[np.geomspace(.0001,h,1200),np.geomspace(h+1e-5,1e7,450)]
    epsc=np.where(x<=h,.0035,.002*x/(x-3*h/7));a=-epsc;b=epsc/x
    g,w=np.polynomial.legendre.leggauss(40);xc=np.minimum(x,h);z=(g[None,:]+1)*xc[:,None]/2
    eps=np.minimum(0,a[:,None]+b[:,None]*z);sc=-FCD*(1-(1-np.clip(-eps/.002,0,1))**2);wt=w[None,:]*xc[:,None]/2*B
    nc=(sc*wt).sum(1)/1000;mc=(sc*wt*(z-h/2)).sum(1)/1e6
    for values in (nc,mc,a,b):
        values.setflags(write=False)
    return nc,mc,a,b


@lru_cache(maxsize=64,typed=True)
def _strip_basis(h,axes,FCD,FYD,ES):
    """Reuse only area-independent integration for the same geometry and grades."""
    nc,mc,a,b=_concrete_basis(h,FCD)
    y=np.asarray(axes,float)
    et=a[:,None]+b[:,None]*y;st=np.clip(ES*et,-FYD,FYD)+FCD*(1-(1-np.clip(-et/.002,0,1))**2)
    st.setflags(write=False)
    return nc,mc,st


def resistance(h,y,As,mat):
    y,As=_inputs(h,y,As,mat); B=1000.;FCD,FYD,ES=mat.fcd,mat.fyd,mat.Es
    nc,mc,st=_strip_basis(h,tuple(y),FCD,FYD,ES)
    if 2<=len(y)<=4:
        # Keep the original short reduction order. Avoid forming and summing
        # two (1650, n) matrices per trial and per torsion allowance.
        arms=y-h/2
        axial=st[:,0]*As[0]
        moment=axial*arms[0]
        for j in range(1,len(y)):
            force=st[:,j]*As[j]
            axial+=force
            moment+=force*arms[j]
        N=nc+axial/1000;M=mc+moment/1e6
    else:
        N=nc+(st*As).sum(1)/1000;M=mc+(st*As*(y-h/2)).sum(1)/1e6
    comp=.002*ES
    N=np.r_[FYD*As.sum()/1000,N,-FCD*(B*h-As.sum())/1000-comp*As.sum()/1000]
    M=np.r_[FYD*np.sum(As*(y-h/2))/1e6,M,-(comp-FCD)*np.sum(As*(y-h/2))/1e6];ix=np.argsort(N)
    return N[ix],M[ix]


def interaction(h,y,As,mat,p):
    p=np.asarray(p,float)
    if p.ndim!=2 or p.shape[1]!=2 or not len(p) or not np.isfinite(p).all() or np.any(p[:,1]<0):raise ValueError('Invalid N-M demand')
    N,M=resistance(h,y,As,mat);mr=np.interp(p[:,0],N,M)
    util=p[:,1]/np.maximum(mr,1e-9);valid=(mr>=0)&(p[:,0]>=N[0])&(p[:,0]<=N[-1]);util=np.where(valid,util,np.maximum(2.,util))
    return util,mr,valid


def service(h,y,As,mat,p,qp,*,cover,spacing,phi,signed_face=False,face_layers=1):
    y,As=_inputs(h,y,As,mat);p=np.asarray(p,float);qp=np.asarray(qp,bool)
    if (p.ndim!=2 or p.shape[1]!=2 or not len(p) or qp.shape!=(len(p),) or not np.isfinite(np.r_[p.ravel(),cover,spacing,phi]).all()
            or (not signed_face and np.any(p[:,1]<0)) or min(cover,spacing,phi)<=0 or spacing<100):raise ValueError('Invalid service inputs')
    if face_layers not in (1,2,3) or (face_layers>=2 and
            (not signed_face or len(y)<=face_layers or not np.all(np.diff(y[:face_layers])<0) or y[face_layers-1]<=h/2 or np.any(As[:face_layers]<=0))):
        raise ValueError('Invalid service face layers')
    B=1000.;E,ES,FCT=mat.E,mat.Es,mat.fct
    aa,et,l,r,res=cracked_state(h,y,As,mat,p)
    sig=np.maximum(0,ES*et[:,0]);sigmax=np.maximum(0,ES*et.max(1));sigc=np.maximum(0,-E*np.minimum(aa[:,0]-.5*aa[:,1],aa[:,0]+.5*aa[:,1]))
    x=(r-l)*h;heff=np.maximum(1e-6,np.minimum(np.minimum(2.5*(cover+phi/2),(h-x)/3),h/2));rho=As[0]/(B*heff)
    e1=np.maximum(0,aa[:,0]+.5*abs(aa[:,1]));e2=np.maximum(0,aa[:,0]-.5*abs(aa[:,1]));k2=.5*(1+e2/np.maximum(e1,1e-30))
    sr=3.4*cover+.8*k2*.425*phi/rho;sr=np.where(spacing>5*(cover+phi/2),1.3*(h-x),sr);kt=np.where(qp,.4,.6)
    wk=sr*np.maximum(0,np.maximum(.6*sig/ES,(sig-kt*FCT/rho*(1+(ES/E)*rho))/ES))
    if face_layers>=2:
        # Preliminary upper estimate for multiple rows of equal bar diameter.
        # Equilibrium uses all rows. For crack spacing credit only the
        # outer steel and use the centroid depth to bound the effective area.
        # Omitting tension stiffening avoids reducing strain when rho decreases.
        sig=np.maximum(0,ES*et[:,:face_layers].max(axis=1))
        depth=h-np.average(y[:face_layers],weights=As[:face_layers])
        heff=np.maximum(1e-6,np.minimum(np.minimum(2.5*depth,(h-x)/3),h/2))
        sr=3.4*cover+.8*k2*.425*phi*B*heff/As[0]
        sr=np.where(spacing>5*(cover+phi/2),1.3*(h-x),sr)
        wk=sr*sig/ES
    if signed_face:
        sigmax=sig
        sigc=np.maximum(0,-E*(aa[:,0]+.5*aa[:,1]))
    result=dict(sigma_s=sigmax,sigma_c=sigc,wk=wk,residual=res,k2=k2,design_eligible=False)
    return result


def cracked_state(h,y,As,mat,p):
    """Signed cracked elastic strain state for a unit-width strip."""
    y,As=_inputs(h,y,As,mat)
    p=np.asarray(p,float)
    if p.ndim!=2 or p.shape[1]!=2 or not len(p) or not np.isfinite(p).all():
        raise ValueError('Invalid section actions')
    B=1000.;E,ES,FCT=mat.E,mat.Es,mat.fct;t=y/h-.5;N=p[:,0]*1000;M=p[:,1]*1e6/h;target=np.c_[N,M];A=B*h
    aa=np.c_[N/(E*A+ES*As.sum()),M/(E*A/12+ES*np.sum(As*t*t))]
    def calc(v,*,tangent=True):
        a,b=v.T;root=np.clip(-a/np.where(abs(b)>1e-20,b,1e-20),-.5,.5);l=np.where(b>=0,-.5,root);r=np.where(b>=0,root,.5);flat=abs(b)<1e-18;l=np.where(flat,-.5,l);r=np.where(flat,np.where(a<0,.5,-.5),r)
        i0=r-l;i1=(r*r-l*l)/2;i2=(r**3-l**3)/3;et=a[:,None]+b[:,None]*t;ft=ES*et-E*np.minimum(et,0)
        f=np.c_[E*A*(a*i0+b*i1)+(ft*As).sum(1),E*A*(a*i1+b*i2)+(ft*As*t).sum(1)]
        if tangent:
            kt=ES-E*(et<0)
            j00=E*A*i0+(kt*As).sum(1);j01=E*A*i1+(kt*As*t).sum(1);j11=E*A*i2+(kt*As*t*t).sum(1)
        else:
            j00=j01=j11=None
        return f,j00,j01,j11,et,l,r
    idx=np.arange(len(p))
    for _ in range(50):
        f,j00,j01,j11,et,l,r=calc(aa[idx]);err=f-target[idx];norm=np.linalg.norm(err,axis=1);active=norm>1e-4
        if not active.any():break
        idx=idx[active];norm=norm[active];err=err[active];j00,j01,j11=j00[active],j01[active],j11[active];det=j00*j11-j01*j01
        if np.any(det<=0) or not np.isfinite(det).all():raise RuntimeError('Singular cracked section')
        step=np.c_[(j11*err[:,0]-j01*err[:,1])/det,(-j01*err[:,0]+j00*err[:,1])/det];fac=np.ones(len(idx));trial=aa[idx]-step
        bad=np.flatnonzero(np.linalg.norm(calc(trial,tangent=False)[0]-target[idx],axis=1)>norm)
        for _ in range(16):
            if not len(bad):break
            fac[bad]*=.5;trial[bad]=aa[idx[bad]]-fac[bad,None]*step[bad];bad=bad[np.linalg.norm(calc(trial[bad],tangent=False)[0]-target[idx[bad]],axis=1)>norm[bad]]
        aa[idx]=trial
    f,_,_,_,et,l,r=calc(aa,tangent=False);res=np.linalg.norm(f-target,axis=1)
    if not np.isfinite(res).all() or res.max()>=.05:raise RuntimeError('Cracked section equilibrium not demonstrated')
    return aa,et,l,r,res
