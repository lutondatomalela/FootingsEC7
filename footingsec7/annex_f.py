"""NP EN 1992-1-1:2010 Anexo F (normativo em Portugal), F.1(2)-(4).
Tension-positive membrane resultants (kN/m); steel tension capacity kN/m;
effective concrete thickness mm. F optimum and F.8-F.10 feasible interval,
including half-to-double restrictions. For a flexural shell this is applied
as an additional layer-average check to an independent six-resultant witness,
not a replacement for strain compatibility or a general continuum theorem.
"""
import numpy as np

SCOPE=('NP EN 1992-1-1:2010 Anexo F.1(2)-(4): verificação de tensões médias de '
       'membrana em cada meia-espessura e modelo N–M 6D independente. '
       'Não demonstra a amarração F.1(5), regiões D ou esforço transverso.')
POLICY='ANNEX_F_HALF_LAYER_1'

def membrane_check(v,capacity,t,fcd,nu):
    v=np.asarray(v,float);cap=np.broadcast_to(np.asarray(capacity,float),(len(v),2));t=np.broadcast_to(np.asarray(t,float),(len(v),))
    if v.ndim!=2 or v.shape[1]!=3 or not np.isfinite(v).all() or not np.isfinite(cap).all() or not np.isfinite(t).all() or np.any(cap<0) or np.any(t<=0) or not np.isfinite([fcd,nu]).all() or fcd<=0 or not 0<nu<=1:raise ValueError('Dados de membrana inválidos.')
    # sort descending compression (equivalent ascending tension).
    swap=v[:,0]>v[:,1];x=np.where(swap,v[:,1],v[:,0]);y=np.where(swap,v[:,0],v[:,1]);cx=np.where(swap,cap[:,1],cap[:,0]);cy=np.where(swap,cap[:,0],cap[:,1]);tau=abs(v[:,2]);tol=1e-8+1e-9*np.maximum(1.,np.max(abs(v),axis=1));
    # Principal compressive membrane resultants; F.1(3).
    mid=(x+y)/2;rad=np.hypot((x-y)/2,tau);pure=(mid+rad < -tol) | (np.max(abs(v),axis=1)<=tol)
    diag=tau<=tol;optx=np.zeros(len(v));opty=optx.copy();optc=np.maximum(0,-mid+rad);rx=optx.copy();ry=optx.copy();comp=optc.copy();cot=np.full(len(v),np.nan);valid=pure&(optc<=fcd*t+tol);method=np.full(len(v),'SEM TESTEMUNHO F',dtype='<U32');method[valid]='F.1(3) COMPRESSÃO'
    # No-shear limit: independent direct tension/compression, no cot(theta).
    m=diag&~pure;optx[m]=np.maximum(x[m],0);opty[m]=np.maximum(y[m],0);optc[m]=np.maximum(-x[m],0);rx[m]=optx[m];ry[m]=opty[m];comp[m]=optc[m];valid[m]=(rx[m]<=cx[m]+tol[m])&(ry[m]<=cy[m]+tol[m])&(comp[m]<=nu*fcd*t[m]+tol[m]);method[m&valid]='MEMBRANA DIRETA'
    # F.2-F.7 optimal solution; F.8-F.10 permissible range.
    m=~(pure|diag);i=np.flatnonzero(m)
    if len(i):
        a=x[i];b=y[i];q=tau[i];tt=tol[i];first=-a<=q
        ox=np.where(first,q+a,0.);den=np.where(first,1.,-a);oy=np.where(first,q+b,b+q*q/den);oc=np.where(first,2*q,-a+q*q/den)
        ox=np.maximum(ox,0);oy=np.maximum(oy,0);optx[i]=ox;opty[i]=oy;optc[i]=oc
        lx=.5*ox;ly=.5*oy;ux=np.minimum(2*ox,cx[i]);uy=np.minimum(2*oy,cy[i]);
        # q*cot+a and q/cot+b both in admissible intervals.
        lo=np.maximum(1e-15,(lx-a-tt)/q);hi=(ux-a+tt)/q
        dylo=ly-b-tt;dyhi=uy-b+tt
        lo=np.maximum(lo,np.divide(q,dyhi,out=np.full_like(q,np.inf),where=dyhi>0));hi=np.minimum(hi,np.divide(q,dylo,out=np.full_like(q,np.inf),where=dylo>0))
        K=(nu*fcd*t[i]+tt)/q;upper=(K+np.sqrt(np.maximum(K-2,0)*np.maximum(K+2,0)))/2;lo=np.maximum(lo,np.divide(1.,upper,out=np.full_like(upper,np.inf),where=upper>0));hi=np.minimum(hi,upper)
        good=(K>=2)&(ux+tt>=lx)&(uy+tt>=ly)&(hi>=lo)&np.isfinite(lo)&(hi>0)
        jj=i[good];r0=np.where(first,1.,np.maximum(-a/q,1e-15));r=np.clip(r0[good],lo[good],hi[good]);cot[jj]=r;rx[jj]=q[good]*r+a[good];ry[jj]=q[good]/r+b[good];comp[jj]=q[good]*(r+1/r)
        # Independently recheck inequalities after computing the witness.
        good2=(rx[jj]>=lx[good]-2*tt[good])&(rx[jj]<=ux[good]+2*tt[good])&(ry[jj]>=ly[good]-2*tt[good])&(ry[jj]<=uy[good]+2*tt[good])&(comp[jj]<=nu*fcd*t[jj]+2*tt[good]);valid[jj]=good2;method[jj[good2]]='F.8–F.10'
    return dict(satisfied=valid,method=method,optimal_required=np.c_[np.where(swap,opty,optx),np.where(swap,optx,opty)],required=np.c_[np.where(swap,ry,rx),np.where(swap,rx,ry)],compression_kN_m=comp,cot_theta_sorted=cot,sorted_axes_swapped=swap,design_eligible=False)


def half_layer_checks(q,section,*,chunk=128):
    """Independent F check of lower/upper average membrane resultant of
    the converged compatible strain field. Concrete integration excludes bar
    bands; steel at actual depths. Exact N/M check remains in the caller.
    """
    from .shell_section_resistance import _adaptive_quadrature,_concrete,ROOT2
    q=np.asarray(q,float);n=len(q);ok=np.zeros((n,2),bool);req=np.full((n,2,2),np.nan);compression=np.full((n,2),np.nan);mem=np.full((n,2,3),np.nan)
    if q.shape!=(n,6) or not np.isfinite(q).all():raise ValueError('Deformação de casca inválida.')
    for i in range(0,n,chunk):
        a=q[i:i+chunk];z,w=_adaptive_quadrature(a,section,32);e=a[:,None,:3]+z[:,:,None]*a[:,None,3:];s=_concrete(e,section.nu*section.fcd,False);s[:,:,2]/=ROOT2
        for j,mask in enumerate((z<0,z>=0)):
            # quadrature is explicitly split at z=0.
            W=w*mask;N=np.einsum('nzi,nz->ni',s,W);capacity=np.zeros(2)
            for k,(zz,area) in enumerate(zip(section.z,section.area)):
                if (zz>0)!=bool(j):continue
                d=k//2;F=np.clip(400*(a[:,d]+zz*a[:,d+3]),0,section.fyd)*area/1000;N[:,d]+=F;capacity[d]+=area*section.fyd/1000
            v=membrane_check(N,capacity,W.sum(axis=1),section.fcd,section.nu);sl=slice(i,i+len(a));ok[sl,j]=v['satisfied'];req[sl,j]=v['required'];compression[sl,j]=v['compression_kN_m'];mem[sl,j]=N
    return dict(satisfied=ok.all(axis=1),half_satisfied=ok,required=req,compression_kN_m=compression,membrane_resultants=mem,design_eligible=False,scope=SCOPE)
