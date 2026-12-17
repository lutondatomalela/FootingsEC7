"""Vectorised signed uniaxial EC2 section domain, same model as section_nm.
No extrapolation, no envelope mixing, no claim of biaxial shell capacity.
"""
import numpy as np
from .foundation import concrete_properties


def nm_batch(N,M,*,h,at,ab,ct,cb,materials,b=1000.):
    N,M=np.asarray(N,dtype=float),np.asarray(M,dtype=float)
    if N.shape!=M.shape or N.ndim!=1 or not np.isfinite(N).all() or not np.isfinite(M).all():
        raise ValueError('Vetores N/M inválidos.')
    if not np.isfinite([h,at,ab,ct,cb,b]).all() or min(h,ct,cb,b)<=0 or min(at,ab)<0 or ct+cb>=h or at+ab>=b*h or not 12<=materials.fck<=50:
        raise ValueError('Secção N-M fora do domínio.')
    cp=concrete_properties(materials);fcd,fyd=cp['fcd'],cp['fyd'];Es=200000.
    if not np.isfinite([fcd,fyd]).all() or min(fcd,fyd)<=0:raise ValueError('Materiais inválidos.')
    nt=(at+ab)*fyd/1000.;nc=-(b*h*fcd+(at+ab)*(min(Es*.002,fyd)-fcd))/1000.
    tol=max(1e-8,1e-9*max(abs(nt),abs(nc),1.))
    valid=(N>=nc-tol)&(N<=nt+tol)
    def stress(e):
        u=np.clip(e/.002,0,1);return fcd*(2*u-u*u)
    def state(u,areas,levels):
        # Strain at y, neutral axis x. Integrate plateau and parabolic
        # interval exactly using 2-point Gauss (up to cubic first moment).
        x=h*u/(1-u);et=np.where(x<=h,.0035,.002/(1.-3*h/(7*np.maximum(x,h))))
        p=np.clip(x*(1-.002/et),0,h);q=np.minimum(x,h);width=q-p;mid=(p+q)/2;dy=width/(2*np.sqrt(3.))
        y1=mid-dy;y2=mid+dy;f1=b*stress(et*(1-y1/x))*width/2;f2=b*stress(et*(1-y2/x))*width/2
        fc=b*fcd*p+f1+f2;mc=b*fcd*p*(h/2-p/2)+f1*(h/2-y1)+f2*(h/2-y2)
        for a,l in zip(areas,levels):
            eps=et*(1-l/x);fs=(np.clip(Es*eps,-fyd,fyd)-stress(eps))*a
            fc+=fs;mc+=fs*(h/2-l)
        return -fc/1000.,mc/1e6
    def limit(areas,levels):
        out=np.full(N.shape,np.nan);t=valid&(N>=nt-tol);c=valid&~t&(N<=nc+tol)
        out[t]=sum(-fyd*a*(h/2-l) for a,l in zip(areas,levels))/1e6
        out[c]=sum((min(Es*.002,fyd)-fcd)*a*(h/2-l) for a,l in zip(areas,levels))/1e6
        mask=valid&~t&~c;target=N[mask];lo=np.zeros_like(target);hi=np.ones_like(target)
        if target.size:
            for _ in range(48):
                u=(lo+hi)/2;nf,_=state(u,areas,levels);above=nf>target;lo=np.where(above,u,lo);hi=np.where(above,hi,u)
            nf,mf=state((lo+hi)/2,areas,levels)
            if np.any(np.abs(nf-target)>max(1e-6,10*tol)):raise ArithmeticError('Resíduo axial N-M não convergiu.')
            out[mask]=mf
        return out
    upper=limit((at,ab),(ct,h-cb));lower=-limit((ab,at),(cb,h-ct))
    if np.any(valid&(lower>upper+1e-7)):raise ValueError('Domínio N-M degenerado.')
    ok=valid&(M>=lower-1e-7)&(M<=upper+1e-7)
    return dict(ok=ok,axial_valid=valid,lower=lower,upper=upper,N_min=nc,N_max=nt)
