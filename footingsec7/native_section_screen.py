"""Development-only EC2 screens from the native calculation campaign.
Uniaxial cracked section and static two-compression-strip equilibrium.
Not a substitute for full compatibility, shear, strut/nodal or detailing checks.
Units: mm, MPa, kN/m, kNm/m. N and M positive for tension and top tension.
"""
import numpy as np
from .foundation import concrete_properties
from .native_postprocess import _finite, wood_armer

BASE_PITCH=(200,225,250)
PITCH=(100,125,150,175,200,225,250)
DIAMETERS=(12,16,20,25,32)


def individual_layout(h,rows,pitches,materials,*,cover_mm):
    """Four faces Xinf/Xsup/Yinf/Ysup. Row=[phi,sets,depth,As per m].
    Two sets are strictly interleaved individual bars, never bundled.
    Validate actual depths, area, clear spacing and layer interference.
    """
    if len(rows)!=4 or len(pitches)!=4 or not np.isfinite([h,cover_mm]).all() or h<=0 or cover_mm<0:
        raise ValueError('Secção/recobrimento inválidos.')
    arrays=[]; bands=[]
    for i,(rr,s) in enumerate(zip(rows,pitches)):
        a=_finite(rr)
        if a.ndim!=2 or a.shape[1]!=4 or not len(a) or s not in BASE_PITCH: raise ValueError('Inventário de armadura ou passo base inválido.')
        a=a[np.argsort(a[:,2],kind='stable')]; arrays.append(a)
        for ph,sets,depth,As in a:
            if ph not in DIAMETERS or sets not in (1,2) or s/sets not in PITCH or not np.isclose(As,np.pi*ph**2/4*1000*sets/s,atol=1e-6,rtol=1e-9): raise ValueError('Catálogo sem feixes: área/série/diâmetro inválidos.')
            if s/sets-ph<max(20.,ph,materials.max_aggregate_mm+5) or depth-ph/2<cover_mm-1e-8 or depth+ph/2>=h/2: raise ValueError('Afastamento ou nível de varões inválido.')
            bands.append((i,depth-ph/2,depth+ph/2,ph*sets/s))
        for x,y in zip(a[:-1],a[1:]):
            if y[2]-x[2]-(x[0]+y[0])/2<max(20.,x[0],y[0],materials.max_aggregate_mm+5)-1e-8: raise ValueError('Camadas paralelas sem afastamento livre.')
    for i,j in ((0,2),(1,3)):
        if any(abs(x[2]-y[2])<(x[0]+y[0])/2-1e-8 for x in arrays[i] for y in arrays[j]): raise ValueError('Interferência de direções ortogonais.')
    for i in (0,2):
        if arrays[i][:,3].sum()+arrays[i+1][:,3].sum()>.04*1000*h+1e-8: raise ValueError('Área máxima de aço excedida.')
    return arrays,bands


def cracked_nm(N,M,h,inf,sup,materials):
    N,M=_finite(N),_finite(M); inf,sup=_finite(inf),_finite(sup)
    if N.ndim!=1 or N.shape!=M.shape or not len(N) or not np.isfinite(h) or h<=0 or not 12<=materials.fck<=50: raise ValueError('Secção ELS fora do domínio.')
    if any(a.ndim!=2 or a.shape[1]!=4 or not len(a) or np.any(a[:,3]<=0) or np.any(a[:,2]<=0) or np.any(a[:,2]>=h/2) for a in (inf,sup)): raise ValueError('Níveis/áreas de aço inválidos.')
    if inf[:,3].sum()+sup[:,3].sum()>=1000*h: raise ValueError('Área de aço inválida.')
    EC=concrete_properties(materials)['Ecm']; ES=200000.; B=1000.
    A=np.r_[inf[:,3],sup[:,3]]; z=np.r_[inf[:,2]/h-.5,.5-sup[:,2]/h]; target=np.c_[N*1000,M*1e6/h]
    def state(a,k):
        root=np.divide(-a,k,out=np.zeros_like(a),where=k!=0); l=np.where(k>0,-.5,np.clip(root,-.5,.5)); r=np.where(k>0,np.clip(root,-.5,.5),.5); l=np.where(k==0,-.5,l); r=np.where(k==0,np.where(a<0,.5,-.5),r)
        i0=r-l; i1=(r*r-l*l)/2; i2=(r**3-l**3)/3; w=A*(ES-EC*((a[:,None]+k[:,None]*z)<0)); K0=EC*B*h*i0+w.sum(1); K1=EC*B*h*i1+w@z; K2=EC*B*h*i2+w@(z*z)
        return K0,K1,K2,np.c_[K0*a+K1*k,K1*a+K2*k]
    def inv(k0,k1,k2,f):
        det=k0*k2-k1*k1
        if np.any(det<=0): raise ArithmeticError('Rigidez ELS singular.')
        return (k2*f[:,0]-k1*f[:,1])/det,(k0*f[:,1]-k1*f[:,0])/det
    a,k=inv(EC*B*h+(ES-EC)*A.sum(),(ES-EC)*(A@z),EC*B*h/12+(ES-EC)*(A@(z*z)),target); tol=1e-8*np.maximum(1,np.max(abs(target),axis=1))
    for _ in range(60):
        K0,K1,K2,F=state(a,k); e=np.max(abs(F-target),axis=1); act=e>tol
        if not act.any(): break
        da,dk=inv(K0,K1,K2,target-F); da=np.where(act,da,0); dk=np.where(act,dk,0)
        for __ in range(25):
            anew,knew=a+da,k+dk; F1=state(anew,knew)[3]; bad=act&(np.max(abs(F1-target),axis=1)>=e)
            if not bad.any(): break
            da[bad]*=.5; dk[bad]*=.5
        a,k=anew,knew
    res=np.max(abs(state(a,k)[3]-target),axis=1); e0,e1=a-.5*k,a+.5*k; st=ES*(a[:,None]+k[:,None]*z); sc=EC*np.maximum(0,-np.minimum(e0,e1)); valid=(res<=tol*1.01+1e-8)&np.isfinite(st).all(1)&(abs(st).max(1)<=materials.fyk)&(sc<=materials.fck)
    return dict(bottom=e0,top=e1,steel=st,concrete=sc,residual=res,valid=valid,design_eligible=False)


def crack_face(N,M,h,inf,sup,side,s,materials):
    """EC2 7.3.4 diagnostic with true layer levels and effective area."""
    if side not in (0,1): raise ValueError('Face inválida.')
    inf,sup=_finite(inf),_finite(sup); q=cracked_nm(N,M,h,inf,sup,materials); cp=concrete_properties(materials); EC=cp['Ecm']; ES=200000.
    rr=inf if side==0 else sup; own=q['bottom'] if side==0 else q['top']; other=q['top'] if side==0 else q['bottom']; ss=q['steel'][:,:len(inf)] if side==0 else q['steel'][:,len(inf):]; depth=rr[:,2]; A=rr[:,3]; phi=rr[:,0]
    tensile=ss>1e-9; AT=(tensile*A).sum(1); a=np.divide((tensile*A)@depth,AT,out=np.full(len(N),depth[0]),where=AT>0); x=np.clip(np.where(other<0,h*np.divide(-other,own-other,out=np.ones(len(N)),where=own-other>0),0.),0,h); he=np.minimum(np.minimum(2.5*a,(h-x)/3),h/2)
    include=(depth[None,:]<=he[:,None]+1e-8)&tensile; ae=(include*A).sum(1); rho=np.divide(ae,1000*he,out=np.zeros_like(ae),where=he>1e-9); phieq=np.divide(ae,(include*A/phi).sum(1),out=np.zeros_like(ae),where=ae>0); sigma=np.max(np.where(include,ss,0),axis=1); k2=np.clip((own+np.maximum(0,other))/(2*np.maximum(own,1e-15)),.5,1.); cover=depth[0]-phi[0]/2; spacing=s/rr[0,1]; tension=own>1e-12; valid=q['valid']&(~tension|(ae>0)); r=np.maximum(rho,1e-20)
    sr=3.4*cover+.8*k2*.425*phieq/r if spacing<=5*depth[0] else 1.3*(h-x); eps=np.maximum(.6*sigma,sigma-.4*cp['fctm']/r*(1+ES/EC*r))/ES; wk=np.where(tension,sr*np.maximum(eps,0),0.)
    return dict(wk=np.where(valid,wk,np.inf),valid=valid,within=valid&(wk<=materials.crack_width_limit_mm),sigma=sigma,concrete=q['concrete'],rho=rho,heff=he,sr=sr,phi_eq=phieq,k2=k2,residual=q['residual'],design_eligible=False)


def crack_shell(raw,h,rows,pitches,materials,*,cover_mm):
    """Separate orthogonal diagnostic; no beneficial membrane compression."""
    rr,_=individual_layout(h,rows,pitches,materials,cover_mm=cover_mm); v=_finite(raw)
    if v.ndim!=2 or v.shape[1]!=8: raise ValueError('Campo concomitante inválido.')
    wa=wood_armer(v); result={}
    for i in range(4):
        axis,side=divmod(i,2); N=np.maximum(0,v[:,axis]+abs(v[:,2])); M=wa[:,i]*(1 if side else -1); result[i]=crack_face(N,M,h,rr[2*axis],rr[2*axis+1],side,pitches[i],materials)
    return result


def _strip(h,t,face,bands):
    edges=sorted({0.,float(t),*(min(t,max(0.,x)) for j,l,r,w in bands if j%2==face for x in (l,r))}); area=first=0.
    for a,b in zip(edges,edges[1:]):
        mid=(a+b)/2; net=1-sum(w for j,l,r,w in bands if j%2==face and l<mid<r)
        if net<=0: raise ValueError('Largura líquida não positiva.')
        area+=(b-a)*net; first+=(b*b-a*a)/2*net
    return area,(-1 if face==0 else 1)*(h/2-first/area)/1000


def shell_static(raw,h,rows,pitches,materials,*,cover_mm):
    """Finite static N-M equilibrium witnesses with real steel centroids.
    No compression steel or tensile concrete credit. Shear not verified.
    Failure to find a witness is not a proof of insufficient resistance.
    """
    rr,bands=individual_layout(h,rows,pitches,materials,cover_mm=cover_mm); v=_finite(raw)
    if v.ndim!=2 or v.shape[1]!=6 or not len(v): raise ValueError('Seis componentes concomitantes necessárias.')
    cp=concrete_properties(materials); FC=.6*(1-materials.fck/250)*cp['fcd']; FY=cp['fyd']; zz=[]; cap=[]
    for i,a in enumerate(rr):
        zz.append((1 if i%2 else -1)*float(a[:,3]@(h/2-a[:,2])/a[:,3].sum())/1000); cap.append(float(a[:,3].sum()*FY/1000))
    zz=np.array(zz).reshape(2,2); cap=np.array(cap).reshape(2,2); best=np.full(len(v),np.inf); res=np.full(len(v),np.inf); para=np.full((len(v),4),np.nan)
    combos=[(f,f) for f in (.25,.15,.20,.30,.35,.40,.45,.50,.10)]+[(f,g) for f in (.15,.25,.35,.45,.55,.65) for g in (.15,.25,.35,.45,.55,.65) if f!=g and f+g<=1+1e-12]
    for f0,f1 in combos:
        strip=[_strip(h,t,i,bands) for i,t in enumerate((f0*h,f1*h))]; cc=FC*np.array([r[0] for r in strip]); c=np.array([r[1] for r in strip])
        if c[1]-c[0]<=1e-10: continue
        for r0,r1 in ((1,1),(.5,.5),(2,2),(.5,2),(2,.5),(1,.5),(.5,1),(1,2),(2,1)):
            idx=np.flatnonzero(best>1+1e-9)
            if not len(idx): break
            V=v[idx]; N=V[:,:3]; M=V[:,3:6]; q0=(c[1]*N[:,2]-M[:,2])/(c[1]-c[0]); q=np.c_[q0,N[:,2]-q0]; ratio=np.array([r0,r1]); C0=np.stack((-abs(q)*ratio,-abs(q)/ratio),axis=1); Nr=N[:,:2]-C0.sum(2); Mr=M[:,:2]-(C0*c).sum(2)
            St=np.zeros((len(idx),2,2)); Cb=np.zeros_like(St); valid=np.ones(len(idx),bool)
            for j in (0,1):
                found=np.zeros(len(idx),bool)
                for a,b in ((1,1),(1,0),(0,1),(0,0)):
                    x=zz[j,0] if a else c[0]; y=zz[j,1] if b else c[1]
                    if y-x<=1e-10: continue
                    f=(y*Nr[:,j]-Mr[:,j])/(y-x); g=Nr[:,j]-f; ok=(f>=-1e-8 if a else f<=1e-8)&(g>=-1e-8 if b else g<=1e-8)&~found
                    St[ok,j,0]=f[ok] if a else 0; St[ok,j,1]=g[ok] if b else 0; Cb[ok,j,0]=f[ok] if not a else 0; Cb[ok,j,1]=g[ok] if not b else 0; found|=ok
                valid&=found
            C=Cb+C0; mid=(C[:,0]+C[:,1])/2; rad=np.hypot((C[:,0]-C[:,1])/2,q); principal=-mid+rad; valid&=(mid+rad<=1e-7).all(1)&(St>=-1e-8).all((1,2)); N2=np.c_[St.sum(2)+C.sum(2),q.sum(1)]; M2=np.c_[(St*zz).sum(2)+(C*c).sum(2),(q*c).sum(1)]; err=np.max(abs(np.c_[N2-N,M2-M]),axis=1); valid&=err<=1e-6+1e-9*np.max(abs(V),axis=1); u=np.maximum(np.max(St/cap,axis=(1,2)),np.max(principal/cc,axis=1)); u=np.where(valid,u,np.inf); improve=u<best[idx]; ii=idx[improve]; best[ii]=u[improve]; res[ii]=err[improve]; para[ii]=[f0,f1,r0,r1]
    return dict(utilization=best,residual=res,parameters=para,within=best<=1+1e-9,design_eligible=False)
