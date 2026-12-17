"""Direct uniaxial N-M service section: cracked elastic concrete (no tension),
linear steel at both actual layers. No extrapolated wk or biaxial claim.
N tension positive, M bottom tension positive, units kN/m, kNm/m.
"""
import numpy as np
from .foundation import concrete_properties


def els_batch(N,M,*,h,at,ab,ct,cb,materials,b=1000.):
    N,M=np.asarray(N,float),np.asarray(M,float)
    if N.ndim!=1 or N.shape!=M.shape or not np.isfinite(N).all() or not np.isfinite(M).all():raise ValueError('Vetores ELS inválidos.')
    if not np.isfinite([h,at,ab,ct,cb,b]).all() or min(h,ct,cb,b,at,ab)<=0 or ct+cb>=h or at+ab>=b*h or not 12<=materials.fck<=50:raise ValueError('Secção ELS fora do domínio.')
    Ec=concrete_properties(materials)['Ecm'];Es=200000.;zt=.5-ct/h;zb=-.5+cb/h
    target0=-1000*N;target1=1e6*M/h
    def state(a,k):
        # Strain a+k*z, z=+0.5 at top. Integrate exact compression-only
        # stiffness. At steel, replace displaced concrete with steel.
        root=np.divide(-a,k,out=np.zeros_like(a),where=k!=0);l=np.where(k>0,np.clip(root,-.5,.5),-.5);r=np.where(k<0,np.clip(root,-.5,.5),.5)
        l=np.where((k==0)&(a<=0),.5,l);r=np.where((k==0)&(a<=0),.5,r)
        I0=r-l;I1=(r*r-l*l)/2;I2=(r**3-l**3)/3
        A=Ec*b*h*I0;B=Ec*b*h*I1;D=Ec*b*h*I2
        for As,z in ((at,zt),(ab,zb)):
            E=Es-Ec*((a+k*z)>0);w=E*As;A=A+w;B=B+w*z;D=D+w*z*z
        return A,B,D,A*a+B*k,B*a+D*k
    def inv(A,B,D,F,G):
        det=A*D-B*B
        if np.any(det<=0):raise ArithmeticError('Rigidez ELS singular.')
        return (D*F-B*G)/det,(A*G-B*F)/det
    # Start on uncracked full-section solution. Convex energy line search
    # is not needed for a homogeneous section in routine cases; backtrack
    # on residual if active-set updates cross several strain boundaries.
    A0=Ec*b*h+(Es-Ec)*(at+ab);B0=(Es-Ec)*(at*zt+ab*zb);D0=Ec*b*h/12+(Es-Ec)*(at*zt**2+ab*zb**2)
    a,k=inv(A0,B0,D0,target0,target1);scale=np.maximum(1.,np.maximum(abs(target0),abs(target1)));tol=1e-8*scale
    for _ in range(60):
        A,B,D,F,G=state(a,k);err=np.maximum(abs(F-target0),abs(G-target1));active=err>tol
        if not active.any():break
        da,dk=inv(A,B,D,target0-F,target1-G);da=np.where(active,da,0.);dk=np.where(active,dk,0.)
        anew,knew=a+da,k+dk
        for _ in range(20):
            _,_,_,F1,G1=state(anew,knew);err1=np.maximum(abs(F1-target0),abs(G1-target1));bad=active&(err1>=err)
            if not bad.any():break
            da=np.where(bad,da*.5,da);dk=np.where(bad,dk*.5,dk);anew,knew=a+da,k+dk
        a,k=anew,knew
    _,_,_,F,G=state(a,k);res=np.maximum(abs(F-target0),abs(G-target1));valid=(res<=tol)&np.isfinite(a)&np.isfinite(k)
    top=a+k*.5;bot=a-k*.5;st=Es*(a+k*zt);sb=Es*(a+k*zb);sc=Ec*np.maximum(0.,np.maximum(top,bot));ss=np.maximum(abs(st),abs(sb))
    within=valid&(ss<=materials.steel_stress_limit_ratio*materials.fyk)&(sc<=materials.concrete_stress_limit_ratio*materials.fck)
    elastic=valid&(ss<=materials.fyk)&(sc<=materials.fck)
    return dict(valid=valid,stress_limits_satisfied=within,elastic_reference_satisfied=elastic,top_strain=top,bottom_strain=bot,steel_top_MPa=st,steel_bottom_MPa=sb,concrete_max_MPa=sc,steel_max_abs_MPa=ss,residual_force_N=F-target0,residual_moment_Nmm=(G-target1)*h)


def crack_single_face(els,*,h,top,bottom,materials,b=1000.):
    """EC2 §7.3.4 comparison only for a single tensile reinforcement layer,
    partial-depth compression and stress limits satisfied. No wk for tension
    through the whole section, two tensile layers or elastic extrapolation.
    Pure compression has no direct tensile crack demand (not shell approval).
    """
    cp=concrete_properties(materials);alpha=200000./cp['Ecm'];t=els['top_strain'];v=els['bottom_strain'];st=els['steel_top_MPa'];sb=els['steel_bottom_MPa'];valid=els['stress_limits_satisfied']&els['elastic_reference_satisfied'];wk=np.full(t.shape,np.nan)
    no_tension=valid&(t>=0)&(v>=0);wk[no_tension]=0.
    for layer,eps,other,sigma,other_sigma in ((top,t,v,st,sb),(bottom,v,t,sb,st)):
        mask=valid&(eps<0)&(other>0)&(sigma<0)&(other_sigma>=0)
        a=h-layer['d_mm'];phi=layer['diameter_mm'];s=layer['spacing_mm'];As=layer['As_mm2_m'];cover=a-phi/2
        if min(a,phi,s,As)<=0 or cover<0 or a>=h or s<=phi:raise ValueError('Armadura ELS inválida.')
        # depth of compression from the opposite edge
        den=other[mask]-eps[mask];x=h*other[mask]/den;heff=np.minimum(np.minimum(2.5*a,(h-x)/3),h/2);positive=heff>=a
        rho=As/(b*np.where(positive,heff,a))
        sr=3.4*cover+.8*.5*.425*phi/rho if s<=5*(cover+phi/2) else 1.3*(h-x)
        tension=-sigma[mask];diff=np.maximum(.6*tension,tension-.4*cp['fctm']/rho*(1+alpha*rho))/200000.
        local=np.where(positive,sr*np.maximum(0,diff),np.nan);wk[mask]=local
    evaluated=np.isfinite(wk)
    return dict(wk_mm=wk,evaluated=evaluated,within_limit=evaluated&(wk<=materials.crack_width_limit_mm),no_direct_tension=no_tension)
