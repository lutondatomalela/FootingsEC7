"""R03C I local checks, SI kN/m/kNm and MPa; diagnostics, not design approval.
Full-width shear uses simultaneous six-component equilibrium cuts. Interface LP
is a relaxed force feasibility model, not strain compatibility or STM. Punching
integrates physical contour patches and does not infer a resistance approval.
"""
from dataclasses import dataclass
from math import ceil, floor, pi
import numpy as np
import shapely as s
from shapely.geometry import LineString, Point
from shapely.ops import substring
from scipy.optimize import linprog


def full_width_shear(F, M, references, positions, sides, *, origin, angle_deg,
                     direction, width, d, h, As_per_m, fck, fcd, fyd,
                     Asw_row=0., row_step=.2):
    """Reference full-width mean shear and concomitant wrench at mid-depth.
    F,M at plan references, z=0. h,d,width,row_step in m; As in mm2.
    Side '-' is the negative-coordinate control volume. No torsion credit.
    """
    F,M,refs,pos=np.asarray(F,float),np.asarray(M,float),np.asarray(references,float),np.asarray(positions,float)
    width,d=np.broadcast_to(np.asarray(width,float),(len(F),)),np.broadcast_to(np.asarray(d,float),(len(F),))
    if (F.ndim!=2 or F.shape[1]!=3 or M.shape!=F.shape or refs.shape!=(len(F),2)
            or pos.shape!=(len(F),) or np.asarray(sides).shape!=(len(F),)
            or not set(sides)<= {'-','+'} or direction not in ('X','Y')
            or width.shape!=(len(F),) or not np.isfinite(np.r_[F.ravel(),M.ravel(),refs.ravel(),pos,width,d,origin,angle_deg,h,As_per_m,fck,fcd,fyd,Asw_row,row_step]).all()
            or min(h,As_per_m,fck,fcd,fyd,row_step)<=0 or not 0<fck<=50
            or Asw_row<0 or np.any(width<=0) or np.any(d<=0) or np.any(d>=h)):
        raise ValueError('Invalid physical shear cut')
    th=np.deg2rad(angle_deg);a=np.array([np.cos(th),np.sin(th)]) if direction=='X' else np.array([-np.sin(th),np.cos(th)])
    t=np.array([-a[1],a[0]]);side=np.where(np.asarray(sides)=='-',1.,-1.);N=-(F[:,:2]@a)*side
    sig=np.minimum(.2*fcd,-N/(width*h*1000));rho=np.minimum(.02,As_per_m/(1e6*d));k=np.minimum(2,1+np.sqrt(.2/d))
    vc=np.maximum(0,np.maximum(.12*k*(100*rho*fck)**(1/3),.035*k**1.5*np.sqrt(fck))+.15*sig)
    V=np.abs(F[:,2]);Vrc=vc*width*d*1000;Vmax=width*.9*d*.6*(1-fck/250)*fcd*1000/2
    mid=np.asarray(origin)+pos[:,None]*a;MM=M+np.cross(np.c_[refs-mid,np.full(len(F),h/2)],F)
    Vrs=Asw_row/row_step*.9*d*fyd/1000 if Asw_row>0 else np.full(len(F),np.nan)
    return dict(N=N,My=-(MM[:,:2]@t)*side,T=-(MM[:,:2]@a)*side,Mz=-MM[:,2]*side,V=V,sigma_cp=sig,
                VRdc=Vrc,VRdmax=Vmax,VRds=Vrs,util_c=V/np.maximum(Vrc,1e-12),util_strut=V/Vmax,
                util_s=V/Vrs,design_eligible=False)


@dataclass(frozen=True)
class Interface:
    width: float
    height: float
    fyd: float
    fcd: float
    ctt: float
    cover: float = .05
    phi: float = .032
    spacing: float = .1
    cell: float = .025
    max_ratio: float = .04

    def __post_init__(self):
        if (not np.isfinite(list(vars(self).values())).all() or min(vars(self).values())<=0
                or self.ctt>self.fcd or self.max_ratio>.04 or self.spacing<.1
                or min(self.width,self.height)<=2*self.cover+self.phi):
            raise ValueError('Invalid receiving-face screen')


def interface_screen(cfg, wrench):
    """LP relaxation of receiving-face equilibrium at supplied 6D actions.
    One allowable stress magnitude per bar slot; no bar strain compatibility.
    Stress-limit infeasibility applies to this specific relaxation/grid only.
    """
    v=np.asarray(wrench,float)
    if v.shape!=(6,) or not np.isfinite(v).all():raise ValueError('Invalid interface wrench')
    N,Vy,Vz,T,My,Mz=v;w,h,fy=cfg.width,cfg.height,cfg.fyd
    ny,nz=ceil(w/cfg.cell),ceil(h/cfg.cell);dy,dz=w/ny,h/nz;a=dy*dz
    if ny*nz>20000:raise ValueError('Interface cell budget exceeded')
    y,z=np.meshgrid(np.linspace(-w/2+dy/2,w/2-dy/2,ny),np.linspace(-h/2+dz/2,h/2-dz/2,nz));y,z=y.ravel(),z.ravel()
    J=np.sum(y*y+z*z)*a
    if J<=0:raise ValueError('Degenerate torsion screen')
    tau=np.hypot(Vy/(w*h)-T*z/J,Vz/(w*h)+T*y/J)/1000
    def grid(x):
        half=x/2-cfg.cover-cfg.phi/2;n=floor(2*half/cfg.spacing+1e-10)+1
        return np.linspace(-half,half,n) if n>1 else np.array([0.])
    yy,zz=np.meshgrid(grid(w),grid(h));yy,zz=yy.ravel(),zz.ravel();n,nt=len(y),len(yy)
    if nt>400:raise ValueError('Interface bar-slot budget exceeded')
    maxbar=pi*(1000*cfg.phi)**2/4*fy/1000;B=np.vstack([np.ones(nt),zz,-yy]);A=np.c_[-np.vstack([np.ones(n),z,-y]),B,-B]
    rhs=np.array([N,My,Mz]);C=np.r_[np.zeros(n),np.ones(2*nt)];aub=np.zeros((nt+1,n+2*nt));aub[:nt,n:n+nt]=np.eye(nt);aub[:nt,n+nt:]=np.eye(nt);aub[-1]=C
    S=cfg.max_ratio*w*h*1e6*fy/1000;bub=np.r_[np.full(nt,maxbar),S];out={}
    for tag,lim in [('CTT',cfg.ctt),('Fcd',cfg.fcd)]:
        caps=np.maximum(0,lim-tau*tau/lim)*a*1000
        sol=linprog(C,A_ub=aub,b_ub=bub,A_eq=A,b_eq=rhs,bounds=[(0,float(x)) for x in caps]+[(0,maxbar)]*(2*nt),method='highs') if tau.max()<=lim else None
        ok=bool(sol is not None and sol.success);err=float(np.max(abs(A@sol.x-rhs))) if ok else None
        if ok and err>1e-6:raise RuntimeError('LP equilibrium residual rejected')
        out[tag]=dict(feasible=ok,As_mm2=float(sol.fun*1000/fy) if ok else None,residual=err)
    f=cfg.fcd*1000*w;lo=max(0,-S-N);hi=min(f*h,S-N);c=np.clip(f*h/2,lo,hi);ub=S*(h/2-cfg.cover)+c*(h/2-c/(2*f)) if hi>=lo else 0.
    return dict(**out,slots=nt,tau_max_MPa=float(tau.max()),My_upper_bound_kNm=float(ub),util_upper=abs(My)/ub if ub>0 else None,design_eligible=False)


class PunchingField:
    """Mean elastic shell tractions on explicit physical control contours.
    No inferred support roles, edge contour or applied moments. Supply physical
    external resultants at the contour centroid and nominal mid-thickness.
    """
    def __init__(self, xy, faces, h, stress):
        xy,faces,h,st=np.asarray(xy,float),np.asarray(faces,int),np.asarray(h,float),np.asarray(stress,float)
        if (xy.ndim!=2 or xy.shape[1]!=2 or faces.ndim!=2 or faces.shape[1]!=3 or not len(faces)
                or faces.min()<0 or faces.max()>=len(xy) or h.shape!=(len(faces),) or st.ndim!=4
                or st.shape[1:]!=(len(faces),3,8) or np.any(h<=0)
                or not all(np.isfinite(v).all() for v in (xy,h,st))):raise ValueError('Invalid punching field')
        self.cells=s.polygons(xy[faces]);self.tree=s.STRtree(self.cells);self.h=h;self.st=st.mean(2)

    def evaluate(self, region, perimeter, *, d, nominal_h, Fz, Mxy, resistance, a_d,
                 fyd, equilibrium_limit=.05, radial_spacing_mm=100.):
        Fz,Mxy=np.asarray(Fz,float),np.asarray(Mxy,float);nc=len(self.st);L=perimeter.length
        if (region.is_empty or not region.is_valid or region.area<1e-8 or L<1e-5 or not perimeter.is_valid
                or perimeter.difference(region.boundary.buffer(2e-6)).length>1e-5
                or Fz.shape!=(nc,) or Mxy.shape!=(nc,2) or not np.isfinite(np.r_[Fz,Mxy.ravel(),d,nominal_h,resistance,a_d,fyd,equilibrium_limit,radial_spacing_mm]).all()
                or min(d,nominal_h,resistance,fyd,equilibrium_limit,radial_spacing_mm)<=0 or d>=nominal_h or a_d<0):raise ValueError('Invalid explicit punching contour')
        ctr=np.array([perimeter.centroid.x,perimeter.centroid.y]);Q=[];QA=[];ML=[];MC=[];lens=[];missing=0.
        for ln in s.get_parts(s.line_merge(perimeter)):
            if ln.geom_type!='LineString' or ln.length<1e-8:continue
            count=max(1,ceil(ln.length/(d/2)))
            for i in range(count):
                pch=substring(ln,i/count,(i+1)/count,normalized=True);pp=np.asarray(pch.coords);f=np.zeros(nc);fa=f.copy();lever=np.zeros((nc,2));couple=lever.copy();lens.append(pch.length)
                for a,b in zip(pp[:-1],pp[1:]):
                    v=b-a;ll=np.linalg.norm(v)
                    if ll<1e-12:continue
                    normal=np.array([v[1],-v[0]])/ll;mid=(a+b)/2
                    if region.covers(Point(mid+normal*1e-6)):normal=-normal
                    line=LineString([a,b]);ii=self.tree.query(line,predicate='intersects');pieces=s.intersection(self.cells[ii],line);length=s.length(pieces);valid=length>1e-10;ii,pieces,length=ii[valid],pieces[valid],length[valid]
                    if abs(length.sum()-ll)>1e-6:missing+=ll;continue
                    midp=np.c_[s.get_x(s.centroid(pieces)),s.get_y(s.centroid(pieces))]-ctr
                    nx,ny=normal;ss=self.st[:,ii,:];qv=ss[:,:,6]*nx+ss[:,:,7]*ny;tx=ss[:,:,0]*nx+ss[:,:,2]*ny;ty=ss[:,:,2]*nx+ss[:,:,1]*ny;mx=ss[:,:,3]*nx+ss[:,:,5]*ny;my=ss[:,:,5]*nx+ss[:,:,4]*ny;dz=(nominal_h-self.h[ii])/2
                    f+=(qv*length).sum(1);fa+=(abs(qv)*length).sum(1);lever+=(qv*length)@np.c_[midp[:,1],-midp[:,0]];couple+=np.c_[((-my-dz*ty)*length).sum(1),((mx+dz*tx)*length).sum(1)]
                Q.append(f);QA.append(fa);ML.append(lever);MC.append(couple)
        if not Q:raise ValueError('No contour patches')
        Q=np.stack(Q,axis=1);QA=np.stack(QA,axis=1);lens=np.asarray(lens);ML=np.sum(ML,axis=0);MC=np.sum(MC,axis=0)
        dQ=-Fz-Q.sum(1);dM=-Mxy-ML-MC;v_corr=(QA/lens+abs(dQ[:,None])/L).max(1)/(d*1000)
        qerr=abs(dQ)/np.maximum.reduce([abs(Fz),QA.sum(1),np.ones(nc)]);merr=np.linalg.norm(dM,axis=1)/np.maximum.reduce([np.linalg.norm(Mxy,axis=1),np.linalg.norm(ML,axis=1)+np.linalg.norm(MC,axis=1),np.ones(nc)])
        okgeo=missing<1e-6 and abs(lens.sum()-L)<1e-6
        U=v_corr/resistance;fy=min(250+d*1000/4,fyd);Asreq=np.maximum(0,(v_corr-.75*resistance)*(L*1000)*radial_spacing_mm/(1.5*fy));Asreq=np.where((U>1)&(a_d>0),Asreq,0.)
        return dict(patches=len(lens),max_patch=float(lens.max()),missing=float(missing),geometry_integrated=bool(okgeo),Q=Q.sum(1),correction_Q=dQ,force_error=qerr,M_lever=ML,M_couple=MC,M_residual=dM,moment_error=merr,v_corrected=v_corr if okgeo else None,util=U if okgeo else None,Asw_indic=Asreq if okgeo and a_d>0 else None,balanced_screen=okgeo&(qerr<=equilibrium_limit)&(merr<=equilibrium_limit),design_eligible=False)
