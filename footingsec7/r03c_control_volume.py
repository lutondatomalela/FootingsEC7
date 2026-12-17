"""Physical control-volume external resultants for R03C (kN, m, kNm).
Integrates clipped T3 soil and dead load, plus explicit point/line actions and
beam ports. No certification of continuum tractions or D-region resistance.
"""
from dataclasses import dataclass
import numpy as np
import shapely as s
from shapely.geometry import Point,LineString


@dataclass(frozen=True)
class Applied:
    geometry: object       # Point or uniform LineString in the same XY frame
    wrench: np.ndarray     # (variants,6) total action about geometry centroid, z
    z: float = 0.
    port_reference: tuple | None = None  # explicit beam-face centroid XY


class ControlVolumes:
    def __init__(self,xy,faces,h,u,*,kz,kt,mu,dead_kpa,factors,actions):
        xy,fs,h,u=np.asarray(xy,float),np.asarray(faces,int),np.asarray(h,float),np.asarray(u,float)
        dead,factors=np.asarray(dead_kpa,float),np.asarray(factors,float)
        if (xy.ndim!=2 or xy.shape[1]!=2 or fs.ndim!=2 or fs.shape[1]!=3 or not len(fs)
                or fs.min()<0 or fs.max()>=len(xy) or u.ndim!=3 or u.shape[1:]!=(len(xy),6) or not len(u)
                or h.shape!=(len(fs),) or dead.shape!=h.shape or factors.shape!=(len(u),)
                or not all(np.isfinite(v).all() for v in (xy,h,u,dead,factors,[kz,kt,mu]))
                or np.any(h<=0) or np.any(dead<0) or np.any(factors<0) or min(kz,kt)<=0 or mu<0):raise ValueError('Invalid control-volume field')
        self.xy,self.fs,self.h,self.u=xy,fs,h,u;self.tri=xy[fs];self.cells=s.polygons(self.tri);self.tree=s.STRtree(self.cells)
        self.inv=np.linalg.inv(np.transpose(self.tri[:,1:]-self.tri[:,:1],(0,2,1)));self.used=s.union_all(self.cells)
        if abs(self.used.area-s.area(self.cells).sum())>1e-6:raise ValueError('Overlapping physical cells')
        self.kz,self.kt,self.mu=kz,kt,mu;self.dead,self.factors=dead,factors;self.actions=tuple(actions)
        for a in self.actions:
            if (a.geometry.geom_type not in ('Point','LineString','MultiLineString') or a.geometry.is_empty or not a.geometry.is_valid
                    or (a.geometry.geom_type!='Point' and a.geometry.length<=1e-10)
                    or np.asarray(a.wrench).shape!=(len(u),6) or not np.isfinite(a.wrench).all() or not np.isfinite(a.z)
                    or (a.port_reference is not None and (a.geometry.geom_type=='Point' or np.asarray(a.port_reference).shape!=(2,) or not np.isfinite(a.port_reference).all()))
                    or not self.used.buffer(1e-6).covers(a.geometry)):raise ValueError('Invalid or outside-domain physical action')

    def integrate(self,region,reference,*,point_on_cut='reject'):
        """Resultants about supplied XYZ. Legacy replay may explicitly include
        a point on an internal boundary; default rejects ambiguous cuts.
        Ports uniformly distribute a resultant transported to each line point.
        """
        ref=np.asarray(reference,float)
        if (region.geom_type not in ('Polygon','MultiPolygon') or not region.is_valid or region.area<1e-8
                or ref.shape!=(3,) or not np.isfinite(ref).all() or point_on_cut not in ('reject','include')
                or region.difference(self.used.buffer(1e-7)).area>1e-7):raise ValueError('Invalid control volume')
        ii0=self.tree.query(region,predicate='intersects');pieces=s.intersection(self.cells[ii0],region);pc=[];owners=[];ar=[]
        for it,piece in zip(ii0,pieces):
            if piece.area<1e-11:continue
            for trp in s.get_parts(s.constrained_delaunay_triangles(piece)):
                if trp.area<1e-12:continue
                txy=np.array(trp.exterior.coords)[:3];pc.extend((np.eye(3)*.5+1/6)@txy);owners.extend([it]*3);ar.extend([trp.area/3]*3)
        pc=np.asarray(pc);ii=np.asarray(owners,int);ar=np.asarray(ar)
        if not len(ii) or abs(ar.sum()-region.area)>1e-5:raise ValueError('Physical area not conserved')
        vv=np.einsum('tij,tj->ti',self.inv[ii],pc-self.tri[ii,0]);W=np.c_[1-vv.sum(1),vv]
        if W.min()<-1e-6:raise ValueError('Invalid physical quadrature')
        uu=np.einsum('ctjk,tj->ctk',self.u[:,self.fs[ii],:],W);hh=self.h[ii];bx=uu[:,:,0]-hh*uu[:,:,4];by=uu[:,:,1]+hh*uu[:,:,3]
        pr=np.maximum(0,-self.kz*uu[:,:,2]);ratio=np.minimum(1,self.mu*pr/np.maximum(self.kt*np.hypot(bx,by),1e-30));fr=np.stack([-self.kt*bx*ratio,-self.kt*by*ratio,pr],-1)*ar[None,:,None]
        rf=fr.sum(1);rm=np.cross((np.c_[pc,-hh]-ref)[None,:,:],fr).sum(1);soil=rf.copy();df=np.zeros_like(fr);df[:,:,2]=-self.factors[:,None]*self.dead[ii]*ar
        rf+=df.sum(1);rm+=np.cross((np.c_[pc,np.zeros(len(ii))]-ref)[None,:,:],df).sum(1);count=0
        for a in self.actions:
            geom=a.geometry
            if geom.geom_type=='Point':
                if not region.buffer(1e-8).covers(geom):continue
                if point_on_cut=='reject' and region.boundary.distance(geom)<1e-8 and self.used.boundary.distance(geom)>1e-7:raise ValueError('Point action on internal control boundary')
                f=1.;pc0=np.array(geom.coords[0])
            else:
                part=geom.intersection(region.buffer(1e-8) if a.port_reference is not None else region);f=part.length/geom.length
                if f<(1e-9 if a.port_reference is not None else 1e-10):continue
                pc0=np.asarray(a.port_reference) if a.port_reference is not None else np.array(part.centroid.coords[0])
            v=np.asarray(a.wrench)*f;rf+=v[:,:3];rm+=v[:,3:]+np.cross(np.r_[pc0,a.z]-ref,v[:,:3]);count+=1
        return dict(F=rf,M=rm,soil=soil,source_count=count,area_m2=float(ar.sum()),design_eligible=False)
