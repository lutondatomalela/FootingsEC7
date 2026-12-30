"""Reference H/I physical section demands. SI resultants per metre.
No punching or coupled shell resistance approval. Invalid cuts fail closed.
"""
import numpy as np
import shapely as s
from shapely.geometry import LineString


def local_stress(st, angle_deg):
    a=np.deg2rad(angle_deg); c,t=np.cos(a),np.sin(a)
    def rotate(i):
        x,y,z=st[...,i],st[...,i+1],st[...,i+2]
        return x*c*c+y*t*t+2*z*c*t,x*t*t+y*c*c-2*z*c*t,(y-x)*c*t+z*(c*c-t*t)
    return np.stack([*rotate(0),*rotate(3),st[...,6]*c+st[...,7]*t,-st[...,6]*t+st[...,7]*c],axis=-1)


class CutOverlapError(ValueError):
    """Line has full coverage but multiple element traces on its length."""


class SectionField:
    def __init__(self, xy, faces, thickness, stress, *, origin, angle_deg, nominal_h):
        xy,faces,h,st=np.asarray(xy,float),np.asarray(faces,int),np.asarray(thickness,float),np.asarray(stress,float)
        if (xy.ndim!=2 or xy.shape[1]!=2 or faces.ndim!=2 or faces.shape[1]!=3 or not len(faces)
                or faces.min()<0 or faces.max()>=len(xy) or h.shape!=(len(faces),) or st.ndim!=4
                or st.shape[1:]!=(len(faces),3,8) or np.any(h<=0) or nominal_h<=0
                or not np.isfinite(np.r_[xy.ravel(),h,st.ravel(),origin,angle_deg,nominal_h]).all()):
            raise ValueError('Invalid section field')
        self.cells=s.polygons(xy[faces]);self.tree=s.STRtree(self.cells)
        if np.any(s.area(self.cells)<=0):
            raise ValueError('Degenerate section element')
        self.local=local_stress(st.mean(2),angle_deg)
        self.extra=abs(self.local[:,:,:3])*abs(h-nominal_h)[None,:,None]/2
        self.origin=np.asarray(origin,float);a=np.deg2rad(angle_deg)
        self.R=np.array([[np.cos(a),np.sin(a)],[-np.sin(a),np.cos(a)]])
        self.H=nominal_h

    def cut(self, direction, x, lo, hi, *, d_region, elu, outer_depths_mm):
        if direction not in ('X','Y') or not np.isfinite([x,lo,hi]).all() or hi<=lo:
            raise ValueError('Invalid physical cut')
        j='XY'.index(direction); p0=[x,lo] if j==0 else [lo,x];p1=[x,hi] if j==0 else [hi,x]
        line=LineString([self.origin+np.array(p0)@self.R,self.origin+np.array(p1)@self.R])
        ii=self.tree.query(line,predicate='intersects');ll=s.length(s.intersection(self.cells[ii],line));nz=ll>1e-9;ii,ll=ii[nz],ll[nz]
        if not len(ii) or ll.sum()<line.length-1e-4:
            raise ValueError('Cut coverage incomplete')
        # A gap can exactly cancel an overlap in the sum of the lengths.
        covered=s.union_all(s.intersection(self.cells[ii],line)).length
        if covered<line.length-1e-4:
            raise ValueError('Cut coverage incomplete despite overlapping traces')
        if ll.sum()>line.length+1e-4:
            raise CutOverlapError('Cut has multiple element traces')
        av=np.einsum('ctk,t->ck',self.local[:,ii,:],ll/ll.sum())
        av[:,2]=np.einsum('ct,t->c',abs(self.local[:,ii,2]),ll/ll.sum())
        av[:,5]=np.einsum('ct,t->c',abs(self.local[:,ii,5]),ll/ll.sum())
        ex=np.einsum('ctk,t->ck',self.extra[:,ii,:],ll/ll.sum())
        m=np.maximum(0,np.stack([-av[:,3+j]+av[:,5],av[:,3+j]+av[:,5]],axis=1))+ex[:,j,None]+ex[:,2,None]
        bl=line.difference(d_region);blen=bl.length;V=np.zeros(len(av));nt=V.copy();valid=False
        if blen>=min(.25,.5*line.length):
            zz=s.length(s.intersection(self.cells[ii],bl))
            if abs(zz.sum()-blen)<1e-4 and np.any(zz>1e-10):
                V=np.einsum('ct,t->c',abs(self.local[:,ii,6+j]),zz/zz.sum())
                nt=np.einsum('ct,t->c',np.maximum(0,self.local[:,ii,j]+abs(self.local[:,ii,2])),zz/zz.sum());valid=True
        elu=np.asarray(elu,bool);z=np.asarray(outer_depths_mm,float)
        if elu.shape!=(len(av),) or z.shape!=(2,) or not np.isfinite(z).all() or np.any(z<=0) or np.any(z>=1000*self.H):raise ValueError('Invalid cut design inputs')
        shifted=m.copy();shifted[elu]+=.45*(self.H-z/1000)[None,:]*V[elu,None]
        return dict(width=line.length,b_width=blen,b_valid=valid,moment=m,shifted_moment=shifted,normal_plus=av[:,j]+av[:,2],normal_minus=av[:,j]-av[:,2],shear=V,tension=nt)

    def cut_traces(self, direction, x, lo, hi, *, d_region, elu, outer_depths_mm):
        """Nominal cut, or both one-sided traces at a shared mesh edge.
        Offsets of 1 micrometre are a numerical sampling convention, not a
        physical section displacement. Both full-cover traces must succeed;
        genuine gaps/overlapping elements are not repaired or ignored.
        """
        kw=dict(d_region=d_region,elu=elu,outer_depths_mm=outer_depths_mm)
        try:return [(0.,self.cut(direction,x,lo,hi,**kw))]
        except CutOverlapError:
            offset=1e-6
            return [(side,self.cut(direction,x+side,lo,hi,**kw)) for side in (-offset,offset)]
