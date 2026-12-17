"""Independent fixed physical band transfer (diagnostic, no resistance credit).

For alpha(x)=clip(1/2 - sign*d(x)/width,0,1), the work of the
native element forces against alpha times a rigid virtual motion gives
an averaged discrete section resultant. It is not a sharp stress trace.
No external forces are used in recovering the element resultant, and no
residual redistribution or fitted tolerance is used. Physical sources
and reconstructed contact are integrated separately with the same alpha.
"""
import numpy as np
import shapely
from shapely.geometry import Polygon
from shapely.geometry.polygon import orient

POLICY='NATIVE_FIXED_BAND_VIRTUAL_WORK_1'

def ramp(distance,width,side):
    if not np.isfinite(width) or width<=0 or side not in (-1,1):raise ValueError('Invalid band.')
    return np.clip(.5+side*np.asarray(distance,float)/width,0.,1.)

def wrenches(xy,f,origin):
    f=np.asarray(f,float);xy=np.asarray(xy,float);o=np.asarray(origin,float)
    if xy.shape!=(*f.shape[:-1],2) or f.shape[-1]!=6 or o.shape!=(2,) or not np.isfinite(f).all() or not np.isfinite(xy).all() or not np.isfinite(o).all():raise ValueError('Invalid native wrench.')
    w=f.copy();r=xy-o;w[...,3:]+=np.cross(np.concatenate((r,np.zeros((*r.shape[:-1],1))),axis=-1),f[...,:3]);return w

class NativeBandField:
    def __init__(self,rows):
        groups={};tags=set();node_xy={}
        for r in rows:
            tag=r['element'];ids=r['node_tags'];xy=np.asarray(r['corners'],float);f=np.asarray(r['global_nodal_forces'],float);k=len(ids)
            if k not in (3,4) or tag in tags or len(set(ids))!=k or xy.shape!=(k,2) or f.shape!=(k,6):raise ValueError('Invalid native element identity.')
            tags.add(tag)
            for i,p in zip(ids,xy):
                if i in node_xy and not np.allclose(p,node_xy[i],atol=1e-8,rtol=0):raise ValueError('Inconsistent node coordinates.')
                node_xy[i]=p
            groups.setdefault(k,[]).append((xy,f))
        if not groups:raise ValueError('Empty native element field.')
        self.groups=[]
        for k,rr in groups.items():
            xy=np.asarray([a for a,b in rr]);f=np.asarray([b for a,b in rr]);rel=xy-xy.mean(axis=1)[:,None,:];w=wrenches(rel,f,[0,0]);err=w.sum(axis=1)
            if np.any(abs(err)>1e-6+1e-7*abs(w).sum(axis=1)):raise ValueError('Native element rigid-body equilibrium failed.')
            self.groups.append((xy,f))
        self.nodes=node_xy

    def transfer(self,origin,normal,width,side):
        o=np.asarray(origin,float);n=np.asarray(normal,float)
        if n.shape!=(2,) or not np.isfinite(n).all() or abs(np.linalg.norm(n)-1)>1e-8:raise ValueError('Invalid normal.')
        flow=np.zeros(6);full=np.zeros(6);counts=0;resolution=0.
        for xy,f in self.groups:
            d=(xy-o)@n;a=ramp(d,width,side);transition=(a.max(axis=1)>0)&(a.min(axis=1)<1)&(np.ptp(a,axis=1)>1e-12);inside=(a.min(axis=1)>=1)
            w=wrenches(xy,f,o);flow+=np.einsum('ij,ijk->k',a[transition],w[transition]);full+=w[inside].sum(axis=(0,1));counts+=int(transition.sum())
            if transition.any():resolution=max(resolution,float(np.ptp(d[transition],axis=1).max()/width))
        if not counts:raise ValueError('No elements crossing the transition band.')
        return dict(transfer=flow.tolist(),complete_element_residual=full.tolist(),transition_elements=counts,max_normal_span_over_band=resolution,design_eligible=False)

def _polygon_moments(g,origin):
    """Signed polygon integrals 1,x,y,x²,xy,y² about origin. Handles holes."""
    ans=np.zeros(6)
    if g.is_empty:return ans
    if g.geom_type!='Polygon':
        if hasattr(g,'geoms'):
            for v in g.geoms:ans+=_polygon_moments(v,origin)
        return ans
    g=orient(g,sign=1.)
    for ring in [g.exterior,*g.interiors]:
        v=np.asarray(ring.coords,float)-origin;x,y=v[:-1].T;u,t=v[1:].T;c=x*t-u*y
        ans+=np.array([c.sum()/2,((x+u)*c).sum()/6,((y+t)*c).sum()/6,((x*x+x*u+u*u)*c).sum()/12,((2*x*y+x*t+u*y+2*u*t)*c).sum()/24,((y*y+y*t+t*t)*c).sum()/12])
    return ans

def _weighted_polygon(g,origin,normal,width,side,band,full):
    """Exact integral alpha and alpha*(x-origin), using quadratic moments."""
    if g.is_empty:return np.zeros(3)
    A=_polygon_moments(g.intersection(full),origin);B=_polygon_moments(g.intersection(band),origin);nx,ny=normal;f=side/width
    return A[:3]+.5*B[:3]+f*np.array([nx*B[1]+ny*B[2],nx*B[3]+ny*B[4],nx*B[4]+ny*B[5]])

def _weighted_wrench(m,v):
    """m=(integral alpha, integral alpha*r_x, integral alpha*r_y)."""
    v=np.asarray(v,float);return np.r_[m[0]*v[:3],m[0]*v[3:]+np.cross([m[1],m[2],0.],v[:3])]

class PhysicalBandReference:
    """Integrate physical PlateField sources and reconstructed contact exactly.
    Uses original tributary density, not an interpolation of native nodal force
    residuals. The contact model remains piecewise constant and diagnostic.
    """
    def __init__(self,field):
        self.f=field;self.centroid=np.array([field.p.x,field.p.y]);a=np.deg2rad(field.p.angle_deg);self.R=np.array([[np.cos(a),-np.sin(a)],[np.sin(a),np.cos(a)]]);self.xy=np.asarray([[p.x,p.y] for p in field.cell_centres]);self.bounds=shapely.bounds(field.cells);self.base_coords=np.asarray(field.base.exterior.coords)
    def integrate(self,origin,normal,width,side):
        f=self.f;o=self.R.T@(np.asarray(origin)-self.centroid);n=self.R.T@np.asarray(normal);t=np.array([-n[1],n[0]]);span=float(np.max(np.linalg.norm(self.base_coords-o,axis=1))+width+1);v=side*n
        def region(a,b):return Polygon([o+a*v-span*t,o+a*v+span*t,o+b*v+span*t,o+b*v-span*t])
        band=region(-width/2,width/2);full=region(width/2,span)
        b=self.bounds;corners=np.stack([b[:,[0,1]],b[:,[0,3]],b[:,[2,1]],b[:,[2,3]]],axis=1);d=(corners-o)@v;inside=d.min(axis=1)>=width/2;cross=(d.max(axis=1)>-width/2)&~inside
        # All full cells have exact area and centroid; only intersecting cells
        # require clipping. Work in pad-local coordinates for accuracy.
        m=np.zeros((len(b),3));m[inside,0]=f.area[inside];m[inside,1:]=f.area[inside,None]*(self.xy[inside]-o)
        for i in np.flatnonzero(cross):m[i]=_weighted_polygon(f.cells[i],o,n,width,side,band,full)
        m[:,1:]=m[:,1:]@self.R.T;density=f.density;ground=np.r_[m[:,0]@density,np.cross(np.c_[m[:,1:],np.zeros(len(m))],density).sum(axis=0)]
        area_m=_weighted_polygon(f.base,o,n,width,side,band,full);area_m[1:]=self.R@area_m[1:]
        applied=np.zeros(6)
        for s in f.areas:applied+=_weighted_wrench(area_m/f.base.area,[s.Hx_kN,s.Hy_kN,-s.N_kN,-s.Mx_kNm,s.My_kNm,s.Mz_kNm])
        for p,_,w in f.points:
            d=np.asarray(p.coords[0])-o;applied+=_weighted_wrench(ramp(d@n,width,side)*np.r_[1.,self.R@d],w)
        for line,s in f.lines:
            a,b=np.asarray(line.coords)[[0,-1]];d0=(a-o)@n;dd=(b-a)@n;ts=[0.,1.]
            if abs(dd)>1e-12:ts+= [q for z in (-width/2,width/2) if 0<(q:=(z-d0)/dd)<1]
            ts=sorted(ts);mline=np.zeros(3)
            for lo,hi in zip(ts,ts[1:]):
                for g in (.5-.5/np.sqrt(3),.5+.5/np.sqrt(3)):
                    r=a+(lo+g*(hi-lo))*(b-a)-o;mline+=(hi-lo)/2*ramp(r@n,width,side)*np.r_[1.,self.R@r]
            applied+=_weighted_wrench(mline,[s.Hx_kN,s.Hy_kN,-s.N_kN,-s.Mx_kNm,s.My_kNm,s.Mz_kNm])
        if abs(m[:,0].sum()-area_m[0])>max(1e-7,1e-7*f.base.area):raise ValueError('Band weighted area not conserved.')
        return dict(ground=ground.tolist(),applied=applied.tolist(),external=(ground+applied).tolist(),weighted_area_m2=float(area_m[0]),design_eligible=False)

# Degree-four positive triangle quadrature (weights sum to one). Polygon
# clipping only determines integration subdomains, not structural FE nodes.
_BARY=np.array([[a,b,c] for x,y in ((.445948490915965,.108103018168070),(.091576213509771,.816847572980458)) for a,b,c in ((x,x,y),(x,y,x),(y,x,x))])
_W=np.repeat([.223381589678011,.109951743655322],3)

class NativeStressBand:
    """Coarea integral of independent raw native stress resultants in fixed band.

    This is the average of parallel sharp shell traces, about a single fixed
    origin, with no external loads or nodal force balancing. Exact for affine
    T3 and affine-mapped Q4 reconstructed fields (polynomial degree <=3).
    Non-affine Q4 is deliberately unsupported by this diagnostic.
    """
    def __init__(self,rows,thickness):
        from .continuous_physical_cuts import TriangleSectionField
        if not np.isfinite(thickness) or thickness<=0:raise ValueError('Invalid thickness.')
        self.rows=[];self.cells=[]
        for r in rows:
            xy=np.asarray(r['corners'],float);k=len(xy);cell=Polygon(xy)
            if k not in (3,4) or not cell.is_valid or cell.area<=1e-12 or not np.isfinite(xy).all():raise ValueError('Invalid stress cell.')
            if k==3:
                tr=TriangleSectionField(xy,r['raw_local_section_resultants'],thickness);inv=tr.inv;v=tr.nodal_raw.copy();factor=tr.shear_factor
            else:
                # Native block2D production candidate is affine. Do not apply
                # this exact polynomial integrator to a distorted Q4 map.
                J=np.column_stack([xy[1]-xy[0],xy[3]-xy[0]])
                if np.linalg.norm(xy[2]-xy[0]-J[:,0]-J[:,1])>1e-8*max(1.,np.linalg.norm(J)):raise ValueError('Non-affine Q4: stress band unavailable.')
                if np.linalg.det(J)<=1e-12:raise ValueError('Q4 orientation invalid.')
                inv=np.linalg.inv(J);v=np.asarray(r['global_gauss'],float);factor=1.
                if v.shape!=(4,8) or not np.isfinite(v).all():raise ValueError('Invalid Q4 Gauss field.')
            self.rows.append((xy[0],inv,v,factor,k));self.cells.append(cell)
        if not self.cells:raise ValueError('No stress cells.')
        self.cells=np.asarray(self.cells,dtype=object);self.tree=shapely.STRtree(self.cells);self.bounds=shapely.bounds(self.cells)

    def integrate(self,origin,normal,width):
        o=np.asarray(origin,float);n=np.asarray(normal,float)
        if o.shape!=(2,) or n.shape!=(2,) or not np.isfinite(np.r_[o,n,width]).all() or abs(np.linalg.norm(n)-1)>1e-8 or width<=0:raise ValueError('Invalid stress band.')
        t=np.array([-n[1],n[0]]);span=float(np.max(np.abs(self.bounds-o[[0,1,0,1]]))+width+1)*2
        a=o-width/2*n;b=o+width/2*n;band=Polygon([a-span*t,b-span*t,b+span*t,a+span*t]);ids=self.tree.query(band,predicate='intersects');polys=shapely.intersection(self.cells[ids],band)
        chunks=[];owners=[];weights=[];areas=0.
        for i,g in zip(ids,polys):
            if g.area<=1e-12:continue
            if g.geom_type!='Polygon' or g.interiors or abs(g.convex_hull.area-g.area)>max(1e-10,g.area*1e-8):raise ValueError('Invalid convex stress integration subdomain.')
            v=np.asarray(g.exterior.coords)[:-1];a0=v[0];tri=np.stack([np.broadcast_to(a0,(len(v)-2,2)),v[1:-1],v[2:]],axis=1);d=tri[:,1]-tri[:,0];e=tri[:,2]-tri[:,0];A=np.abs(d[:,0]*e[:,1]-d[:,1]*e[:,0])/2;areas+=g.area
            if abs(A.sum()-g.area)>max(1e-10,1e-8*g.area):raise ValueError('Band integration area mismatch.')
            pts=np.einsum('ij,tjk->tik',_BARY,tri).reshape(-1,2);ww=(A[:,None]*_W[None,:]).ravel();chunks.append(pts);owners.append(np.full(len(pts),int(i)));weights.append(ww)
        if not chunks:raise ValueError('Empty stress band.')
        pts=np.concatenate(chunks);ids=np.concatenate(owners);weights=np.concatenate(weights);vals=np.zeros((len(pts),8));factors=np.ones(len(pts))
        # Batches are ordered by element; evaluate polynomial reconstruction.
        start=0
        for i,x in zip(owners,chunks):
            k0=int(i[0]);p0,inv,v,factor,k=self.rows[k0];uv=(x-p0)@inv.T;u,z=uv.T
            if k==3:
                N=np.c_[1-u-z,u,z]
                if N.min()<-1e-7:raise ValueError('T3 quadrature exterior.')
            else:
                if uv.min()<-1e-7 or uv.max()>1+1e-7:raise ValueError('Q4 quadrature exterior.')
                u=(2*u-1)*np.sqrt(3);z=(2*z-1)*np.sqrt(3);N=np.c_[(1-u)*(1-z),(1+u)*(1-z),(1+u)*(1+z),(1-u)*(1+z)]/4
            end=start+len(x);vals[start:end]=N@v;factors[start:end]=factor;start=end
        if abs(weights.sum()-areas)>max(1e-9,1e-8*areas):raise ValueError('Integration weights do not conserve area.')
        nx,ny=n
        def integrate_values(q):
            f=np.c_[q[:,0]*nx+q[:,2]*ny,q[:,2]*nx+q[:,1]*ny,q[:,6]*nx+q[:,7]*ny];m=np.c_[-q[:,5]*nx-q[:,4]*ny,q[:,3]*nx+q[:,5]*ny,np.zeros(len(q))]
            return weights@wrenches(pts,np.c_[f,m],o)/width
        raw=integrate_values(vals);eff=vals.copy();eff[:,6:]*=factors[:,None];effective=integrate_values(eff)
        return dict(stress_raw=raw.tolist(),stress_effective=effective.tolist(),integration_area_m2=areas,quadrature_points=len(pts),design_eligible=False)
