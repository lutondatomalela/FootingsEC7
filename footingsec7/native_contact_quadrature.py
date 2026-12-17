"""Independent physical reconstruction of archived lumped spring tractions.

Positive shape-function quadrature (T3 and affine Q4). This does NOT replace
spring reactions, correct a residual, or qualify resistance. A first-moment
difference with the lumped FE model is measured, not suppressed.
"""
import numpy as np

POLICY = 'NATIVE_CONTACT_SHAPE_QUADRATURE_1'
EPS = 1e-8
_G = 1 / np.sqrt(3)
_Q4 = np.array([[(1-r)*(1-s), (1+r)*(1-s), (1+r)*(1+s), (1-r)*(1+s)]
                for r in (-_G, _G) for s in (-_G, _G)]) / 4
_T3 = np.array([[2/3,1/6,1/6],[1/6,2/3,1/6],[1/6,1/6,2/3]])


def integrate_contact(xy, density, origin):
    """Batched full elements; force and transported moment, no free couple.

    T3 three-point degree-two rule; affine Q4 tensor two-point Gauss rule.
    Both integrate the interpolated traction and its first moment exactly.
    """
    x=np.asarray(xy,float); q=np.asarray(density,float); o=np.asarray(origin,float)
    if (x.ndim!=3 or x.shape[1] not in (3,4) or x.shape[2]!=2 or
            q.shape!=(*x.shape[:2],3) or o.shape!=(2,) or not np.isfinite(x).all()
            or not np.isfinite(q).all() or not np.isfinite(o).all() or np.any(q[:,:,2]<0)):
        raise ValueError('Invalid element/contact geometry or tensile normal traction.')
    k=x.shape[1]; a=x-x[:,0:1]; edges=np.roll(a,-1,axis=1)-a
    cross=edges[:,:,0]*np.roll(edges[:,:,1],-1,axis=1)-edges[:,:,1]*np.roll(edges[:,:,0],-1,axis=1)
    if np.any(cross<=0):raise ValueError('Nonpositive orientation or nonconvex/degenerate element.')
    area=(a[:,:,0]*np.roll(a[:,:,1],-1,axis=1)-a[:,:,1]*np.roll(a[:,:,0],-1,axis=1)).sum(axis=1)/2
    if k==4 and np.any(np.linalg.norm(x[:,2]-x[:,1]-x[:,3]+x[:,0],axis=1)>EPS):
        raise ValueError('Non-affine Q4 not qualified.')
    if np.any(area<=0):raise ValueError('Nonpositive area.')
    N=_T3 if k==3 else _Q4
    pos=np.einsum('gi,eij->egj',N,x-o); f=np.einsum('gi,eij->egj',N,q)*area[:,None,None]/len(N)
    moment=np.cross(np.concatenate((pos,np.zeros((*pos.shape[:2],1))),axis=2),f)
    continuous=np.concatenate((f.sum(axis=1),moment.sum(axis=1)),axis=1)
    lf=q*area[:,None,None]/k; lm=np.cross(np.concatenate((x-o,np.zeros((*x.shape[:2],1))),axis=2),lf)
    lumped=np.concatenate((lf.sum(axis=1),lm.sum(axis=1)),axis=1)
    if not np.allclose(continuous[:,:3],lumped[:,:3],atol=1e-10,rtol=1e-10):raise ValueError('Force conservation failed.')
    return continuous,lumped,area


class ContactShapeField:
    def __init__(self,rows,points):
        self.points={p['node']:p for p in points}
        if len(self.points)!=len(points) or not points:raise ValueError('Missing or duplicate contact nodes.')
        tags=list(self.points); ids={t:i for i,t in enumerate(tags)}
        self.xy=np.array([[p['x_m'],p['y_m']] for p in points],float)
        self.area=np.array([p['area_m2'] for p in points],float)
        self.reactions=np.array([[p['soil_Rx_kN'],p['soil_Ry_kN'],p['soil_R_kN']] for p in points],float)
        if not np.isfinite(self.area).all() or np.any(self.area<=0) or not np.isfinite(self.reactions).all():raise ValueError('Invalid contact areas/reactions.')
        self.density=self.reactions/self.area[:,None]
        self.groups=[]; shares=np.zeros(len(tags)); seen=set()
        for k in (3,4):
            rr=[r for r in rows if len(r['node_tags'])==k]
            if not rr:continue
            jj=np.array([[ids[t] for t in r['node_tags']] for r in rr]); xx=self.xy[jj]
            if any(r['element'] in seen for r in rr) or len({r['element'] for r in rr})!=len(rr):raise ValueError('Duplicate element.')
            seen.update(r['element'] for r in rr)
            if not np.allclose(xx,np.array([r['corners'] for r in rr]),atol=EPS,rtol=0):raise ValueError('Element corners and contact nodes differ.')
            cont,lump,area=integrate_contact(xx,self.density[jj],[0,0]);np.add.at(shares,jj.ravel(),np.repeat(area/k,k))
            self.groups.append((jj,xx))
        if len(seen)!=len(rows) or not np.allclose(shares,self.area,atol=1e-9,rtol=1e-7):raise ValueError('Element areas do not recover spring areas.')

    def cut(self,origin,normal):
        o=np.asarray(origin,float);n=np.asarray(normal,float)
        if o.shape!=(2,) or n.shape!=(2,) or not np.isfinite(np.r_[o,n]).all() or abs(np.linalg.norm(n)-1)>EPS:raise ValueError('Invalid cut.')
        a=np.zeros((2,6));b=a.copy();areas=np.zeros(2)
        for jj,x in self.groups:
            d=(x-o)@n
            if np.any((d.min(axis=1)<-EPS)&(d.max(axis=1)>EPS)) or np.any(np.max(abs(d),axis=1)<=EPS):raise ValueError('Nonconforming cut.')
            c,l,w=integrate_contact(x,self.density[jj],o);s=(d.max(axis=1)>EPS).astype(int)
            np.add.at(a,s,c);np.add.at(b,s,l);np.add.at(areas,s,w)
        if min(areas)<=0:raise ValueError('No interior cut.')
        r=self.reactions; total=np.r_[r.sum(axis=0),np.cross(np.c_[self.xy-o,np.zeros(len(r))],r).sum(axis=0)]
        # Independent check of the actual spring force AND moment, not a repair.
        if not np.allclose(b.sum(axis=0),total,atol=1e-7,rtol=1e-7):raise ValueError('Lumped partition does not conserve archived spring wrench.')
        return dict(policy=POLICY,design_eligible=False,sides=[dict(side=s,area_m2=float(areas[i]),shape_ground=a[i].tolist(),lumped_ground=b[i].tolist(),moment_difference=(a[i]-b[i]).tolist()) for i,s in enumerate((-1,1))],whole_shape_minus_lumped=(a.sum(axis=0)-total).tolist())
