"""R03C computational reference: common-top T3 quadrature and elastic/Coulomb contact.
Port of the calculation used in the real project, not the native contact path.
SI kN, m, rad; displacement positive upwards. Not a design approval.
"""
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as la


def quadrature(xy, faces, area, thickness, ndof=None):
    xy, faces = np.asarray(xy, float), np.asarray(faces, int)
    area, thickness = np.asarray(area, float), np.asarray(thickness, float)
    nd = 6 * len(xy) if ndof is None else ndof
    if (xy.ndim != 2 or xy.shape[1] != 2 or faces.ndim != 2 or faces.shape[1] != 3
            or area.shape != (len(faces),) or thickness.shape != area.shape
            or not len(faces) or faces.min() < 0 or faces.max() >= len(xy)
            or nd < 6*len(xy) or not np.isfinite(np.r_[xy.ravel(), area, thickness]).all()
            or np.any(area <= 0) or np.any(thickness <= 0)):
        raise ValueError('Invalid physical mesh')
    W = np.eye(3)*.5+1/6
    A = np.repeat(area/3, 3)
    qxy = np.einsum('ij,tjk->tik', W, xy[faces]).reshape(-1, 2)
    G = []
    for k in range(3):
        cols = np.repeat(faces, 3, 0)*6+k
        r = np.repeat(np.arange(len(A)), 3)
        val = np.tile(W, (len(faces), 1)).ravel()
        g = sp.coo_matrix((val, (r, cols.ravel())), shape=(len(A), nd)).tocsr()
        if k < 2:
            g += sp.coo_matrix((val*np.repeat(thickness, 9)*(2*k-1),
                                (r, (cols+4-2*k).ravel())), shape=g.shape).tocsr()
        G.append(g)
    return A, G, np.c_[qxy, -np.repeat(thickness, 3)]


class ContactSystem:
    def __init__(self, stiffness, area, operators, points, *, kz, kt, mu):
        self.S = sp.csc_matrix(stiffness)
        self.A = np.asarray(area, float)
        self.G = tuple(sp.csr_matrix(g) for g in operators)
        self.points = np.asarray(points, float)
        self.ks, self.kt, self.mu = map(float, (kz, kt, mu))
        if (self.S.shape[0] != self.S.shape[1] or len(self.G) != 3
                or any(g.shape != (len(self.A), self.S.shape[0]) for g in self.G)
                or self.points.shape != (len(self.A), 3) or not len(self.A)
                or not np.isfinite(np.r_[self.A, self.points.ravel(), self.ks,self.kt,self.mu]).all()
                or np.any(self.A <= 0) or min(self.ks,self.kt) <= 0 or self.mu < 0
                or not np.isfinite(self.S.data).all() or any(not np.isfinite(g.data).all() for g in self.G)):
            raise ValueError('Invalid contact system')
        self.lu = la.splu((self.S+self.mk([np.full(len(self.A),self.kt)]*2+
                                         [np.full(len(self.A),self.ks)])).tocsc())

    def mk(self, weights):
        return sum(g.T@sp.diags(self.A*w)@g for g,w in zip(self.G,weights))

    def contact(self, u):
        x,y,w = [g@u for g in self.G]
        normal = self.ks*np.minimum(w,0)
        r = np.hypot(x,y)
        ratio = np.minimum(1, -self.mu*normal/np.maximum(self.kt*r,1e-30))
        return x,y,w,normal,ratio,r

    def residual(self, u, f):
        x,y,w,z,t,r = self.contact(u)
        return self.S@u+sum(g.T@(self.A*q) for g,q in zip(self.G,[self.kt*x*t,self.kt*y*t,z]))-f

    def tangent(self, u):
        G,A,kt,ks,mu = self.G,self.A,self.kt,self.ks,self.mu
        x,y,w,z,t,r = self.contact(u)
        active=w<0; slip=(t<1-1e-10)&active; stick=active&~slip
        if not np.any(slip):
            # With no sliding points all four coupling terms vanish exactly.
            horizontal=kt*active
            return (self.S+self.mk([horizontal,horizontal,ks*active])).tocsc()
        ux=x/np.maximum(r,1e-30); uy=y/np.maximum(r,1e-30)
        dxx=kt*(stick+slip*t*(1-ux**2)); dyy=kt*(stick+slip*t*(1-uy**2)); dxy=-kt*slip*t*ux*uy
        J=self.S+self.mk([dxx,dyy,ks*active])
        J+=G[0].T@sp.diags(A*dxy)@G[1]+G[1].T@sp.diags(A*dxy)@G[0]
        J+=G[0].T@sp.diags(-A*mu*ks*slip*ux)@G[2]+G[1].T@sp.diags(-A*mu*ks*slip*uy)@G[2]
        return J.tocsc()

    def solve(self, f, applied_wrench):
        f, WR = np.asarray(f,float), np.asarray(applied_wrench,float)
        if f.shape != (self.S.shape[0],) or WR.shape != (6,) or not np.isfinite(np.r_[f,WR]).all():
            raise ValueError('Invalid applied load')
        if WR[2]>=0 or np.hypot(*WR[:2])>self.mu*(-WR[2])+1e-7:
            raise ValueError('Global contact equilibrium impossible')
        u=self.lu.solve(f); tol=max(1e-8,1e-8*np.linalg.norm(f))
        norm=np.linalg.norm(self.residual(u,f))
        for it in range(70):
            if norm<tol: break
            rhs=-self.residual(u,f)
            # Fully sliding contacts can lose tangential stiffness in the
            # slip direction. Retry a stalled Newton step with the existing
            # elastic factorization, always testing the true contact residual.
            accepted=False
            for retry in (False,True):
                if retry:
                    _,_,w,_,ratio,_=self.contact(u)
                    if not np.any((w<0)&(ratio<1-1e-10)):
                        break
                    delta=self.lu.solve(rhs)
                else:
                    try: delta=la.splu(self.tangent(u)).solve(rhs)
                    except RuntimeError: continue
                if not np.all(np.isfinite(delta)) or np.max(abs(delta))>1e3:
                    continue
                alpha=1.
                for _ in range(15):
                    trial=u+alpha*delta; n1=np.linalg.norm(self.residual(trial,f))
                    if n1<norm*(1-1e-5*alpha) or n1<tol:
                        accepted=True
                        break
                    alpha*=.5
                if accepted: break
            if not accepted: break
            u=trial; norm=n1
        if not np.isfinite(norm) or norm>=max(1e-5,1e-7*np.linalg.norm(f)):
            raise RuntimeError('Contact did not converge')
        x,y,w,z,t,r=self.contact(u)
        rf=-np.array([self.kt*x*t,self.kt*y*t,z]).T*self.A[:,None]
        RR=np.r_[rf.sum(0),np.cross(self.points,rf).sum(0)]
        err=float(np.max(abs(RR+WR)))
        if err>.005 or err/max(1.,np.max(abs(WR)))>1e-6:
            raise RuntimeError('Global equilibrium residual not accepted')
        return dict(u=u, pressure=-z, reaction=rf, residual=norm, equilibrium_error=err,
                    relaxed=bool(norm>=tol), iterations=it, design_eligible=False)
