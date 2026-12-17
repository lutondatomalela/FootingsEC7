"""Independent FE element transfer for arbitrary physical planes.

The partition is defined by the *real nodal measures* of the frozen FE
model. It does not invent a continuous traction or move the plane to the
mesh. Internal forces from cut elements are summed independently of the
external action measure. Complete element residuals are retained, not used
as corrections. Point actions exactly on the plane have two one-sided limits.
"""
import numpy as np
from .nodal_cut_reference import EPS,reduce_wrench,vector

SCOPE=('Resultante 6D discreta de elementos atravessados; verificação independente '
       'contra ações nodais reais. Não demonstra distribuição contínua de tensão, '
       'resistência local, regiões D ou amarração.')
POLICY='ARBITRARY_ELEMENT_PARTITION_6D_1'

def partition_cut(mesh,origin,normal):
    o=vector(origin,2);n=vector(normal,2);mag=np.linalg.norm(n)
    if mag<=EPS:raise ValueError('Normal de corte inválida.')
    n=n/mag;t=np.array([-n[1],n[0]])
    d=(mesh.xy-o)@n;negative=d<-EPS;positive=d>EPS;on=~(negative|positive)
    base=dict(policy=POLICY,scope=SCOPE,design_eligible=False,continuum_qualified=False,origin_global=o.tolist(),normal_global=n.tolist(),coincident_nodes=int(on.sum()))
    if not negative.any() or not positive.any():return dict(base,status='SEM CORTE INTERIOR')
    if not mesh.available:return dict(base,status='FORÇAS INTERNAS NÃO ARQUIVADAS')
    ref=mesh.ref.cut(o,n);xy=mesh.xy[mesh.ids];force=mesh.force
    # Transport both independent sources to the physical origin before summing.
    w=force.copy();w[:,:,3:]+=np.cross(np.dstack((xy-o,np.zeros(xy.shape[:2]))),force[:,:,:3])
    complete=w.sum(axis=1);limits=[]
    for r in ref['limits']:
        assign=r['coincident_nodes_assigned_to'];neg=negative|(on&(assign==-1));parts=[]
        for sign,mask in ((-1,neg),(1,~neg)):
            m=mask[mesh.ids];cross=m.any(axis=1)&(~m).any(axis=1);full=m.all(axis=1)
            transfer=w[m&cross[:,None]].sum(axis=0);fullres=complete[full].sum(axis=0)
            ext=np.asarray(next(x['wrench_global'] for x in r['sides'] if x['side']==sign))
            resid=transfer-ext
            # Complete element residual is an independent diagnostic only.
            # Never include it in the transferred resultant to force balance.
            scale=np.maximum(1.,np.maximum(abs(transfer),abs(ext)))
            ok=bool(np.all(abs(resid)<=1e-5+1e-7*scale) and np.all(abs(fullres)<=1e-5+1e-7*scale))
            parts.append(dict(side=sign,crossing_elements=int(cross.sum()),complete_elements=int(full.sum()),element_transfer_global=transfer.tolist(),external_wrench_global=ext.tolist(),complete_element_residual=fullres.tolist(),residual_global=resid.tolist(),equilibrium=ok,N_tension_kN=float(sign*(transfer[:2]@n)),M_bottom_kNm=float(-sign*(transfer[3:5]@t)),Vz_kN=float(transfer[2])))
        limits.append(dict(coincident_nodes_assigned_to=assign,sides=parts,equilibrium=bool(r['equilibrium'] and all(s['equilibrium'] for s in parts))))
    ok=all(l['equilibrium'] for l in limits)
    return dict(base,status='RESULTANTE DISCRETA 6D EQUILIBRADA — CONDICIONAL' if ok else 'EQUILÍBRIO DISCRETO NÃO DEMONSTRADO',equilibrium=ok,limits=limits,coincident_wrench=ref['coincident_wrench'])

class PartitionPlan:
    """Immutable geometric masks for all arbitrary cuts of ONE physical plate.
    Sparse multiplication of *current* element/nodal wrenches. Revalidates
    geometry and topology before every use; no force or candidate caching.
    """
    def __init__(self,mesh,stations):
        from scipy.sparse import csr_matrix
        self.xy=mesh.xy.copy();self.ids=mesh.ids.copy();self.origin=self.xy.mean(axis=0);self.stations=[];self.metadata=[];ri=[];ci=[];ni=[];nj=[];fi=[];fj=[];self.transports=[];self.normal=[]
        for origin,normal in stations:
            o=vector(origin,2);n=vector(normal,2);mag=np.linalg.norm(n)
            if mag<=EPS:raise ValueError('Normal inválida.')
            n=n/mag;d=(self.xy-o)@n;negative=d<-EPS;positive=d>EPS;on=~(negative|positive);base=dict(policy=POLICY,scope=SCOPE,design_eligible=False,continuum_qualified=False,origin_global=o.tolist(),normal_global=n.tolist(),coincident_nodes=int(on.sum()));limits=[]
            if negative.any() and positive.any():
                for assign in ((-1,1) if on.any() else (0,)):
                    neg=negative|(on&(assign==-1));parts=[]
                    for sign,mask in ((-1,neg),(1,~neg)):
                        k=len(self.metadata);m=mask[self.ids];cross=m.any(axis=1)&(~m).any(axis=1);full=m.all(axis=1);i=np.flatnonzero((m&cross[:,None]).ravel());j=np.flatnonzero(mask);f=np.flatnonzero(full)
                        ri.extend([k]*len(i));ci.extend(i);ni.extend([k]*len(j));nj.extend(j);fi.extend([k]*len(f));fj.extend(f);self.metadata.append((sign,int(cross.sum()),int(full.sum())));self.transports.append(o-self.origin);self.normal.append(n);parts.append(k)
                    limits.append((assign,parts))
            self.stations.append((base,limits,np.flatnonzero(on)))
        shape=len(self.metadata);self.transfer=csr_matrix((np.ones(len(ri)),(ri,ci)),shape=(shape,self.ids.size));self.external=csr_matrix((np.ones(len(ni)),(ni,nj)),shape=(shape,len(self.xy)));self.complete=csr_matrix((np.ones(len(fi)),(fi,fj)),shape=(shape,len(self.ids)));self.transports=np.array(self.transports).reshape(-1,2);self.normal=np.array(self.normal).reshape(-1,2)
    def evaluate(self,mesh):
        if not np.array_equal(self.ids,mesh.ids) or not np.array_equal(self.xy,mesh.xy):raise ValueError('Geometria/topologia da partição alterada.')
        if not mesh.available:raise ValueError('Forças de elemento indisponíveis.')
        def to_wrench(xy,f):
            w=f.copy();r=xy-self.origin;w[...,3:]+=np.cross(np.concatenate((r,np.zeros((*r.shape[:-1],1))),axis=-1),f[...,:3]);return w
        e=to_wrench(self.xy[self.ids],mesh.force);ext=to_wrench(self.xy,mesh.ref.total)
        def shift(w):
            w[:,3:]-=np.cross(np.c_[self.transports,np.zeros(len(w))],w[:,:3]);return w
        v=shift(self.transfer@e.reshape(-1,6));r=shift(self.external@ext);f=shift(self.complete@e.sum(axis=1));resid=v-r;scale=np.maximum(1.,np.maximum(abs(v),abs(r)));ok=np.all(abs(resid)<=1e-5+1e-7*scale,axis=1)&np.all(abs(f)<=1e-5+1e-7*scale,axis=1);t=np.c_[-self.normal[:,1],self.normal[:,0]];N=np.einsum('ij,ij->i',v[:,:2],self.normal);M=np.einsum('ij,ij->i',v[:,3:5],t)
        out=[]
        for base,limits,on in self.stations:
            if not limits:out.append(dict(base,status='SEM CORTE INTERIOR'));continue
            rows=[];o=np.asarray(base['origin_global'])
            for assign,parts in limits:
                sides=[]
                for k in parts:
                    sign,nc,nf=self.metadata[k];sides.append(dict(side=sign,crossing_elements=nc,complete_elements=nf,element_transfer_global=v[k].tolist(),external_wrench_global=r[k].tolist(),complete_element_residual=f[k].tolist(),residual_global=resid[k].tolist(),equilibrium=bool(ok[k]),N_tension_kN=float(sign*N[k]),M_bottom_kNm=float(-sign*M[k]),Vz_kN=float(v[k,2])))
                rows.append(dict(coincident_nodes_assigned_to=assign,sides=sides,equilibrium=bool(mesh.ref.equilibrium and all(ok[k] for k in parts))))
            good=all(x['equilibrium'] for x in rows);coincident=reduce_wrench(mesh.xy[on],mesh.ref.total[on],o)
            out.append(dict(base,status='RESULTANTE DISCRETA 6D EQUILIBRADA — CONDICIONAL' if good else 'EQUILÍBRIO DISCRETO NÃO DEMONSTRADO',equilibrium=good,limits=rows,coincident_wrench=coincident.tolist()))
        return out
