"""Exact elimination of independent contact auxiliary DOFs from OpenSees' own
assembled tangent. No change of FE elements, material laws or quadrature.
Experimental, fail closed. Native PythonSparse callback (OpenSeesPy 3.8).
"""
from time import perf_counter
import numpy as np
from scipy.sparse import csr_matrix,coo_matrix,diags
from scipy.sparse.linalg import splu


def eliminate(A,b,aux):
    n=A.shape[0];aux=np.asarray(aux,dtype=np.int64)
    if aux.ndim!=2 or aux.shape[1]!=3 or aux.size==0 or aux.min()<0 or aux.max()>=n or len(np.unique(aux))!=aux.size:
        raise ValueError('Independent three-DOF contact auxiliaries required')
    flat=aux.ravel();mask=np.ones(n,bool);mask[flat]=False;main=np.flatnonzero(mask)
    H=A[flat,:][:,flat].tocoo();keep=H.data!=0
    if np.any(H.row[keep]//3!=H.col[keep]//3):raise ValueError('Auxiliary contact blocks are coupled')
    blocks=np.zeros((len(aux),3,3));np.add.at(blocks,(H.row//3,H.row%3,H.col%3),H.data)
    inv=np.linalg.inv(blocks)
    ids=np.arange(len(flat)).reshape(-1,3)
    invH=coo_matrix((inv.ravel(),(np.repeat(ids,3,axis=1).ravel(),np.tile(ids,(1,3)).ravel())),shape=(len(flat),)*2).tocsr();invH.eliminate_zeros()
    B=A[flat,:][:,main];C=A[main,:][:,flat];D=A[main,:][:,main];HB=invH@B;hb=invH@b[flat];S=(D-C@HB).tocsc();S.eliminate_zeros();rhs=b[main]-C@hb
    # Symmetric diagonal scaling does not modify the solution. With a
    # symmetric tangent, static symmetric ordering avoids unnecessary fill.
    # Never symmetrize the physical tangent; accept only the full residual.
    diag=S.diagonal();scale=1./np.sqrt(np.maximum(np.abs(diag),1e-30));Dscale=diags(scale);K=(Dscale@S@Dscale).tocsc();K.eliminate_zeros();asym=K-K.T;asym_max=float(np.max(np.abs(asym.data),initial=0.))
    symmetric=asym_max<1e-12 and np.min(diag)>0
    t=perf_counter();lu=splu(K,permc_spec='MMD_AT_PLUS_A' if symmetric else 'COLAMD',diag_pivot_thresh=0. if symmetric else 1.,options={'SymmetricMode':bool(symmetric),'Equil':False});x=np.empty(n);x[main]=scale*lu.solve(scale*rhs);x[flat]=hb-HB@x[main]
    return x,dict(equations=n,reduced_equations=len(main),nnz=int(A.nnz),reduced_nnz=int(S.nnz),factor_nnz=int(lu.L.nnz+lu.U.nnz),factor_s=perf_counter()-t,scaled_asymmetry=asym_max,symmetric_order=bool(symmetric))


class NativeSchurSolver:
    def __init__(self,ops,aux_nodes,profile=False):self.ops=ops;self.aux_nodes=tuple(aux_nodes);self.log=[];self.eq=None;self.profile=profile
    def solve(self,**kw):
        t=perf_counter();n=int(kw['num_eqn']);p=np.frombuffer(kw['index_ptr'],dtype=np.int32);j=np.frombuffer(kw['indices'],dtype=np.int32);v=np.frombuffer(kw['values'],dtype=np.float64);b=np.frombuffer(kw['rhs'],dtype=np.float64)
        if kw['storage_scheme']!='CSR' or len(p)!=n+1 or len(j)!=len(v) or len(b)!=n:raise ValueError('Unexpected PythonSparse buffers')
        A=csr_matrix((v,j,p),shape=(n,n));
        if self.profile:print('native tangent',n,len(v),kw['matrix_status'],flush=True)
        if self.eq is None or kw['matrix_status']=='STRUCTURE_CHANGED':self.eq=np.asarray([self.ops.nodeDOFs(a) for a in self.aux_nodes],dtype=np.int64)
        x,log=eliminate(A,b,self.eq);res=np.max(np.abs(A@x-b));scale=max(1.,np.max(np.abs(b)))
        if not np.isfinite(x).all() or res>max(1e-7,1e-8*scale):raise ValueError(f'Native tangent solve residual {res:g} exceeds tolerance')
        np.frombuffer(kw['x'],dtype=np.float64)[:]=x;self.log.append(dict(**log,residual=float(res),status=kw['matrix_status'],seconds=perf_counter()-t));return 0
