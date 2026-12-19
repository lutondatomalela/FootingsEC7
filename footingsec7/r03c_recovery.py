"""Linear ASDShellT3 recovery by native unit-displacement responses (R03C I).
Inputs are common-top nodal displacements; outputs are global-XY stress resultants
and global nodal forces at the shell midsurface for the selected force cases.
This is the archived elastic recovery method, not resistance qualification.
"""
import numpy as np


def recover(xy, fs, h, u, *, E, nu, force_cases=(), batch_size=120):
    import openseespy.opensees as o
    xy,fs,h,u=np.asarray(xy,float),np.asarray(fs,int),np.asarray(h,float),np.asarray(u,float)
    inds=np.asarray(force_cases,int); amp=1e-4
    if (xy.ndim!=2 or xy.shape[1]!=2 or fs.ndim!=2 or fs.shape[1]!=3 or not len(fs)
            or fs.min()<0 or fs.max()>=len(xy) or h.shape!=(len(fs),) or u.ndim!=3
            or u.shape[1:]!=(len(xy),6) or np.any(h<=0) or not np.isfinite(np.r_[xy.ravel(),h,u.ravel(),E,nu]).all()
            or E<=0 or not -1<nu<.5 or type(batch_size)!=int or not 1<=batch_size<=120
            or np.any(inds<0) or np.any(inds>=len(u))):
        raise ValueError('Invalid recovery inputs')
    stress=np.zeros((len(u),len(fs),3,8));forces=np.zeros((len(inds),len(fs),3,6));tri_all=xy[fs]
    try:
        for hh in np.unique(h):
            ii0=np.flatnonzero(h==hh)
            # Native elements use translated coordinates. Match every bit, including
            # orientation and signed zeros, within this one thickness and material.
            relative=tri_all[ii0]-tri_all[ii0,:1]
            lookup={}
            index=np.array([lookup.setdefault(t.tobytes(),len(lookup)) for t in relative])
            unique=np.frombuffer(b''.join(lookup),dtype=relative.dtype).reshape(-1,3,2)
            sb=np.empty((18,len(unique),3,8))
            fb=np.empty((18,len(unique),3,6))
            for jj in np.array_split(np.arange(len(unique)),int(np.ceil(len(unique)/batch_size))):
                tr=unique[jj]
                o.wipe();o.model('basic','-ndm',3,'-ndf',6)
                o.section('ElasticMembranePlateSection',1,E,nu,float(hh),0.)
                for i,t in enumerate(tr):
                    for j,(x,y) in enumerate(t):o.node(3*i+j+1,x,y,0.)
                    o.element('ASDShellT3',i+1,3*i+1,3*i+2,3*i+3,1)
                nn=3*len(jj)+1;o.node(nn,0.,0.,0.);o.fix(nn,0,1,1,1,1,1);o.uniaxialMaterial('Elastic',1,1.);o.element('zeroLength',len(jj)+1,1,nn,'-mat',1,'-dir',1)
                for k in range(18):
                    val=np.zeros(20);val[k+1]=amp;o.timeSeries('Path',k+1,'-dt',1.,'-values',*val.tolist(),'-useLast');o.pattern('Plain',k+1,k+1)
                    for i in range(len(jj)):o.sp(3*i+k//6+1,k%6+1,1.)
                o.constraints('Transformation');o.numberer('Plain');o.system('BandGeneral');o.algorithm('Linear');o.integrator('LoadControl',1.);o.analysis('Static');sr=[];fr=[]
                for k in range(18):
                    if o.analyze(1)!=0 or abs(o.nodeDisp(k//6+1,k%6+1)-amp)>=1e-10:raise RuntimeError('Native basis recovery failed')
                    sr.append(np.array([o.eleResponse(i,'stresses') for i in range(1,len(jj)+1)]).reshape(len(jj),3,8)/amp)
                    fr.append(np.array([o.eleResponse(i,'forces') for i in range(1,len(jj)+1)]).reshape(len(jj),3,6)/amp)
                sb[:,jj]=sr
                fb[:,jj]=fr
            for pos in np.array_split(np.arange(len(ii0)),int(np.ceil(len(ii0)/batch_size))):
                ii=ii0[pos]
                sr=sb[:,index[pos]]
                fr=fb[:,index[pos]]
                tr=tri_all[ii];uu=u[:,fs[ii],:].copy();uu[:,:,:,:2]+=np.stack([-hh/2*uu[:,:,:,4],hh/2*uu[:,:,:,3]],axis=-1);uu=uu.reshape(len(u),len(ii),18)
                a=np.einsum('ctk,ktij->ctij',uu,np.array(sr));forces[:,ii]=np.einsum('ctk,ktij->ctij',uu[inds],np.array(fr));v=tr[:,1]-tr[:,0];v/=np.linalg.norm(v,axis=1)[:,None];c,si=v.T
                def rotate(i,j,k):
                    x,y,t=a[:,:,:,i],a[:,:,:,j],a[:,:,:,k];C=c[None,:,None];S=si[None,:,None];return x*C*C+y*S*S-2*t*C*S,x*S*S+y*C*C+2*t*C*S,(x-y)*C*S+t*(C*C-S*S)
                stress[:,ii]=np.stack([*rotate(0,1,2),*rotate(3,4,5),a[:,:,:,6]*c[None,:,None]-a[:,:,:,7]*si[None,:,None],a[:,:,:,6]*si[None,:,None]+a[:,:,:,7]*c[None,:,None]],axis=-1)
        if not np.isfinite(stress).all() or not np.isfinite(forces).all():raise RuntimeError('Nonfinite recovery')
        return stress,forces
    finally:
        o.wipe()
