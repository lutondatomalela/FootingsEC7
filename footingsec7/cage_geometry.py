"""Geometric diagnostic of a symmetric two-face pad candidate cage.

Actual bar axes, bounded polyline approximation of 90 degree bend. No credit
for bond, confinement, construction tolerances or anchorage beyond the pad.
Crossing orthogonal straight bars may touch, but may not geometrically overlap.
"""
from math import floor, pi, isfinite
import numpy as np


def _segment_distance(a,b,c,d):
    """Minimum Euclidean distance of two finite line segments in 3D."""
    u=b-a;v=d-c;w=a-c;uu=float(u@u);vv=float(v@v);uv=float(u@v)
    if min(uu,vv)<=1e-16:raise ValueError('Segmento de varão degenerado.')
    def point(p,q,v,vv):return float(np.linalg.norm(p-q-v*np.clip((p-q)@v/vv,0.,1.)))
    best=min(point(a,c,v,vv),point(b,c,v,vv),point(c,a,u,uu),point(d,a,u,uu))
    det=uu*vv-uv*uv
    if det>1e-12*uu*vv:
        t=(uv*(v@w)-vv*(u@w))/det;s=(uu*(v@w)-uv*(u@w))/det
        if 0<=t<=1 and 0<=s<=1:best=min(best,float(np.linalg.norm(w+t*u-s*v)))
    return best


def _polyline_distance(pa,pb,*,matrix=False):
    """Vectorised exact segment-pair minima; same endpoint/interior cases as scalar."""
    a,b=pa[:-1,None,:],pa[1:,None,:];c,d=pb[None,:-1,:],pb[None,1:,:]
    u=b-a;v=d-c;w=a-c
    dot=lambda x,y:np.sum(x*y,axis=-1)
    uu,vv,uv=dot(u,u),dot(v,v),dot(u,v)
    if np.any(uu<=1e-16) or np.any(vv<=1e-16):raise ValueError('Segmento de varão degenerado.')
    def point(p,q,v,vv):
        r=p-q;t=np.clip(dot(r,v)/vv,0.,1.);return dot(r-t[...,None]*v,r-t[...,None]*v)
    best=np.minimum.reduce((point(a,c,v,vv),point(b,c,v,vv),point(c,a,u,uu),point(d,a,u,uu)))
    det=uu*vv-uv*uv;mask=det>1e-12*uu*vv
    den=np.where(mask,det,1.)
    t=(uv*dot(v,w)-vv*dot(u,w))/den;s=(uu*dot(v,w)-uv*dot(u,w))/den
    mask &= (t>=0)&(t<=1)&(s>=0)&(s<=1)
    if np.any(mask):
        r=w+t[...,None]*u-s[...,None]*v;best=np.where(mask,np.minimum(best,dot(r,r)),best)
    dist=np.sqrt(np.maximum(0.,best))
    return dist if matrix else float(dist.min())


def _path(low,high,z,bends):
    # Path coordinates (longitudinal, z). Start and finish at the outside
    # vertical tail if a lower-face end is bent.
    left,right=bends;parts=[];sags=[]
    for side,b in [(-1,left),(1,right)]:
        setback=float(b.get('setback_mm',0.)) if b else 0.
        if not isfinite(setback) or setback<0:raise ValueError('Recuo de dobra inválido.')
        edge=(low if side<0 else high)-side*setback
        if not b:parts.append(np.array([[edge,z]]));sags.append(np.zeros(0));continue
        r=float(b['axis_radius_mm']);tail=float(b['required_tail_mm'])
        if not all(isfinite(x) and x>0 for x in (r,tail)):raise ValueError('Dobra inválida.')
        tang=edge-side*r
        if side<0:
            ang=np.linspace(pi,1.5*pi,13);arc=np.c_[tang+r*np.cos(ang),z+r+r*np.sin(ang)]
            v=np.vstack([[edge,z+r+tail],arc])
        else:
            ang=np.linspace(-pi/2,0.,13);arc=np.c_[tang+r*np.cos(ang),z+r+r*np.sin(ang)]
            v=np.vstack([arc,[edge,z+r+tail]])
        sag=r*(1-np.cos(pi/48))
        sags.append(np.r_[0.,np.full(12,sag)] if side<0 else np.r_[np.full(12,sag),0.])
        parts.append(v)
    if parts[0][-1,0]>=parts[1][0,0]-1e-8:raise ValueError('Dobras opostas sem tramo horizontal.')
    return np.vstack(parts),np.r_[sags[0],0.,sags[1]]


def audit_cage(geo,materials,steel,details,*,phases=None,bar_bends=None):
    """Candidate only. Geometry in mm; actual adopted layout is not inferred."""
    h,B,L,c=(geo.h*1000,geo.B*1000,geo.L*1000,geo.c_nom*1000)
    if min(h,B,L)<=0 or c<0:raise ValueError('Geometria de gaiola inválida.')
    bends={(r['axis'],r['side']):r for r in details if r.get('geometry_screen_satisfied')}
    bars=[];bad=[];uncertain=[];min_clear=None;layouts=[]
    phases={} if phases is None else phases
    bar_bends={} if bar_bends is None else bar_bends
    if any(not v.get('geometry_screen_satisfied') for v in bar_bends.values()):raise ValueError('Dobra individual sem verificação geométrica.')
    used=set()
    for axis in ('x','y'):
        s=steel[axis];phi=float(s['bar_diameter_mm']);spacing=float(s['bar_spacing_mm']);depth=float(s['d_mm'])
        if not all(isfinite(v) and v>0 for v in (phi,spacing,depth)):raise ValueError('Candidato de aço inválido.')
        long,wide=(B,L) if axis=='x' else (L,B);off=c+phi/2;span=wide-2*off
        if span<0 or long<=2*off:raise ValueError('Varão não cabe no prisma.')
        n=floor(span/spacing+1e-8)+1
        transverse=(np.arange(n)-(n-1)/2)*spacing
        for face,z in [('inferior',h-depth),('superior',depth)]:
            phase=float(phases.get((axis,face),0.))
            if not isfinite(phase) or abs(phase)>max(0.,(span-(n-1)*spacing)/2)+1e-7:raise ValueError('Deslocamento da grelha incompatível com recobrimento.')
            p,sag=_path(-long/2+off,long/2-off,z,[bends.get((axis,-1)),bends.get((axis,1))] if face=='inferior' else [None,None])
            locations=transverse+phase
            layouts.append(dict(axis=axis,face=face,count=n,diameter_mm=phi,spacing_mm=spacing,phase_mm=phase,transverse_axes_mm=locations.tolist(),area_mm2=n*pi*phi**2/4,bar_axis_long_z_mm=p.tolist()))
            for i,t in enumerate(locations):
                path=p;sag_i=sag
                if face=='inferior' and any((axis,side,i) in bar_bends for side in (-1,1)):
                    use=[]
                    for side in (-1,1):
                        k=(axis,side,i)
                        if k in bar_bends:used.add(k)
                        use.append(bar_bends.get(k,bends.get((axis,side))))
                    path,sag_i=_path(-long/2+off,long/2-off,z,use)
                    layouts[-1].setdefault('individual_paths',[]).append(dict(bar_index=i+1,axis_long_z_mm=path.tolist()))
                coords=np.c_[path[:,0],np.full(len(path),t),path[:,1]] if axis=='x' else np.c_[np.full(len(path),t),path[:,0],path[:,1]]
                name=f'{face}/{axis}/{i+1}'
                lim=np.array([[-B/2+off,B/2-off],[-L/2+off,L/2-off],[off,h-off]])
                # Bounds of axis arc are attained at ends in the coordinate
                # axes of the two straight legs; no hidden protrusion.
                if np.any(coords<lim[:,0]-1e-7) or np.any(coords>lim[:,1]+1e-7):bad.append(dict(bar_A=name,bar_B='betão',reason='Recobrimento geométrico não satisfeito.'))
                bars.append(dict(name=name,axis=axis,face=face,phi=phi,sag=sag_i,coords=coords))
    if used!=set(bar_bends):raise ValueError('Dobra individual com índice inexistente.')
    for i,a in enumerate(bars):
        for b in bars[i+1:]:
            pa,pb=a['coords'],b['coords'];rad=(a['phi']+b['phi'])/2
            parallel=a['axis']==b['axis'];required=max(20.,materials.max_aggregate_mm+5,a['phi'],b['phi']) if parallel else 0.
            # Bounding boxes reject distant pairs; exact segment test near contact.
            sep=np.maximum(0.,np.maximum(pa.min(axis=0)-pb.max(axis=0),pb.min(axis=0)-pa.max(axis=0)))
            if np.linalg.norm(sep)>rad+required+max(a['sag'])+max(b['sag'])+1e-7:continue
            v=_polyline_distance(pa,pb,matrix=True)-rad
            # Bound each arc chord separately; a straight/straight crossing
            # has exact clearance, not uncertainty from a remote bend.
            err=a['sag'][:,None]+b['sag'][None,:];lo,hi=float(np.min(v-err)),float(np.min(v+err))
            min_clear=lo if min_clear is None else min(min_clear,lo)
            row=dict(bar_A=a['name'],bar_B=b['name'],clearance_lower_mm=lo,clearance_upper_mm=hi,required_clear_mm=required)
            if hi<required-1e-6:bad.append({**row,'reason':'Interferência ou folga paralela insuficiente.'})
            elif lo<required-1e-6:uncertain.append({**row,'reason':'Aproximação de arco não permite excluir interferência.'})
    return dict(status='CANDIDATO DESFAVORÁVEL' if bad else 'POR VERIFICAR',bars=len(bars),bent_ends=len(bends),individual_bend_ends=len(used),rejected_bent_ends=[dict(axis=v['axis'],side=v['side']) for v in details if not v.get('geometry_screen_satisfied')],layouts=layouts,clashes=bad,uncertain=uncertain,minimum_screen_clearance_mm=min_clear,reference='NP EN 1992-1-1:2010 §§4.4.1.2, 8.2–8.4',scope='Grelhas simétricas candidatas e dobras inferiores; sem pilares/arranques, vigas, armadura de dispersão, tolerâncias de execução ou qualificação das amarrações. Contacto de barras ortogonais permitido apenas como diagnóstico geométrico.')
