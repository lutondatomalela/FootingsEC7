"""Rectangular section N–My–Mz strain-compatibility audit (C12–C50).

Concrete stress integrated exactly for a piecewise quadratic parabola-rectangle
law on a planar strain field; discrete actual bar centroids, concrete tension
omitted and displaced concrete deducted. A numerical equilibrium solution is
accepted only after independent residual and strain-domain checks. Failure to
find a solution is not a proof of failure. No shear/torsion, anchorage or D-zone
approval. Coordinates in local y,z; N tensile positive, My = z*N, Mz = -y*N.
"""
from math import isfinite,pi,sqrt
import numpy as np
from scipy.optimize import least_squares
from .foundation import concrete_properties

SCOPE='EC2 §§3.1.7, 3.2.7, 6.1 — compatibilidade de extensões N–My–Mz; secção retangular e varões discretos. Sem V/T, amarração ou região D; domínio de compressão biaxial conservador de ensaio.'


def _clip(poly,eps,level,above):
    out=[]
    if len(poly)<3:return out
    for p,q in zip(poly,poly[1:]+poly[:1]):
        a=float(eps[0]+np.dot(eps[1:],p)-level);b=float(eps[0]+np.dot(eps[1:],q)-level)
        pa=a>=0 if above else a<=0;pb=b>=0 if above else b<=0
        if pa:out.append(p)
        if pa!=pb:out.append(p+(q-p)*a/(a-b))
    return out


def _validate(b,h,bars,mat):
    b,h=float(b),float(h);arr=np.asarray(bars,float)
    if not all(isfinite(x) and x>0 for x in (b,h)) or not 12<=mat.fck<=50:raise ValueError('Secção biaxial fora do domínio.')
    if arr.ndim!=2 or arr.shape[1]!=3 or not len(arr) or not np.isfinite(arr).all() or np.any(arr[:,2]<=0):raise ValueError('Varões discretos inválidos.')
    radius=np.sqrt(arr[:,2]/pi)
    if np.any(abs(arr[:,0])+radius>b/2+1e-8) or np.any(abs(arr[:,1])+radius>h/2+1e-8) or sum(arr[:,2])>=b*h:raise ValueError('Varões fora da secção de betão.')
    for i,r in enumerate(arr):
        if np.any(np.linalg.norm(arr[:i,:2]-r[:2],axis=1)<radius[:i]+radius[i]-1e-8):raise ValueError('Interferência de varões.')
    return b,h,arr


def _make_response(b,h,bars,mat):
    b,h,bars=_validate(b,h,bars,mat);cp=concrete_properties(mat);fcd,fyd=cp['fcd'],cp['fyd'];Es=200000.
    if min(fcd,fyd)<=0 or not isfinite(fcd+fyd):raise ValueError('Materiais inválidos.')
    square=[np.array(p,float) for p in ((-1,-1),(1,-1),(1,1),(-1,1))]
    yn=bars[:,0]*2/b;zn=bars[:,1]*2/h
    steel_basis=np.stack([np.ones(len(bars)),bars[:,1],-bars[:,0]],axis=1)
    steel_plane=np.stack([np.ones(len(bars)),yn,zn],axis=1)
    bary=np.array([[1/3,1/3,1/3],[.6,.2,.2],[.2,.6,.2],[.2,.2,.6]])
    w=np.array([-27/48,25/48,25/48,25/48]);jac=b*h/4
    def concrete_strain(e):
        u=np.clip(np.asarray(e)/.002,0,1);return fcd*(2*u-u*u)
    def response(e):
        e=np.asarray(e,float);lo=e[0]-abs(e[1])-abs(e[2]);hi=e[0]+abs(e[1])+abs(e[2]);acc=np.zeros(3)
        if hi>0:
            if lo>=.002:pieces=[square]
            elif hi<=.002:pieces=[_clip(square,e,0.,True)]
            else:pieces=[_clip(_clip(square,e,0.,True),e,.002,False),_clip(square,e,.002,True)]
            for poly in pieces:
                for i in range(1,len(poly)-1):
                    tri=np.asarray([poly[0],poly[i],poly[i+1]])
                    u,v=tri[1]-tri[0],tri[2]-tri[0];area=abs(u[0]*v[1]-u[1]*v[0])/2*jac
                    p=bary@tri;sc=concrete_strain(e[0]+p@e[1:]);forces=-sc*w*area
                    acc+=np.array([forces.sum(),np.dot(forces,p[:,1]*h/2),-np.dot(forces,p[:,0]*b/2)])
        es=steel_plane@e;ss=np.clip(Es*es,-fyd,fyd);net=-(ss-concrete_strain(es))*bars[:,2]
        acc+=net@steel_basis
        return acc/np.array([1e3,1e6,1e6]),es,ss
    return response,cp


def section_response(b_mm,h_mm,bars,materials,plane):
    response,_=_make_response(b_mm,h_mm,bars,materials);v,es,ss=response(plane)
    return dict(actions=v.tolist(),steel_strains=es.tolist(),steel_compression_MPa=ss.tolist())


def check_biaxial(b_mm,h_mm,bars,materials,actions):
    target=np.asarray(actions,float)
    if target.shape!=(3,) or not np.isfinite(target).all():raise ValueError('N–My–Mz inválidos.')
    b,h,arr=_validate(b_mm,h_mm,bars,materials);response,cp=_make_response(b,h,arr,materials)
    ref=np.array([max(cp['fcd']*b*h/1000,1.),max(cp['fcd']*b*h*h/2000/1000,1.),max(cp['fcd']*b*h*b/2000/1000,1.)])
    scale=np.maximum(abs(target),ref*.02);tol=np.maximum(1e-5,abs(target)*1e-7)
    Ec=cp['Ecm'];e0=-target[0]*1000/(Ec*b*h);ey=target[2]*1e6/(Ec*(h*b**3/12)*2/b);ez=-target[1]*1e6/(Ec*(b*h**3/12)*2/h)
    starts=[np.array([e0,ey,ez]),np.array([-.0002,ey*5,ez*5]),np.array([.0008,ey*5,ez*5])]
    def fun(x):return (response(x*.001)[0]-target)/scale
    best=None
    for start in starts:
        sol=least_squares(fun,np.clip(start*1000,-49.9,49.9),bounds=(-50.,50.),xtol=1e-11,ftol=1e-11,gtol=1e-11,max_nfev=100)
        e=sol.x*.001;actual,es,ss=response(e);delta=actual-target;hi=float(e[0]+abs(e[1])+abs(e[2]));lo=float(e[0]-abs(e[1])-abs(e[2]))
        # For a fully compressed section impose the conservative extension of
        # the uniaxial pivot limit along the extreme-corner strain line.
        pivot=(4*hi+3*lo)/7 if lo>=0 else None
        strain_ok=hi<=.0035+1e-10 and (pivot is None or pivot<=.002+1e-10)
        equilibrium_ok=bool(np.all(abs(delta)<=tol));score=float(np.linalg.norm(delta/scale))
        record=dict(status='COMPARAÇÃO N–My–Mz SATISFEITA — POR VERIFICAR' if equilibrium_ok and strain_ok else 'NÃO DEMONSTRADO — N–My–Mz',requested=target.tolist(),recovered=actual.tolist(),residual=delta.tolist(),tolerances=tol.tolist(),strain_plane=e.tolist(),max_concrete_compression=hi,min_corner_strain=lo,fully_compressed_pivot=pivot,steel_strains=es.tolist(),steel_compression_MPa=ss.tolist(),equilibrium_ok=equilibrium_ok,strain_domain_ok=bool(strain_ok),scope=SCOPE)
        if equilibrium_ok and strain_ok:return record
        if best is None or score<best[0]:best=(score,record)
    return best[1]


def candidate_bars(beam,candidate,cover_m,mat):
    if candidate.get('candidate_search_state') in ('SEM_CANDIDATO_COMUM','SEM_CANDIDATO_INDIVIDUAL','ERRO_PESQUISA','SEM_RESPOSTA','INAPLICAVEL'):
        raise ValueError('Sem disposição candidata comum; valores separados não definem uma gaiola.')
    b,h=1000*float(beam['b']),1000*float(beam['h']);phi=float(candidate['beam_bar_diameter_mm']);ds=float(candidate['beam_stirrup_diameter_mm']);A=pi*phi**2/4
    layout=candidate.get('beam_face_counts')
    if layout is None:
        n=round(float(candidate['As_provided'])/A)
        if n<2 or abs(n*A-float(candidate['As_provided']))>1e-6*max(A,n*A):raise ValueError('Número de varões candidato não demonstrado.')
        layout={'bottom':n,'top':n,'left':candidate.get('beam_side_bars_per_face',0),'right':candidate.get('beam_side_bars_per_face',0)}
    if set(layout)!= {'bottom','top','left','right'} or any(isinstance(v,bool) or not isinstance(v,(int,np.integer)) or v<0 or v>30 for v in layout.values()) or min(layout['bottom'],layout['top'])<2 or max(layout['left'],layout['right'])>20:
        raise ValueError('Número de varões por face inválido.')
    edge=1000*cover_m+ds+phi/2;z=h/2-edge;half=b/2-edge
    if z<=0 or half<=0:raise ValueError('Geometria da armadura candidata inválida.')
    bars=[];clear=max(20,phi,mat.max_aggregate_mm+5)
    for key,level in (('bottom',-z),('top',z)):
        y=np.linspace(-half,half,layout[key])
        if np.min(np.diff(y))-phi<clear-1e-8:raise ValueError('Distância livre insuficiente em '+key)
        bars.extend((float(v),float(level),A) for v in y)
    # Corner bars are included once in top/bottom; lateral bars are additional.
    for key,side in (('left',-1),('right',1)):
        nside=layout[key]
        if nside and 2*z/(nside+1)-phi<clear-1e-8:raise ValueError('Distância livre insuficiente nos varões laterais.')
        bars.extend((float(side*half),float(w),A) for w in np.linspace(-z,z,nside+2)[1:-1])
    if sum(r[2] for r in bars)>.04*b*h+1e-8:
        raise ValueError('Área longitudinal total excede 4% da secção nesta triagem.')
    _validate(b,h,bars,mat)
    return bars


def check_candidate_biaxial(beam,candidate,cover_m,mat,actions):
    """Explicit perimeter layout, with minimum eccentricity screen.
    For compression test both signs in any direction where the concomitant
    moment is below the minimum. This biaxial extension is conservative;
    preserve original action separately. Does not allocate torsional steel.
    """
    from itertools import product
    bars=candidate_bars(beam,candidate,cover_m,mat);b,h=beam['b']*1000,beam['h']*1000
    N,Vy,Vz,T,My,Mz=map(float,actions)
    if not all(isfinite(x) for x in (N,Vy,Vz,T,My,Mz)):raise ValueError('Esforços concomitantes inválidos.')
    e0y=max(h/30,20.) if N<0 else 0.;e0z=max(b/30,20.) if N<0 else 0.
    my_min=-N*e0y/1000;mz_min=-N*e0z/1000
    my=[My] if abs(My)>=my_min else [-my_min,my_min];mz=[Mz] if abs(Mz)>=mz_min else [-mz_min,mz_min]
    rows=[check_biaxial(b,h,bars,mat,(N,y,z)) for y,z in product(my,mz)]
    ok=all(r['equilibrium_ok'] and r['strain_domain_ok'] for r in rows)
    return dict(status='COMPARAÇÕES N–My–Mz SATISFEITAS — POR VERIFICAR' if ok else 'NÃO DEMONSTRADO — N–My–Mz',actions=list(actions),minimum_eccentricities_mm=[e0y,e0z],checks=rows,bar_centroids_yz_mm2=bars,scope=SCOPE)
