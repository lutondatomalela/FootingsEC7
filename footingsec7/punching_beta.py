"""Transfer of moment on an actual open perimeter.
General EC2 6.39/6.40 uses centroid transport exactly once. For arbitrary
clipped shapes, this is a comparison, not an extension of the code scope.
"""
from math import hypot, isfinite, pi


def general_open(seg, x, y, b, l, dmm, V, Mx, My, W, k, circular=False):
    lengths=[hypot(z[0]-a[0],z[1]-a[1]) for a,z in seg]
    u=sum(lengths)
    if u<=1e-10:raise ValueError('Contorno degenerado.')
    gx=sum(s*(a[0]+z[0])/2 for s,(a,z) in zip(lengths,seg))/u
    gy=sum(s*(a[1]+z[1])/2 for s,(a,z) in zip(lengths,seg))/u
    mx,my=Mx-V*(gy-y),My-V*(gx-x)
    wx,wy=W(seg,1,gy),W(seg,0,gx)
    if min(wx,wy)<=1e-12:raise ValueError('Contorno sem módulo W numa direção.')
    kx,ky=(.6,.6) if circular else (k(l/b),k(b/l))
    v=(abs(V)/u+kx*abs(mx)/wx+ky*abs(my)/wy)/dmm
    if not isfinite(v):raise ValueError('Transferência de momento não finita.')
    return dict(vEd_MPa=v,u_m=u,gx_m=gx,gy_m=gy,Mx_G_kNm=mx,My_G_kNm=my,Wx_m2=wx,Wy_m2=wy,kx=kx,ky=ky)


def inward_at_u1(seg,x,y,b,l,d,V,Mx,My,gaps,W,k):
    """6.44/6.46 for rectangular flush support, inward eccentricity ONLY.
    Gaps ordered left/right/bottom/top; moment sign follows FootingsEC7.
    Returns None outside this exact domain. Caller must check unmodified u1.
    """
    sides=[i for i,g in enumerate(gaps) if abs(g)<1e-8]
    if V<=1e-8 or len(sides) not in (1,2):return None
    if len(sides)==2 and (sides[0]//2==sides[1]//2):return None
    mx,my=Mx,My
    normal=[my,-my,mx,-mx]
    if any(normal[i]<-1e-8 for i in sides):return None
    if len(sides)==2:
        us=min(b/2,1.5*d)+min(l/2,1.5*d)+pi*d
        return dict(vEd_MPa=V/(us*d*1000),u_star_m=us,method='6.46: canto encostado, excentricidades interiores')
    side=sides[0]
    if side in (0,1):
        parallel,perp=l,b;Mpar=mx;axis,origin=1,y
    else:
        parallel,perp=b,l;Mpar=my;axis,origin=0,x
    us=parallel+2*min(perp/2,1.5*d)+2*pi*d
    w=W(seg,axis,origin)
    if w<=1e-12:return None
    v=(V/us+k(perp/(2*parallel))*abs(Mpar)/w)/(1000*d)
    return dict(vEd_MPa=v,u_star_m=us,method='6.44/6.45: bordo encostado, excentricidade normal interior')
