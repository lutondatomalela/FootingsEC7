"""Experimental continuous-layer reserve. No credit for side bars in N-My."""
import numpy as np
from .r03c_section_resistance import resistance


def layer_resistance(h,width,comp,tens,mat,face=0.):
    """Strip curve, with the torsion allowance taken once from each outer layer."""
    axes=[]
    areas=[]
    for group,mirror in ((comp,False),(tens,True)):
        for i,layer in enumerate(group.get('layers',(group,))):
            axis=layer['axis_mm']
            axes.append(h-axis if mirror else axis)
            areas.append((layer['area_mm2']-(face if i==0 else 0.))/width)
    return resistance(h,axes,areas,mat)


def reserve(rows,dims,top,bot,mat,cot=2.):
    if type(cot) not in (int,float) or not 1<=cot<=2.5:raise ValueError('Invalid cot_theta')
    _,width,height=dims
    b,h=1000*width,1000*height
    axis=max(top['axis_mm'],bot['axis_mm'])
    z=.9*(h-axis)
    outer=[group.get('layers',(group,))[0] for group in (top,bot)]
    t=max(b*h/(2*(b+h)),2*max(layer['axis_mm'] for layer in outer))
    if t>=min(b,h):
        return None
    ak=(b-t)*(h-t)
    groups={}
    for r in rows:
        groups.setdefault(abs(r['actions']['T']),[]).append(r)
    worst=None
    largest_shift=None
    for torque,group in sorted(groups.items(),reverse=True):
        # Reserve each wall independently.
        density=torque*1e6*cot/(2*ak*mat.fyd)
        face=density*(b-t)
        side=density*(h-t)
        if face>=min(layer['area_mm2'] for layer in outer):
            return None
        if torque and max(top['pitch_mm'],bot['pitch_mm'])>350:
            return None
        axial=np.array([r['actions']['N'] for r in group])
        def limit(comp,tens):
            n,m=layer_resistance(h,width,comp,tens,mat,face)
            return np.interp(axial,n*width,m*width,left=np.nan,right=np.nan)
        upper=limit(bot,top)
        lower=limit(top,bot) if top!=bot else upper
        if not (np.all(upper>0) and np.all(lower>0)):
            return None
        for i,r in enumerate(group):
            a=r['actions']
            # Directional limits are exact extrema of this span, variant and mesh.
            for sign,cap,key in ((1,upper[i],'positive'),(-1,lower[i],'negative')):
                local=max(0.,sign*a['My'])
                limit_m=r['span_moments'][key]
                increment=min(abs(a['Vz'])*cot*z/2000,max(0.,limit_m-local)) if sign*a['My']>=0 else 0.
                if largest_shift is None or increment>largest_shift['shift_kNm']:
                    largest_shift=dict(trace=r,shift_kNm=increment,limit_kNm=limit_m)
                demand=local+increment
                ratio=float(demand/cap)
                if ratio>1:
                    return None
                if worst is None or ratio>worst['ratio']:
                    worst=dict(trace=r,face='sup.' if sign>0 else 'inf.',ratio=ratio,
                        shift_kNm=increment,demand_kNm=demand,capacity_kNm=float(cap),
                        torsion_per_horizontal_face_mm2=face,torsion_per_side_mm2=side)
    peak=max(groups)*1e6*cot/(2*ak*mat.fyd)
    return dict(governing=worst,largest_shift=largest_shift,max_per_side_mm2=peak*(h-t),
                max_per_horizontal_face_mm2=peak*(b-t),side_detail_pending=bool(peak))
