"""Instantaneous service diagnostics. No stiffness changes in the solver."""
import numpy as np
from .r03c_output import beam_stations
from .r03c_beam_curvature import secant_ii


def span_profile(beam, variant, weight, material, section=None, side=None, divisions=20):
    """Intervals of gross tension above fct, for one simultaneous action set.
    Biaxial stress is used for intervals. Only N-My is used for state II.
    """
    if variant['kind'] not in ('ELS_C','ELS_QP'):
        raise ValueError('Expected service actions')
    if not np.isfinite(material.fct) or material.fct<=0:
        raise ValueError('Invalid tensile strength')
    L,b,h=(beam[k] for k in ('clear_length','b','h'))
    q=weight*b*h*variant['factor']
    stations=beam_stations(variant['beams'][beam['name']],L,b,h,weight,
                           variant['factor'],divisions=divisions)
    n,vy,vz,_,my,mz=stations[0][1]
    wy,wz=b*h*h/6,h*b*b/6
    threshold=1000*material.fct
    axial=n/(b*h)
    cuts={0.,L}
    for sy in (-1,1):
        for sz in (-1,1):
            poly=[sy*q/(2*wy),sy*vz/wy-sz*vy/wz,axial+sy*my/wy+sz*mz/wz-threshold]
            for root in np.roots(poly):
                if np.isreal(root) and 0<root.real<L:
                    cuts.add(float(root.real))
    def gross(x):
        return axial+abs(my+vz*x+q*x*x/2)/wy+abs(mz-vy*x)/wz
    ranges=[]
    cuts=sorted(cuts)
    for left,right in zip(cuts,cuts[1:]):
        if gross((left+right)/2)>threshold:
            if ranges and ranges[-1][1]==left:
                ranges[-1][1]=right
            else:
                ranges.append([left,right])
    samples=[]
    for x,a in stations:
        value=None
        if section is not None and axial+abs(a[4])/wy>threshold and abs(a[4])>=1e-6:
            value=secant_ii(b,h,section,side,material,n,a[4])
        samples.append(dict(x_m=x,sigma_MPa=float(gross(x)/1000),state_II=value))
    return dict(intervals_m=ranges, fraction=sum(r-l for l,r in ranges)/L,
                samples=samples,case=variant['case'],variant=variant['tag'],
                kind=variant['kind'],design_eligible=False)
