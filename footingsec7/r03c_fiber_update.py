"""Experimental linkage to isolated OpenSeesPy section probes. Fixed-N secants."""
from math import isfinite
from .r03c_fiber_probe import probe
from .r03c_output import beam_stations


def fiber_update(beam, actions, weight, factor, material, layers, current, *,
                 fc, fy, damping=.5, strips=120, steps=20, hardening=.005):
    """Update midpoint EI under simultaneous N and My, retaining cracked segments.
    Clears the OpenSees domain; call only between independent matrix solves.
    """
    L,b,h=(beam[k] for k in ('clear_length','b','h'))
    if (not 1<=len(current)<=20 or not 0<damping<=1 or
            not all(0<x<=1 for x in current) or not layers):
        raise ValueError('Invalid stiffness trial')
    rows=sorted(layers)
    symmetric=True
    for (d,c,p),(dd,cc,pp) in zip(rows,reversed(rows)):
        if abs(d+dd-h*1000)>1e-6 or (c,p)!=(cc,pp):
            symmetric=False
    stations=beam_stations(actions,L,b,h,weight,factor,divisions=2*len(current))
    gross=material.E*1000*b*h**3/12
    target=list(current)
    peak=0.
    offset=None
    for i,old in enumerate(current):
        mid=L*(i+.5)/len(current)
        _,a=min(stations,key=lambda item:abs(item[0]-mid))
        n,m=float(a[0]),float(a[4])
        if old==1 and n/(b*h)+6*abs(m)/(b*h*h)<=1000*material.fct:
            continue
        if abs(m)<1e-6:
            raise ValueError('Undefined secant near zero moment')
        z=probe(b*1000,h*1000,layers,n,m,fc=fc,fy=fy,Es=material.Es,
                strips=strips,steps=steps,hardening=hardening)
        if not z['reached']:
            raise RuntimeError(f"{beam['name']} x={mid:.3f} m: incomplete load path {z['factor']:.4f}")
        if offset is None:
            offset=0.
            if not symmetric and n!=0:
                base=probe(b*1000,h*1000,layers,n,0.,fc=fc,fy=fy,Es=material.Es,
                           strips=strips,steps=steps,hardening=hardening)
                if not base['reached']:
                    raise RuntimeError('Incomplete axial reference')
                offset=base['curvature_m_inv']
        k=z['curvature_m_inv']-offset
        if not isfinite(k) or m*k<=0:
            raise RuntimeError('Invalid fibre secant')
        target[i]=min(1.,m/(gross*k))
        peak=max(peak,z['steel_tension_MPa'])
    return dict(next_ratios=[x+damping*(y-x) for x,y in zip(current,target)],
                residual=max(abs(x-y) for x,y in zip(current,target)),
                steel_peak_MPa=peak,design_eligible=False)
