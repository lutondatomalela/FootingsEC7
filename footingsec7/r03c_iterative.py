"""Experimental fixed-point update for a single ELS_QP case."""
import numpy as np
from .r03c_beam_curvature import secant_ii
from .r03c_output import beam_stations


def update_profile(beam, actions, weight, factor, material, section, side, current,
                   *, damping=.7):
    """Use midpoint N-My. Retain activated sections within this trial only."""
    ratios=np.asarray(current,float)
    if (ratios.ndim!=1 or not 1<=len(ratios)<=20 or
            not np.all((ratios>0)&(ratios<=1)) or not 0<damping<=1):
        raise ValueError('Invalid segment profile or damping')
    L,b,h=(beam[k] for k in ('clear_length','b','h'))
    samples=beam_stations(actions,L,b,h,weight,factor,divisions=2*len(ratios))
    target=ratios.copy()
    peak=0.
    for i,old in enumerate(ratios):
        x=L*(i+.5)/len(ratios)
        _,a=min(samples,key=lambda row:abs(x-row[0]))
        N,M=a[0],a[4]
        if old==1 and N/(b*h)+6*abs(M)/(b*h*h)<=1000*material.fct:
            continue
        if abs(M)<1e-6:
            raise ValueError('Undefined fixed-N secant near zero moment')
        z=secant_ii(b,h,section,side,material,N,M)
        peak=max(peak,z['steel_peak_MPa'])
        target[i]=min(1.,z['ratio'])
    return dict(next_ratios=(ratios+damping*(target-ratios)).tolist(),
                residual=float(np.max(abs(target-ratios))),steel_peak_MPa=peak,
                design_eligible=False)


def iterate_qp(solve, layouts, material, weight, **kwargs):
    return iterate_service(solve, layouts, material, weight, kind='ELS_QP', **kwargs)


def iterate_service(solve, layouts, material, weight, *, kind, **kwargs):
    if kind not in ("ELS_C","ELS_QP"):
        raise ValueError('Expected service family')
    return iterate_variant(solve, layouts, material, weight, kind=kind, **kwargs)


def iterate_variant(solve, layouts, material, weight, *, kind, case=None, tag=None,
               segments=20, damping=.7,
               tolerance=.001, max_steps=25, fibers=None, initial=None):
    """solve(modifiers) returns one component with one selected action set.
    Optional fibers maps names to symmetric probe inputs. Call in isolation.
    Only the last solved profile is returned. Never promote it to design.
    """
    if kind not in ("ELS_C","ELS_QP","ELU"):
        raise ValueError("Unknown action family")
    if kind=="ELU" and (case is None or not tag):
        raise ValueError("Explicit ELU case and variant required")
    if (not layouts or type(segments)!=int or not 1<=segments<=20 or
            type(max_steps)!=int or max_steps<1 or not 0<tolerance<1):
        raise ValueError('Invalid iteration parameters')
    history=[]
    current={name:[1.]*segments for name in layouts}
    if initial is not None:
        if set(initial)!=set(layouts):
            raise ValueError('Incomplete initial profile')
        for name,values in initial.items():
            if len(values)!=segments or not all(0<x<=1 for x in values):
                raise ValueError('Invalid initial profile')
            current[name]=list(values)
    if fibers is None:
        fibers={}
    if not isinstance(fibers,dict) or not set(fibers)<=set(layouts):
        raise ValueError('Unknown fibre beam')
    reference=None
    for _ in range(max_steps):
        modifiers={n:dict(iy_segments=list(p)) for n,p in current.items()}
        result=solve(modifiers)
        selected=[v for v in result['variants'] if v['kind']==kind
                  and (case is None or v['case']==case)
                  and (tag is None or v['tag']==tag)]
        if len(selected)!=1:
            raise ValueError('Missing or ambiguous action set')
        qp=selected[0]
        beams={b['name']:b for b in result['beam_geometry']}
        if (len(beams)!=len(result['beam_geometry']) or beams.keys()!=layouts.keys()
                or qp.get('relaxed',False)):
            raise ValueError('Incomplete model or relaxed solution')
        signature=(qp['case'],qp['tag'],qp['factor'],
                   {n:(b['clear_length'],b['b'],b['h']) for n,b in beams.items()})
        if reference is not None and signature!=reference:
            raise ValueError('Action set or geometry changed')
        reference=signature
        changes={}
        for name,beam in beams.items():
            if beam.get('iy_segments')!=current[name]:
                raise ValueError('Solver did not return the requested profile')
            if name in fibers:
                from .r03c_fiber_update import fiber_update
                changes[name]=fiber_update(beam,qp['beams'][name],weight,qp['factor'],
                    material,current=current[name],damping=damping,**fibers[name])
                continue
            section,side=layouts[name]
            changes[name]=update_profile(beam,qp['beams'][name],weight,qp['factor'],
                material,section,side,current[name],damping=damping)
        residual=max(x['residual'] for x in changes.values())
        history.append(residual)
        if residual<tolerance:
            return dict(kind=kind,case=qp["case"],tag=qp["tag"],modifiers=modifiers,history=history,design_eligible=False,
                        diagnostics=changes)
        current={n:x['next_ratios'] for n,x in changes.items()}
    raise RuntimeError('Segment stiffness did not converge')
