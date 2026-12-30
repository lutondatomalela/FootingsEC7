"""Experimental fixed-point screening. Never grant construction approval."""
from math import isfinite


def cage_signature(screen):
    """Include actual row depths and transverse details, not just a bar label."""
    if screen.get('status')!='screening_only':
        raise ValueError('Unresolved layout')
    section=screen['candidates'][screen['search']['selected']]
    def rows(face):
        return tuple((r['axis_mm'],r['count'],r['diameter_mm'])
                     for r in face.get('layers',[face]))
    side=screen['cage_vt']['side']
    links=screen['cage_vt']['links']
    return (rows(section['top']),rows(section['bottom']),
            (side['count'],side['diameter_mm'],side['pitch_mm'],side.get('start_axis_mm')) if side else (),
            tuple(links[k] for k in ('vertical','horizontal','diameter_mm','pitch_mm')),
            screen['constraints'].get('cot_theta',2.))


def close_layout(initial, recalculate, *, limit=6):
    """Callback must rerun the model and rescreen a fixed action catalogue.
    Returns (screen, stiffness residual, immutable catalogue identifier).
    """
    if type(limit)!=int or limit<1:
        raise ValueError('Invalid iteration budget')
    current=initial
    history=[]
    for i in range(limit):
        signature=cage_signature(current)
        if signature in history:
            raise RuntimeError('Layout cycle')
        history.append(signature)
        trial,error,scope=recalculate(current)
        if not isfinite(error) or not 0<=error<.001:
            raise RuntimeError('Unconverged stiffness')
        if not scope or (i and scope!=original):
            raise ValueError('Missing or changed case coverage')
        original=scope
        if cage_signature(trial)==signature:
            return dict(status='screening_only',screen=trial,iterations=i+1,
                        scope=scope,design_eligible=False)
        current=trial
    raise RuntimeError('No stable layout')
