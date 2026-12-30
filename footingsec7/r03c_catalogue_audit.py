"""Diagnostic N-My comparison only, not a reinforcement selection."""
import numpy as np
from .r03c_beam_reserve import layer_resistance, reserve


def compare(rows,dims,material,faces,pitch,aggregate,review=None,*,cot=2.):
    h=dims[2]*1000
    N=np.array([r['actions']['N'] for r in rows])
    M=np.array([r['actions']['My'] for r in rows])
    extra=[]
    for group in faces:
        if 'layers' not in group:
            continue
        first,second=group['layers']
        if first['count']!=second['count']:
            continue
        axis=2*second['axis_mm']-first['axis_mm']
        if axis>=h/2 or 3*first['area_mm2']>.04*dims[1]*1000*h:
            continue
        extra.append(dict(group,layers=[first,second,dict(first,axis_mm=axis)],
                          axis_mm=second['axis_mm'],area_mm2=3*first['area_mm2']))
    def curve(a,b):
        n,m=layer_resistance(h,dims[1],a,b,material)
        return np.interp(N,n*dims[1],m*dims[1],left=np.nan,right=np.nan)
    def layers(g):
        return g.get('layers',[g])
    def label(g):
        return ' + '.join(f"{r['count']}Ø{r['diameter_mm']}" for r in layers(g))
    result={}
    for title,options in [('base',faces),('expanded',faces+extra)]:
        best=None
        checked=passed=0
        trials=[]
        for top in options:
            for bot in options:
                a,b=layers(top)[-1],layers(bot)[-1]
                dt,db=a['diameter_mm'],b['diameter_mm']
                if h-a['axis_mm']-b['axis_mm']<max(pitch,(dt+db)/2+max(20,dt,db,aggregate+5)):
                    continue
                checked+=1
                u,v=curve(bot,top),curve(top,bot)
                if not (np.all(u>0) and np.all(v>0)):
                    continue
                mr=np.where(M>=0,u,v)
                ratios=np.abs(M)/mr
                i=int(ratios.argmax())
                passed+=int(ratios[i]<=1)
                if ratios[i]<=1:
                    ok=reserve(rows,dims,top,bot,material,cot) is not None
                    trials.append(dict(top=label(top),bottom=label(bot),ratio=float(ratios[i]),reserve=ok,area_mm2=float(top["area_mm2"]+bot["area_mm2"])))
                    if ok and review is not None:
                        trials[-1]["review"]=review(top,bot)
                if best is None or ratios[i]<best['ratio']:
                    best=dict(ratio=float(ratios[i]),top=label(top),bottom=label(bot),
                              trace=rows[i],capacity=float(mr[i]))
        result[title]=dict(checked=checked,passed=passed,best=best,trials=trials)
    return dict(result,design_eligible=False)
