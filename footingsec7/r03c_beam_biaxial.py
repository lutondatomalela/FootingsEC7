"""Optional station audit of a selected cage, with explicit longitudinal reserves."""
import numpy as np
from .data import Materials
from .section_biaxial import check_biaxial


def bars_at(b,h,section,side,cfg,face_reserve,side_reserve):
    bars=[]
    for key,sign in [('top',1),('bottom',-1)]:
        group=section[key]
        for j,layer in enumerate(group.get('layers',(group,))):
            axis=layer['axis_mm']
            area=(layer['area_mm2']-(face_reserve if j==0 else 0.))/layer['count']
            if area<=0:
                return []
            if j==0:
                coords=np.linspace(-b/2+axis,b/2-axis,layer['count'])
            else:
                # The inner layer follows the outer grid and can omit both end bars.
                coords=(np.arange(layer['count'])-(layer['count']-1)/2)*layer['pitch_mm']
            for y in coords:
                bars.append((float(y),sign*(h/2-axis),area))
    if side:
        area=(side['area_mm2']-side_reserve)/side['count']
        if area<=0:
            return []
        y=b/2-cfg['cover_mm']-cfg['stirrup_mm']-side['diameter_mm']/2
        top=section['top']
        start=side.get('start_axis_mm',top.get('layers',(top,))[-1]['axis_mm'])
        for i in range(1,side['count']+1):
            z=h/2-start-i*side['pitch_mm']
            bars.extend([(-y,z,area),(y,z,area)])
    elif side_reserve>0:
        return []
    return bars


def audit(rows,dims,beam,material,fck,fyk):
    out=dict(design_eligible=False,status='not_assessed',stations=len(rows),checked=0,
             unresolved=0,distinct_solves=0)
    if not beam.get('cage_vt',{}).get('links'):
        return dict(out,reason='Sem disposição conjunta de armaduras')
    if material.Es!=200000 or not 12<=fck<=50:
        return dict(out,reason='Material fora do domínio do modelo biaxial')
    mat=Materials(fck=fck,fyk=fyk,alpha_cc=1.,gamma_c=fck/material.fcd,gamma_s=fyk/material.fyd)
    section=beam['candidates'][beam['least_area_nm']]
    side=beam['cage_vt']['side']
    b,h=dims[1]*1000,dims[2]*1000
    z=.9*(h-max(section[k]['axis_mm'] for k in ('top','bottom')))
    vt=beam['vt']
    t=vt['t_eff_mm']
    cache={}
    worst=None
    for row in rows:
        a=row['actions']
        flow=abs(a['T'])*1e6*vt['cot_theta']/(2*vt['Ak_mm2']*material.fyd)
        face=flow*(b-t)
        lateral=flow*(h-t)+abs(a['Vy'])*500*vt['cot_theta']/material.fyd
        bars=bars_at(b,h,section,side,beam['constraints'],face,lateral)
        # A zero raw moment may lie on a change of sign. Check both directions.
        cases=[]
        for sign in ([1,-1] if a['My']==0 else [1] if a['My']>0 else [-1]):
            cap=row['span_moments']['positive' if sign>0 else 'negative']
            my=sign*min(cap,abs(a['My'])+.5*abs(a['Vz'])*vt['cot_theta']*z/1000)
            target=(a['N'],my,a['Mz'])
            key=(target,face,lateral)
            if key not in cache:
                cache[key]=check_biaxial(b,h,bars,mat,target) if bars else None
            result=cache[key]
            ok=bool(result and result['equilibrium_ok'] and result['strain_domain_ok'])
            cases.append((not ok,result['max_concrete_compression'] if result else 0.,my,result))
        bad,compression,my,result=max(cases,key=lambda item:item[:2])
        out['checked']+=1
        out['unresolved']+=int(bad)
        if worst is None or (bad,compression)>worst:
            worst=(bad,compression)
            out.update(trace=row,My_adjusted_kNm=my,evidence=result,
                       reserved_per_face_mm2=face,reserved_per_side_mm2=lateral)
    out.update(status='not_demonstrated' if out['unresolved'] else 'sampled_equilibrium',
               distinct_solves=len(cache))
    return out
