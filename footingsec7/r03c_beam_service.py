"""Cracked elastic N-My screen. Top and bottom bars only, no ULS reserves."""
import numpy as np
from .r03c_section_resistance import service

CHECKS=(('sigma_c_C','ELS_C','sigma_c'),('sigma_c_QP','ELS_QP','sigma_c'),
        ('sigma_s_C','ELS_C','sigma_s'),('wk_QP','ELS_QP','wk'))


def screen_service(rows,dims,section,material,limits,meshes):
    result=dict(design_eligible=False,status='not_assessed',stations=len(rows),checks={})
    if not section:
        return dict(result,reason='Sem disposição longitudinal automática')
    for key,kind,_ in CHECKS:
        limit=limits.get(key)
        if type(limit) not in (int,float) or not np.isfinite(limit) or limit<=0:
            raise ValueError('Invalid beam service limit: '+key)
        if {r['mesh'] for r in rows if r['kind']==kind}!=set(meshes):
            return dict(result,reason='Cobertura incompleta de '+kind)
    _,width,height=dims
    h=height*1000
    qp=np.array([r['kind']=='ELS_QP' for r in rows])
    demands=np.array([[r['actions']['N'],r['actions']['My']] for r in rows])/width
    checks={}
    layers={face:side.get('layers',[side]) for face,side in section.items() if face in ('top','bottom')}
    for side in layers.values():
        if len(side) not in (1,2) or (len(side)==2 and not (
                0<side[0]['axis_mm']<side[1]['axis_mm']<h/2 and
                side[0]['diameter_mm']==side[1]['diameter_mm'])):
            raise ValueError('Unsupported service layer geometry')
    for face,other,sign in [('top','bottom',1),('bottom','top',-1)]:
        a,b=layers[face],layers[other]
        outer=a[0]
        axes=[h-layer['axis_mm'] for layer in a]+[layer['axis_mm'] for layer in b]
        areas=[layer['area_mm2']/width for layer in a+b]
        try:
            values=service(h,axes,areas,material,demands*[1,sign],qp,
                cover=outer['axis_mm']-outer['diameter_mm']/2,
                spacing=outer['pitch_mm'],phi=outer['diameter_mm'],signed_face=True,
                face_layers=len(a))
        except (RuntimeError,np.linalg.LinAlgError):
            return dict(result,reason='Equilíbrio ELS não demonstrado')
        for key,kind,field in CHECKS:
            ids=np.flatnonzero(qp if kind=='ELS_QP' else ~qp)
            i=int(ids[np.argmax(values[field][ids])])
            value=float(values[field][i])
            if not np.isfinite(value):
                return dict(result,reason='Resultado ELS não finito')
            checks[face+'_'+key]=dict(face=face,check=key,value=value,limit=limits[key],
                ratio=value/limits[key],trace=rows[i],residual=float(values['residual'][i]))
            if field=='wk' and len(a)==2:
                checks[face+'_'+key]['method']='two_rows_outer_steel_no_tension_stiffening'
    return dict(result,checks=checks,status='screening_only' if all(
        c['ratio']<=1 for c in checks.values()) else 'limit_exceeded')
