"""Measure actual shell resolution on both sides of a directed physical cut.

This is geometry evidence only. A complete patch and smaller projected cell
spans are necessary, not sufficient, for a converged stress-transfer field.
The measured spans include the *whole* intersecting element, not just its
clipped piece (which could hide a coarse element crossing the patch boundary).
"""
from collections import defaultdict
from math import isfinite
import numpy as np
from shapely.geometry import Polygon
from shapely.ops import unary_union
from shapely.errors import GEOSException


def measure_patch(cells, origin, normal, width, depth):
    out=dict(status='INCOMPLETA', scope='Geometria da zona de refinamento; não qualificação resistente.')
    try:
        o=np.asarray(origin,float);n=np.asarray(normal,float);w=float(width);d=float(depth)
        if o.shape!=(2,) or n.shape!=(2,) or not np.isfinite(np.r_[o,n,w,d]).all() or min(w,d)<=0 or abs(np.linalg.norm(n)-1)>1e-8:
            raise ValueError('Zona física inválida.')
        t=np.array([-n[1],n[0]])
        local=[]
        for vertices in cells:
            v=np.asarray(vertices,float)-o
            if v.shape!=(4,2) or not np.isfinite(v).all():raise ValueError('Elemento não quadrilateral ou não finito.')
            uv=np.c_[v@n,v@t]
            if uv[:,0].max()<=-d or uv[:,0].min()>=d or uv[:,1].max()<=-w/2 or uv[:,1].min()>=w/2:continue
            p=Polygon(uv)
            if not p.is_valid or p.area<=0:raise ValueError('Elemento inválido na zona local.')
            local.append((uv,p))
        out.update(width_m=w,depth_m=d,expected_half_area_m2=w*d,sides={})
        tol=max(1e-10,1e-7*w*d)
        for sign in (-1,1):
            lo,hi=sorted((0.,sign*d))
            patch=Polygon([(lo,-w/2),(hi,-w/2),(hi,w/2),(lo,w/2)])
            clipped=[];normal_spans=[];tangent_spans=[];crossing=0
            for uv,p in local:
                c=p.intersection(patch)
                if c.area<=1e-14:continue
                clipped.append(c);normal_spans.append(float(np.ptp(uv[:,0])));tangent_spans.append(float(np.ptp(uv[:,1])))
                if uv[:,0].min()<-1e-8 and uv[:,0].max()>1e-8:crossing+=1
            cover=unary_union(clipped).area if clipped else 0.
            overlap=max(0.,sum(p.area for p in clipped)-cover)
            complete=bool(abs(cover-w*d)<=tol and overlap<=tol and not crossing and normal_spans)
            out['sides'][str(sign)]=dict(complete=complete,covered_area_m2=float(cover),overlap_area_m2=float(overlap),elements=len(clipped),crossing_cut_elements=crossing,max_normal_span_m=max(normal_spans,default=None),max_tangent_span_m=max(tangent_spans,default=None))
        if all(r['complete'] for r in out['sides'].values()):out['status']='ZONA FÍSICA COBERTA'
        else:out['reason']='Cobertura, sobreposição ou conformidade insuficiente numa das partições.'
    except (ValueError,TypeError,ArithmeticError,GEOSException) as exc:out['reason']=str(exc)
    return out


def audit_normal_patches(pads,nodes,quads,specs_by_pad):
    """Use accepted solver mesh coordinates; one patch per physical station."""
    relevant={p:[s for s in specs if s.get('full_partition') and s.get('trace_refinement_depth_m',0.)] for p,specs in specs_by_pad.items()}
    if not any(relevant.values()):return []
    cells=defaultdict(list)
    for q in quads:
        name=pads[q[0]].name
        if relevant.get(name):cells[name].append([(nodes[i-1].x,nodes[i-1].y) for i in q[1:]])
    out=[];seen=set()
    for plate,specs in relevant.items():
        for s in specs:
            key=(plate,s['member'],s['partition_pair'])
            if key in seen:continue
            seen.add(key)
            out.append(dict(physical_element=plate,member=s['member'],id=s['partition_pair'],**measure_patch(cells[plate],s['origin_global'],s['normal_global'],s['original_strip_width_m'],s['trace_refinement_depth_m'])))
    return out


def normal_transition(a,b):
    """Return a blocker rather than treating nominal divisions as evidence."""
    if not isinstance(a,dict) or not isinstance(b,dict) or any(r.get('status')!='ZONA FÍSICA COBERTA' for r in (a,b)):
        return 'zona normal incompleta'
    try:
        for key in ('width_m','depth_m'):
            x,y=a[key],b[key]
            if not all(isinstance(v,(int,float)) and isfinite(v) and v>0 for v in (x,y)) or abs(x-y)>1e-8:return 'zona normal alterada'
        for side in ('-1','1'):
            x,y=a['sides'][side],b['sides'][side]
            if not x['complete'] or not y['complete']:return 'zona normal incompleta'
            u,v=x['max_normal_span_m'],y['max_normal_span_m']
            if not all(isinstance(w,(int,float)) and isfinite(w) and w>0 for w in (u,v)) or v>=u*(1-1e-6):return 'refinamento normal bilateral não demonstrado'
    except (KeyError,TypeError,ValueError):return 'zona normal incompleta'
    return None


PATCH_HEADERS=('Fundação de origem','Placa física','Estação','Estado geométrico','Lado','Largura (m)','Profundidade (m)','Área prevista (m²)','Área coberta (m²)','Sobreposição (m²)','Elementos','Elementos que atravessam o corte','Dimensão normal máxima (m)','Dimensão tangencial máxima (m)','Diagnóstico')

def patch_rows(result):
    for r in result.mesh_audit.get('normal_patch_audit',[]):
        for side in ('-1','1'):
            v=r.get('sides',{}).get(side,{})
            yield [r.get('member'),r.get('physical_element'),r.get('id'),r.get('status'),side,r.get('width_m'),r.get('depth_m'),r.get('expected_half_area_m2'),v.get('covered_area_m2'),v.get('overlap_area_m2'),v.get('elements'),v.get('crossing_cut_elements'),v.get('max_normal_span_m'),v.get('max_tangent_span_m'),r.get('reason','')]
