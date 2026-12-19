"""Human-readable, traceable longitudinal report quantities.
No value is manufactured for missing or unselected candidates.
"""
from dataclasses import asdict,is_dataclass
from math import pi,isfinite


CHECKS=(
    ('NM','Interação N-M','—',1.0),
    ('sigma_c_C','Tensão betão CAR','MPa',None),
    ('sigma_c_QP','Tensão betão QP','MPa',None),
    ('sigma_s_C','Tensão aço CAR','MPa',None),
    ('wk_QP','Largura de fendas QP','mm',None),
)


def cage_rows(region):
    out=[]
    for face,items in region.get('cage',{}).items():
        for i,v in enumerate(items,1):
            v=asdict(v) if is_dataclass(v) else v
            phi,spacing,z=(float(v[k]) for k in ('phi_mm','spacing_mm','depth_mm'))
            if not all(isfinite(x) and x>0 for x in (phi,spacing,z)):
                raise ValueError('Invalid reported reinforcement layer')
            out.append((face,i,phi,spacing,z,pi*phi**2/4*1000/spacing))
    return out


def face_checks(data,region):
    """For each face and check, choose the governing result across mesh sets.
    Keep concomitant N, M and source variant, never combine independent maxima.
    """
    r=data['regions'][region];cat=data.get('variant_catalogue',());limits=data.get('parameters',{})
    if not r.get('selected'):return []
    out=[]
    for face in r.get('cage',{}):
        for key,label,unit,const in CHECKS:
            limit=const if const is not None else limits.get(key)
            if limit is None or not isfinite(float(limit)) or limit<=0:raise ValueError('Missing explicit longitudinal report limit: '+key)
            best=None
            for mesh,g in r.get('governing_by_mesh',{}).items():
                f=g.get('detail',{}).get('faces',{}).get(face)
                if f is None:continue
                q=f.get('checks',{}).get(key)
                if q is None:continue
                value=float(q['value']);i=int(q['variant'])
                if not isfinite(value) or not 0<=i<len(cat):raise ValueError('Invalid longitudinal report evidence')
                case,kind,tag,factor=cat[i]
                row=dict(face=face,check=label,unit=unit,value=value,limit=float(limit),utilization=value/limit,case=case,kind=kind,tag=tag,mesh=mesh,cut=q['cut'],trace_offset_m=q.get('trace_offset_m',0.),N=q['N'],M=q['M'])
                for field in ('station_m','lo_m','hi_m','M_before','M_shift','V_shift','B_width_m'):
                    row[field]=q.get(field)
                row['offset_um']=q['trace_offset_m']*1e6 if 'trace_offset_m' in q else None
                if best is None or row['utilization']>best['utilization']:best=row
            if best is not None:out.append(best)
    return out


def shear_checks(data,region):
    """Report only available B-region shear diagnostics; keep the trace."""
    r=data['regions'][region];cat=data.get('variant_catalogue',());out=[]
    for direction in ('X','Y'):
        for key,label,unit in [('VEd','VEd médio','kN/m'),('strut','Util. escora','—'),('unreinforced','Util. sem armadura de corte','—'),('reinforced','Util. com armadura de corte','—')]:
            best=None
            for mesh,g in r.get('governing_by_mesh',{}).items():
                q=g.get('detail',{}).get('shear',{}).get(direction,{}).get(key)
                if q is None:continue
                value=float(q['value']);i=int(q['variant'])
                if not isfinite(value) or not 0<=i<len(cat):raise ValueError('Invalid B-region shear evidence')
                case,kind,tag,factor=cat[i]
                row=dict(direction=direction,check=label,unit=unit,value=value,case=case,kind=kind,tag=tag,mesh=mesh,cut=q['cut'],trace_offset_m=q.get('trace_offset_m',0.))
                if best is None or value>best['value']:best=row
            if best is not None:out.append(best)
    return out
