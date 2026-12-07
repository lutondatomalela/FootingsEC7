"""Complementary, conforming full-plate cuts. Diagnostic discrete action/reaction,
not local reinforcement design. No force or corner allocation is invented.
"""
from collections import defaultdict
from math import hypot, isfinite
import numpy as np
from shapely.errors import GEOSException


def complementary_plans(plans, pads):
    """Both half-planes of each section; rectangle large enough to cover any
    physical union of registered plates. Original physical station is unchanged.
    """
    if not pads: return []
    xmin=min(p.x-hypot(p.B,p.L)/2 for p in pads)
    xmax=max(p.x+hypot(p.B,p.L)/2 for p in pads)
    ymin=min(p.y-hypot(p.B,p.L)/2 for p in pads)
    ymax=max(p.y+hypot(p.B,p.L)/2 for p in pads)
    extent=2*hypot(xmax-xmin,ymax-ymin)+1.
    out=[]
    for r in plans:
        for side in (-1,1):
            out.append(dict(r, id=r['id']+f'/integral/{side:+d}',
                side=side, partition_pair=r['id'], original_strip_width_m=r['strip_width_m'], original_strip_side=r['side'], strip_width_m=2*extent,
                strip_length_m=extent, full_partition=True))
    return out


def review_partitions(patches):
    """Compare two genuinely complementary discrete cuts at the same origin.
    Head vectors are expressed in opposite local (n,t) frames; transform
    before comparing. Both must be resolved, conforming and corner-free.
    """
    grouped=defaultdict(list)
    for r in patches:
        if r.get('full_partition'):
            grouped[r['physical_element'],r['member'],r['partition_pair']].append(r)
    out=[]
    for (plate,member,pair),rs in grouped.items():
        row=dict(physical_element=plate,member=member,id=pair,status='NÃO AVALIÁVEL',scope='Ação–reação discreta em corte integral; não é verificação resistente local.')
        try:
            if len(rs)!=2 or {r['side'] for r in rs}!={-1,1}:raise ValueError('Partições complementares em falta ou duplicadas.')
            a,b=sorted(rs,key=lambda r:r['side'])
            if not np.allclose(a['origin_global'],b['origin_global'],rtol=0,atol=1e-8) or not np.allclose(a['normal_global'],b['normal_global'],rtol=0,atol=1e-8):raise ValueError('Estações físicas distintas.')
            for r in (a,b):
                if r.get('status')!='EQUILÍBRIO DISCRETO — POR VERIFICAR' or not r.get('target_geometry_match'):raise ValueError('Partição sem equilíbrio ou conformidade geométrica.')
                h=r.get('head_flux',{})
                if h.get('status')!='INTERVALO NODAL — POR VERIFICAR' or h.get('head_ambiguous_nodes')!=0:raise ValueError('Cabeça não recuperada de forma unívoca.')
            ha,hb=a['head_flux'],b['head_flux']
            if abs(ha['head_length_m']-hb['head_length_m'])>1e-7:raise ValueError('Comprimentos de corte distintos.')
            # Geometric complement: two disjoint interiors and common interface.
            from shapely.geometry import Polygon, MultiPolygon
            def geometry(r):
                parts=r.get('patch_components_global_m')
                if not parts:return Polygon(r['patch_boundary_global_m'])
                polygons=[Polygon(v) for v in parts]
                return polygons[0] if len(polygons)==1 else MultiPolygon(polygons)
            pa,pb=geometry(a),geometry(b)
            if not pa.is_valid or not pb.is_valid or pa.intersection(pb).area>1e-7:raise ValueError('Partições sobrepostas ou inválidas.')
            if abs(pa.area+pb.area-float(a['plate_area_m2']))>1e-7 or abs(float(a['plate_area_m2'])-float(b['plate_area_m2']))>1e-7:raise ValueError('Partições não cobrem a placa física.')
            sa,sb=set(a['selected_shell_tags']),set(b['selected_shell_tags'])
            if sa&sb or len(sa|sb)!=a['plate_cells'] or a['plate_cells']!=b['plate_cells']:raise ValueError('Partição de elementos incompleta ou sobreposta.')
            if abs(pa.boundary.intersection(pb.boundary).length-ha['head_length_m'])>1e-7:raise ValueError('Fronteira comum diferente da cabeça recuperada.')
            va,vb=ha['head_fixed_6d'],hb['head_fixed_6d'];flip=(-1,-1,1,-1,-1,1)
            if len(va)!=6 or len(vb)!=6:raise ValueError('Torsor incompleto.')
            if any((x is None)!=(y is None) for x,y in zip(va,vb)):raise ValueError('Componentes incompatíveis.')
            if not all(va[i] is not None for i in (2,3,4)):raise ValueError('Componentes verticais indisponíveis.')
            res=[None if x is None else float(x)+f*float(y) for x,y,f in zip(va,vb,flip)]
            if not all(isfinite(v) for v in res if v is not None):raise ValueError('Residual não finito.')
            ratios=[abs(r)/max(1.,abs(x),abs(y)) for r,x,y in zip(res,va,vb) if r is not None]
            accepted=max(ratios)<=1e-6
            row.update(status='EQUILÍBRIO COMPLEMENTAR — POR VERIFICAR' if accepted else 'RESIDUAL COMPLEMENTAR EXCEDIDO',origin_global=a['origin_global'],normal_global=a['normal_global'],length_m=ha['head_length_m'],head_negative_6d=va,head_positive_6d=vb,residual_6d=res,max_relative_residual=max(ratios))
            if accepted and 'original_strip_width_m' in a and 'original_strip_side' in a:
                from .section_trace import recover_local_trace
                row['local_trace']=recover_local_trace(ha,hb,a['origin_global'],a['normal_global'],a['original_strip_width_m'],a['original_strip_side'])
        except (ValueError,TypeError,KeyError,ArithmeticError,GEOSException) as exc:row['reason']=str(exc)
        out.append(row)
    return out


def export_rows(result):
    for c in result.cases:
        for r in c.horizontal_audit.get('complementary_partitions',[]):
            yield dict(caso=c.case,tipo=c.kind,**r)


def select_cut_plans(plans, selection):
    """Explicit selection by physical member and station, not load filtering."""
    from .foundation_network import NetworkError
    if not isinstance(selection,list) or not selection:
        raise NetworkError('Seleção de cortes: lista não vazia exigida.')
    try:
        keys=[(r['member'],r['id']) for r in selection]
        if any(not isinstance(v,str) or not v.strip() for k in keys for v in k):raise ValueError()
    except (TypeError,KeyError,ValueError) as exc:
        raise NetworkError('Seleção de cortes: indicar member e id válidos.') from exc
    if len(set(keys))!=len(keys):raise NetworkError('Seleção de cortes duplicada.')
    out=[r for r in plans if (r['member'],r['id']) in keys]
    actual=[(r['member'],r['id']) for r in out]
    if sorted(actual)!=sorted(keys):raise NetworkError('Seleção de cortes: estação em falta ou ambígua.')
    return out
