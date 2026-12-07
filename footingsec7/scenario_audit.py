"""Controlled paired MEF comparison. Never edit the original project in place."""
from copy import deepcopy
from math import cos,sin,radians
from .foundation_network import NetworkError
from .network_dependencies import network_components


def paired_configs(config):
    """Split only physical beam links, preserving all other load/model inputs.

    Embedded beams cannot be removed by this operation: their contribution to
    the plate geometry would be changed as well.
    """
    if config.get('analysis_engine')!='opensees3d' or config.get('spatial_load_mode')!='physical':
        raise NetworkError('A comparação exige um modelo de referência MEF físico.')
    if config.get('embedded_beam_names') or any(b.get('internal_rib') for b in config.get('beams',[])):
        raise NetworkError('Rede com nervuras incorporadas: separar as vigas de equilíbrio antes da comparação.')
    ref=deepcopy(config);no=deepcopy(config);no['beams']=[]
    for key in ('workflow_role','workflow_sources'):
        ref.pop(key,None);no.pop(key,None)
    groups=network_components(no);out=[]
    for group in groups:
        names=set(group);c=deepcopy(no);c['name']='A — '+', '.join(group)
        c['members']=[m for m in c['members'] if m['name'] in names]
        for key in ('continuity_pairs','merged_plate_groups'):
            c[key]=[g for g in c.get(key,[]) if set(g)<=names]
        for key in ('member_source_signatures','ks_estimates'):
            if key in c:c[key]={n:v for n,v in c[key].items() if n in names}
        c['supplemental_nodal_loads']=[v for v in c.get('supplemental_nodal_loads',[]) if v.get('foundation') in names]
        if c.get('friction_contact',{}).get('by_pad'):
            c['friction_contact']['by_pad']={n:v for n,v in c['friction_contact']['by_pad'].items() if n in names}
        c['independent_mef']=len(group)==1
        out.append(('A',c))
    return out+[('B',ref)]


def zone_rows(result,config):
    """Maxima sampled on original physical footprints, no partition of force.

    Effective pressure is not gross pressure. Shared nodes can appear in both
    geometric zones; nodal maxima do not represent integrated reactions.
    """
    from shapely.geometry import Polygon, Point
    physical={n:u['name'] for u in result.union_audit for n in u.get('members',[])}
    for m in config['members']:
        n=m['name'];owner=physical.get(n,n);B,L=m['B'],m['L'];a=radians(m.get('angle_deg',0));c,s=cos(a),sin(a)
        v=m.get('footprint_local') or [(-B/2,-L/2),(B/2,-L/2),(B/2,L/2),(-B/2,L/2)]
        area=Polygon([(m['x']+c*x-s*y,m['y']+s*x+c*y) for x,y in v]).buffer(1e-8)
        for case in result.cases:
            pts=[r for r in case.contact_points if r['pad']==owner and area.covers(Point(r['x_m'],r['y_m']))] if case.status=='VERIFICAR' else []
            q=max((r['q_effective_kPa'] for r in pts),default=None)
            record=case.horizontal_audit.get('els_pressure',{}).get(owner)
            physical_result=next((x for x in case.pads if x.name==owner),None)
            compare={}
            if q is not None and record and physical_result is not None:
                # The catalog has already checked a common base depth and
                # reference. Apply only that exact pressure conversion.
                delta=record['q_kPa']-physical_result.q_max_kPa
                val=q+delta;limit=record['limit_kPa']
                compare=dict(q_reference_max_kPa=val,pressure_reference=record['basis'],sigma_adm_kPa=limit,pressure_ratio=val/limit,pressure_comparison='NÃO OK' if val>limit else 'OK',physical_plate_pressure_status=record['status'])
            yield dict(member=n,physical_plate=owner,case=case.case,kind=case.kind,numerical_status=case.status,nodes=len(pts),
              q_effective_max_kPa=q,downward_max_mm=max((max(0.,-r['displacement_Z_mm']) for r in pts),default=None),
              q_reference_max_kPa=compare.get('q_reference_max_kPa'),pressure_reference=compare.get('pressure_reference'),sigma_adm_kPa=compare.get('sigma_adm_kPa'),pressure_ratio=compare.get('pressure_ratio'),pressure_comparison=compare.get('pressure_comparison','NÃO AVALIÁVEL'),physical_plate_pressure_status=compare.get('physical_plate_pressure_status'),
              scope='Amostra nodal de zona geométrica; conversão bruta/líquida apenas se demonstrada na placa física; sem partição de forças ou aprovação GEO.')
