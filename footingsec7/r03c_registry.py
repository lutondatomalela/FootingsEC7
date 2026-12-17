"""Read the FootingsEC7 source registry for the R03C preprocessor.
No reliance on archived MEF outputs or project-specific identifiers.
Reject unsupported geometry/actions rather than silently dropping them.
"""
from dataclasses import dataclass
import numpy as np
from .r03c_geometry import group_plates, footprint


@dataclass
class RegistryPlan:
    entries: dict
    pads: dict
    plate_groups: list
    components: list
    beams: list


def read_registry(project, *, standalone_properties=None):
    entries={};pads={};beams=[];joins=[];beam_names=set();beam_pairs=set()
    coords=project['node_coordinates'];registry=project['foundation_registry']
    def xy(node):
        c=coords[node];v=np.array([c['x'],c['y']],float)
        if not np.isfinite(v).all():raise ValueError('Invalid node coordinates')
        return v
    fields=('x','y','B','L','h','angle_deg','Ecm_MPa','nu','ks_kN_m3')
    for e in registry:
        if e['kind']!='network':
            n=e['name']
            if n in entries or e['kind'] not in ('isolated','combined','strip','core'):raise ValueError('Duplicate or unsupported foundation')
            entries[n]=e;continue
        c=e['network']
        if c.get('workflow_role','source')!='source':continue
        if any(c.get(k) for k in ('supplemental_nodal_loads','embedded_beam_names','continuity_pairs')):raise ValueError('Unsupported supplemental loads or connections')
        for p in c.get('members',[]):
            n=p['name'];v={k:float(p[k]) for k in fields}
            if not np.isfinite(list(v.values())).all():raise ValueError('Nonfinite plate definition')
            if n in pads and any(abs(pads[n][k]-v[k])>1e-9 for k in fields):raise ValueError('Conflicting physical plate definitions')
            pads.setdefault(n,dict(name=n,**v))
        joins.extend(c.get('merged_plate_groups',[]))
        for b in c.get('beams',[]):
            n=b['name'];pair=frozenset((b['start'],b['end']))
            if n in beam_names or pair in beam_pairs or len(pair)!=2:raise ValueError('Duplicate or degenerate beam')
            beam_names.add(n);beam_pairs.add(pair)
            beams.append(dict(name=n,start=b['start'],end=b['end'],b=float(b['b']),h=float(b['h']),axis_xy=[xy(b[k]).tolist() for k in ('start_node','end_node')]))
    if not entries or not set(pads)<=set(entries):raise ValueError('Unknown physical plate in registry')
    props=('Ecm_MPa','nu','ks_kN_m3')
    if standalone_properties is None and pads:
        values={tuple(p[k] for k in props) for p in pads.values()}
        if len(values)==1:
            standalone_properties=dict(zip(props,next(iter(values))))
            # The independent solver's explicit soil stiffness takes precedence.
            setting=project.get('independent_mef_settings',{})
            if 'ks_kN_m3' in setting:standalone_properties['ks_kN_m3']=float(setting['ks_kN_m3'])
    for n,e in entries.items():
        g=e['geometry'] if e['kind']=='isolated' else e['extended']
        if n not in pads:
            if e['kind']!='isolated' or len(e['nodes'])!=1 or standalone_properties is None:raise ValueError('Standalone plate needs explicit placement and properties')
            a=float(g.get('angle_deg',0.));t=np.deg2rad(a);R=np.array([[np.cos(t),np.sin(t)],[-np.sin(t),np.cos(t)]])
            center=xy(e['nodes'][0])-np.array([g['column_offset_x'],g['column_offset_y']])@R
            pads[n]=dict(name=n,x=float(center[0]),y=float(center[1]),angle_deg=a,**{k:float(g[k]) for k in ('B','L','h')},**{k:float(standalone_properties[k]) for k in props})
        p=pads[n];footprint(p)
        if any(abs(p[k]-float(g[k]))>1e-9 for k in ('B','L','h')):raise ValueError('Stale network plate dimensions')
        if not np.isfinite([p[k] for k in props]).all() or min(p['Ecm_MPa'],p['ks_kN_m3'])<=0 or not -1<p['nu']<.5:raise ValueError('Invalid plate material or soil stiffness')
    if any(not {b['start'],b['end']}<=set(entries) for b in beams):raise ValueError('Unknown beam endpoint')
    plate_groups=group_plates(entries,joins)
    components=group_plates(entries,[*plate_groups,*[(b['start'],b['end']) for b in beams]])
    return RegistryPlan(entries,pads,plate_groups,components,beams)
