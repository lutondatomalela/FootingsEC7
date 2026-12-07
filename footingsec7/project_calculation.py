"""Physical project planner and one-pass calculation (v2.1). No implicit unions.
A plan is a snapshot of the physical registry, not a second set of foundations.
"""
from copy import deepcopy
from dataclasses import asdict
from itertools import combinations
from hashlib import sha256
from math import isfinite
from .data import Geometry, CalculationError
from .network_catalog import proposed_pad_geometry
from .network_interfaces import common_edge_segments
from .network_dependencies import member_names, sign_network_sources, network_source_issues
from .connected_workflow import role, connected_sources, derive_component, install_component, synchronize_component_geometry

PHYSICAL=('isolated','combined','strip','core')

def physical_entries(registry):
    return [e for e in registry if e['kind'] in PHYSICAL]

def _base_z(e,coords):
    zs=[float(coords[n]['z']) for n in e['nodes']]
    if max(zs)-min(zs)>.02:raise CalculationError(e['name']+': cotas de origem incompatíveis.')
    g=e['geometry'] if e['kind']=='isolated' else e['extended']
    return sum(zs)/len(zs)-float(g.get('action_height_above_base',g.get('reference_height',g['h'])))

def continuity_candidates(registry,coords):
    """Find real intersections/edges; missing coordinates cannot create a tie."""
    from shapely.geometry import Polygon
    from .network_interfaces import boundary
    declared=set(); custom={}
    for e in registry:
        if e['kind']!='network' or role(e)!='source':continue
        cfg=e['network']
        for group in cfg.get('merged_plate_groups',[]):declared.update(frozenset(p) for p in combinations(group,2))
        declared.update(frozenset(p) for p in cfg.get('continuity_pairs',[]))
        for m in cfg.get('members',[]):
            if m.get('footprint_local'):custom.setdefault(m['name'],[]).append(m)
    pads=[]; warnings=[]
    for e in physical_entries(registry):
        try:
            p=proposed_pad_geometry(e,coords)
            if e['name'] in custom:raise CalculationError('contorno personalizado: confirmar manualmente')
            z=_base_z(e,coords);poly=Polygon(boundary(p))
            if not poly.is_valid or poly.area<=0:raise CalculationError('contorno inválido')
            pads.append((p,z,poly))
        except (ValueError,TypeError,KeyError) as exc:warnings.append(f'{e["name"]}: {exc}')
    out=[]
    for (a,za,pa),(b,zb,pb) in combinations(pads,2):
        if frozenset((a.name,b.name)) in declared:continue
        area=pa.intersection(pb).area;edge=pa.boundary.intersection(pb.boundary).length;distance=pa.distance(pb)
        if area<=1e-8 and edge<=1e-8 and distance>0.02:continue
        # exact touching edges may require an explicit conforming mesh check later.
        kind='overlap' if area>1e-8 else 'edge' if common_edge_segments(a,b) else 'near'
        compatible=abs(za-zb)<=1e-5 and abs(a.h-b.h)<=1e-8
        # Only propose coplanar interfaces; different-level contact is not monolithic.
        out.append(dict(a=a.name,b=b.name,kind=kind,area=area,edge=edge,distance=distance,
                        compatible=compatible,base_delta_m=abs(za-zb)))
    return out,warnings

def add_confirmed_continuity(registry,coords,pairs,*,ks,kt,mu,reference,nx=8,ny=4):
    """Explicit user-confirmed pairs; do not silently override existing member soil data."""
    from .network_opensees3d import NetworkFriction3D
    if not isfinite(ks) or ks<=0:raise CalculationError('ks positivo obrigatório.')
    fc=NetworkFriction3D(mu,kt,reference);fc.validate()
    options,_=continuity_candidates(registry,coords)
    lookup={frozenset((r['a'],r['b'])):r for r in options}
    if any(type(x) is not int or x<2 or x>24 or x%2 for x in (nx,ny)):raise CalculationError('Malha: números pares entre 2 e 24.')
    candidate=deepcopy(registry);byname={e['name']:e for e in candidate}
    added=[]
    for pair in pairs:
        p=lookup.get(frozenset(pair))
        if not p or not p['compatible'] or p['kind']=='near':raise CalculationError('Continuidade sem interface coplanar admissível: '+str(pair))
        a,b=p['a'],p['b']; names=(a,b)
        token=sha256(repr(sorted(names)).encode()).hexdigest()[:12];name='CONT_AUTO_'+token
        cfg=dict(name=name,members=[{**asdict(proposed_pad_geometry(byname[n],coords,ks)),'Ecm_source':'auto'} for n in names],beams=[],analysis_engine='opensees3d',spatial_load_mode='physical',mesh_nx=nx,mesh_ny=ny,self_weight_factor=1.,recover_plate_sections=True,friction_contact=asdict(fc))
        # For a connected pair, derive existing per-member settings from all sources.
        # Mesh and self-weight are shared settings and must match across sources.
        sources=connected_sources(candidate,dict(kind='network',network=cfg))
        if sources:
            if any(network_source_issues(e['network'],candidate,coords) for e in sources):raise CalculationError('Sincronize as ligações existentes antes de confirmar continuidade.')
            merged=deepcopy(sources[0]['network']) if len(sources)==1 else None
            if merged is None:
                # Separate components may have incompatible settings; require manual review.
                from .connected_workflow import _combine
                try:merged=_combine(sources,name)
                except ValueError:
                    # No path yet between the two existing components. Collect member data
                    # while preserving conflicts for derive_component to reject after joining.
                    merged=sources[0]['network']
            for k in ('analysis_engine','spatial_load_mode','mesh_nx','mesh_ny','self_weight_factor','embedded_beam_names'):
                if k in merged:cfg[k]=deepcopy(merged[k])
            if cfg.get('embedded_beam_names'):raise CalculationError('Rede com nervuras internas: configurar continuidade no editor avançado.')
            bypad={}
            for e in sources:
                sc=e['network'];f=sc.get('friction_contact')
                for m in sc['members']:
                    if m['name'] not in names:continue
                    idx=names.index(m['name']);cfg['members'][idx]=deepcopy(m)
                    if m['name'] in sc.get('ks_estimates',{}):cfg.setdefault('ks_estimates',{})[m['name']]=deepcopy(sc['ks_estimates'][m['name']])
                    if f is None:raise CalculationError('Rede com contacto apenas vertical: configure o contacto tangencial antes de unir.')
                    old=asdict(NetworkFriction3D(**f).for_pad(m['name']));old.pop('by_pad',None);bypad[m['name']]=old
            default=asdict(fc);default.pop('by_pad',None)
            for n in names:bypad.setdefault(n,default)
            if all(x==next(iter(bypad.values())) for x in bypad.values()):cfg['friction_contact']=next(iter(bypad.values()))
            else:cfg['friction_contact']={**default,'by_pad':bypad}
        if p['kind']=='overlap':cfg['merged_plate_groups']=[list(names)]
        else:cfg['continuity_pairs']=[list(names)]
        entry=dict(name=name,kind='network',nodes=list(dict.fromkeys(n for name_ in names for n in byname[name_]['nodes'])),network=sign_network_sources(cfg,candidate,coords))
        candidate.append(entry);added.append(entry)
    # The user selected a common discretization explicitly. Only harmonize
    # components that are joined by these new interfaces, never soil/materials.
    for entry in added:
        for source in connected_sources(candidate,entry):
            c=source['network']
            if (c.get('mesh_nx'),c.get('mesh_ny'))!=(nx,ny):
                c.update(mesh_nx=nx,mesh_ny=ny);source.pop('calculation',None)
        derive_component(candidate,coords,entry) # validate consolidation, not solver qualification
    return candidate

def synchronize_all(registry,coords):
    """Preview supported stale geometry corrections on copy; fail safely otherwise."""
    candidate=deepcopy(registry);changed=[];errors=[];seen=set()
    for e in physical_entries(candidate):
        sources=connected_sources(candidate,e);key=tuple(s['name'] for s in sources)
        if not key or key in seen:continue
        seen.add(key)
        if any(network_source_issues(s['network'],candidate,coords) for s in sources):
            try:changed.extend(synchronize_component_geometry(candidate,coords,e))
            except ValueError as exc:errors.append(str(exc))
    return candidate,changed,errors

def plan_project(project, selected=None):
    """One job per connected component. Errors affect the component, not others.
    No duplicate reactions across jobs; explicit alternatives must be resolved.
    """
    registry=project.foundation_registry
    physical=physical_entries(registry); names={e['name'] for e in physical}
    bynode={}
    for e in physical:
        for n in e['nodes']:
            if n in bynode:raise CalculationError(f'Nó {n} partilhado por {bynode[n]} e {e["name"]}; selecione uma solução física única no cadastro.')
            bynode[n]=e['name']
    # Alternatives and legacy are not silently treated as physical components.
    legacy=[e['name'] for e in registry if e['kind']=='strap']
    if legacy:raise CalculationError('Converter as ligações antigas para 3D: '+', '.join(legacy))
    issues,_=continuity_candidates(registry,project.node_coordinates)
    overlaps=[r for r in issues if r["kind"]=="overlap" and r["base_delta_m"]<=1e-5]
    jobs=[];seen=set();selected=set(selected) if selected is not None else names
    if not selected or not selected<=names:raise CalculationError('Seleção sem fundações físicas válidas.')
    for e in physical:
        if e['name'] not in selected or e['name'] in seen:continue
        sources=connected_sources(registry,e)
        group={n for s in sources for n in member_names(s)} or {e['name']}
        seen.update(group)
        try:
            unresolved=[r for r in overlaps if {r['a'],r['b']}&group]
            if unresolved:raise CalculationError('Sobreposição coplanar por confirmar: '+', '.join(r['a']+' / '+r['b'] for r in unresolved))
            entry=derive_component(registry,project.node_coordinates,e) if sources else e
            if sources:entry=install_component(registry,entry)
            jobs.append(dict(entry=entry,members=sorted(group),error=''))
        except (ValueError,KeyError,TypeError) as exc:
            jobs.append(dict(entry=None,members=sorted(group),error=str(exc)))
    return jobs

def calculate_job(project,entry):
    from .batch import node_project_from_batch
    from . import calc,extended,network_catalog
    if entry['kind']=='network':return network_catalog.solve_registered_network(entry['network'],project.foundation_registry,project)
    if project.independent_mef_settings.get('enabled') is True and entry['kind'] in ('isolated','combined','strip','core'):
        from .independent_mef import configured_independent
        return network_catalog.solve_registered_network(configured_independent(entry,project),project.foundation_registry,project)
    if entry['kind']=='isolated':
        p=node_project_from_batch(project,entry['nodes'][0]);p.geometry=Geometry(**entry['geometry']);p.foundation_name=entry['name'];return calc.calculate_project(p)
    ext=extended.ExtendedProject.from_dict(entry['extended']);ext.name=entry['name'];return extended.calculate_extended(ext,project,calc)

def result_status(result):return getattr(result,'overall_status',getattr(result,'status','VERIFICAR'))

def calculate_jobs(project,jobs,progress=None,cancel=None,stage_progress=None):
    from .project_export import foundation_input_fingerprint
    from .calculation_progress import calculation_progress, CalculationCancelled, report, checkpoint
    for i,job in enumerate(jobs,1):
        if cancel is not None and cancel.is_set():break
        entry=job['entry'];name=entry['name'] if entry else ', '.join(job['members'])
        if progress:progress(i,len(jobs),name)
        if job['error']:
            yield dict(job,result=None,signature=None);continue
        try:
            signature=foundation_input_fingerprint(project,entry)
            with calculation_progress(stage_progress,cancel):
                report('Preparação do modelo',detail=name)
                r=calculate_job(project,entry)
                checkpoint()
            yield dict(job,result=r,signature=signature)
        except CalculationCancelled:
            break
        except Exception as exc:yield dict(job,result=None,signature=None,error=f'{type(exc).__name__}: {exc}')

def element_rows(job):
    """Individual results only from the same accepted coupled cases. Merged slab
    remains one mechanical entity; never invent separate resistance per source pad."""
    r=job['result'];e=job['entry'];members=job['members']
    if r is None:
        return [dict(name=n,type='Sapata',state='BLOQUEADO',q=None,w=None,M=None,V=None,T=None,detail=job['error']) for n in members]
    from .foundation_network import NetworkResult
    if e['kind']!='network' and not isinstance(r,NetworkResult):
        if e['kind']=='isolated':
            qs=[v.q_max for k,v in r.contacts.items() if k=='SLS' or 'ELS' in k or 'SLS' in k]
            w=r.settlement.get('maximum_mm') if r.settlement.get('computed') else None
        else:
            qs=[v['contact']['qmax'] for c in r.cases if c.kind.startswith('ELS') for v in c.geo];w=None
        return [dict(name=e['name'],type='Sapata',state=result_status(r),q=max(qs,default=None),w=w,M=None,V=None,T=None,detail='Cálculo individual; consultar memória para combinação e base da pressão.')]

    if r.mesh_audit.get('coverage',{}).get('variant_identity_ok') is False:
        return [dict(name=n,type='Sapata',state='BLOQUEADO',q=None,w=None,M=None,V=None,T=None,detail='Cobertura de variantes inválida; recalcular antes de utilizar a envolvente.') for n in members]
    accepted=[c for c in r.cases if c.status=='VERIFICAR'];els=[c for c in accepted if c.kind.startswith('ELS')];elu=[c for c in accepted if c.kind=='ELU'];n_els=sum(c.kind.startswith('ELS') for c in r.cases);n_elu=sum(c.kind=='ELU' for c in r.cases)
    out=[]
    from .network_summary import maximum_downward_by_pad
    downward=[(c,maximum_downward_by_pad(c)) for c in els]
    def max_down(name):
        values=[v.get(name) for c,v in downward if any(p.name==name for p in c.pads)]
        return max(values) if values and all(v is not None for v in values) else None
    def local_checks(name):
        return [v for c in accepted for v in c.horizontal_audit.get('geo_checks',[]) if v['element']==name or name in v['element'].split(' / ')]
    for name in members:
        ps=[p for c in els for p in c.pads if p.name==name]
        pressure=[v for c in els for n,v in c.horizontal_audit.get('els_pressure',{}).items() if n==name]
        checks=local_checks(name)
        state='NÃO OK' if any(v['status']=='NÃO OK' for v in pressure+checks) else ('VERIFICAR' if accepted else 'BLOQUEADO')
        note=f'ELS {len(els)}/{n_els}; ELU {len(elu)}/{n_elu}; w máx. nodal; GEO/EC2 por verificar.' if ps else 'Sem envolvente ELS individual; consultar união física / casos rejeitados.'
        if checks:
            failed=[v for v in checks if v['status']=='NÃO OK']
            if failed:note+=f' {len(failed)} comparações GEO/ELS desfavoráveis.'
        if pressure:
            gov=max(pressure,key=lambda v:v['ratio']);note+=f' σadm ({gov["basis"]}): {gov["q_kPa"]:.2f}/{gov["limit_kPa"]:.2f} kPa.'
        out.append(dict(name=name,type='Sapata',state=state,q=max((p.q_max_kPa for p in ps),default=None),w=max_down(name),M=None,V=None,T=None,detail=note))
    # expose merged names, once per physical union, without assigning same reaction twice
    for name in sorted({p.name for c in els for p in c.pads}-set(members)):
        ps=[p for c in els for p in c.pads if p.name==name]
        pressure=[v for c in els for n,v in c.horizontal_audit.get('els_pressure',{}).items() if n==name]
        state='NÃO OK' if any(v['status']=='NÃO OK' for v in pressure+local_checks(name)) else ('VERIFICAR' if accepted else 'BLOQUEADO')
        out.append(dict(name=name,type='União física',state=state,q=max(p.q_max_kPa for p in ps),w=max_down(name),M=None,V=None,T=None,detail=f'ELS {len(els)}/{n_els}; resposta conjunta, não repartida pelos membros.'))
    from .beam_span_actions import beam_action_points
    for b in e.get('network',{}).get('beams',[]):
        values=[a for c in elu for x in c.beam_actions if x['name']==b['name'] for a,_ in beam_action_points(x)]
        out.append(dict(name=b['name'],type='Viga',state='VERIFICAR' if values else 'BLOQUEADO',q=None,w=None,M=max((abs(x[4]) for x in values),default=None),V=max((abs(x[2]) for x in values),default=None),T=max((abs(x[3]) for x in values),default=None),detail=f'ELU {len(elu)}/{n_elu}; máximos não concomitantes, EC2 por verificar.'))
    return out
