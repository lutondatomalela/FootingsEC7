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

def continuity_candidates(registry,coords,*,scope=None):
    """Find real intersections/edges; missing coordinates cannot create a tie."""
    from shapely.geometry import Polygon, box
    from shapely.strtree import STRtree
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
    # Broad phase: expanded bounding boxes, then the original exact predicates.
    # Preserve deterministic registry order and the original 20 mm tolerance.
    scope=None if scope is None else set(scope)
    if not pads:return out,warnings
    index=STRtree([p[2] for p in pads])
    pairs=set()
    for i,(a,za,pa) in enumerate(pads):
        if scope is not None and a.name not in scope:continue
        x0,y0,x1,y1=pa.bounds
        for j in index.query(box(x0-.020000001,y0-.020000001,x1+.020000001,y1+.020000001)):
            j=int(j)
            if i!=j:pairs.add(tuple(sorted((i,j))))
    for i,j in sorted(pairs):
        a,za,pa=pads[i];b,zb,pb=pads[j]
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

def selection_scope(registry, selected=None):
    """Expand named physical selections to confirmed connected components."""
    physical=physical_entries(registry);names={e['name'] for e in physical}
    requested=names if selected is None else set(selected)
    if not requested or not requested<=names:raise CalculationError('Seleção sem fundações físicas válidas.')
    scope=set(requested)
    for e in physical:
        if e['name'] not in requested:continue
        for source in connected_sources(registry,e):scope.update(member_names(source))
    return scope


def synchronize_all(registry,coords,*,selected=None):
    """Preview supported stale geometry corrections on copy; fail safely otherwise."""
    candidate=deepcopy(registry);changed=[];errors=[];seen=set()
    scope=selection_scope(candidate,selected)
    for e in physical_entries(candidate):
        if e['name'] not in scope:continue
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
    from .action_reference import apply_top_reference
    apply_top_reference(project)
    registry=project.foundation_registry
    physical=physical_entries(registry); names={e['name'] for e in physical}
    scope=selection_scope(registry,selected)
    bynode={}
    for e in physical:
        for n in e['nodes']:
            bynode.setdefault(n,set()).add(e['name'])
    conflicts={n:owners for n,owners in bynode.items() if len(owners)>1}
    legacy=[e for e in registry if e['kind']=='strap']
    issues,_=continuity_candidates(registry,project.node_coordinates,scope=scope)
    overlaps=[r for r in issues if r["kind"]=="overlap" and r["base_delta_m"]<=1e-5]
    jobs=[];seen=set();selected=set(selected) if selected is not None else names
    for e in physical:
        if e['name'] not in selected or e['name'] in seen:continue
        sources=connected_sources(registry,e)
        group={n for s in sources for n in member_names(s)} or {e['name']}
        seen.update(group)
        try:
            duplicate=[f'{n}: {", ".join(sorted(owners))}' for n,owners in conflicts.items() if owners&group]
            if duplicate:raise CalculationError('Nós partilhados entre fundações: '+'; '.join(duplicate))
            nodes={n for item in physical if item['name'] in group for n in item['nodes']}
            old=[x['name'] for x in legacy if nodes.intersection(x.get('nodes',[]))]
            if old:raise CalculationError('Converter as ligações antigas para 3D: '+', '.join(old))
            unresolved=[r for r in overlaps if {r['a'],r['b']}&group]
            if unresolved:raise CalculationError('Sobreposição coplanar por confirmar: '+', '.join(r['a']+' / '+r['b'] for r in unresolved))
            entry=derive_component(registry,project.node_coordinates,e) if sources else e
            if sources:
                if entry['network'].get('analysis_engine')!='opensees3d':raise CalculationError('Modelo anterior: converter para OpenSeesPy 3D antes do cálculo.')
                entry=install_component(registry,entry)
            jobs.append(dict(entry=entry,members=sorted(group),error=''))
        except (ValueError,KeyError,TypeError) as exc:
            jobs.append(dict(entry=None,members=sorted(group),error=str(exc)))
    return jobs

def calculate_job(project,entry,*,response_checkpoint_dir=None,case_workers=1):
    from .batch import node_project_from_batch
    from . import calc,extended,network_catalog
    if entry['kind']=='network':return network_catalog.solve_registered_network(entry['network'],project.foundation_registry,project,response_checkpoint_dir=response_checkpoint_dir,case_workers=case_workers)
    if project.independent_mef_settings.get('enabled') is True and entry['kind'] in ('isolated','combined','strip','core'):
        from .independent_mef import configured_independent
        return network_catalog.solve_registered_network(configured_independent(entry,project),project.foundation_registry,project,response_checkpoint_dir=response_checkpoint_dir,case_workers=case_workers)
    if entry['kind']=='isolated':
        p=node_project_from_batch(project,entry['nodes'][0]);p.geometry=Geometry(**entry['geometry']);p.foundation_name=entry['name'];return calc.calculate_project(p)
    ext=extended.ExtendedProject.from_dict(entry['extended']);ext.name=entry['name'];return extended.calculate_extended(ext,project,calc)

def result_status(result):return getattr(result,'overall_status',getattr(result,'status','VERIFICAR'))

def calculate_jobs(project,jobs,progress=None,cancel=None,stage_progress=None,*,response_checkpoint_dir=None,case_workers=1):
    from .project_export import foundation_input_fingerprint, _FingerprintContext
    from time import perf_counter
    from .calculation_progress import calculation_progress, CalculationCancelled, report, checkpoint
    context=_FingerprintContext(project)
    for i,job in enumerate(jobs,1):
        if cancel is not None and cancel.is_set():break
        entry=job['entry'];name=entry['name'] if entry else ', '.join(job['members'])
        if progress:progress(i,len(jobs),name)
        if job['error']:
            yield dict(job,result=None,signature=None);continue
        try:
            started=perf_counter()
            signature=foundation_input_fingerprint(project,entry,_context=context)
            fingerprint_s=perf_counter()-started
            with calculation_progress(stage_progress,cancel):
                report('Preparação do modelo',detail=name)
                options={"response_checkpoint_dir":response_checkpoint_dir} if response_checkpoint_dir is not None else {}
                if case_workers!=1:options["case_workers"]=case_workers
                r=calculate_job(project,entry,**options)
                checkpoint()
            yield dict(job,result=r,signature=signature,timings_s={"fingerprint":fingerprint_s,"total":perf_counter()-started})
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

    from .variant_coverage import result_inventory
    if result_inventory(r)['invalid']:
        elements=[(n,'Sapata') for n in members]+[(b['name'],'Viga') for b in e.get('network',{}).get('beams',[])]+[(u['name'],'União física') for u in r.union_audit]
        return [dict(name=n,type=t,state='BLOQUEADO',q=None,w=None,M=None,V=None,T=None,detail='Cobertura de variantes inválida; recalcular antes de utilizar a envolvente.') for n,t in elements]
    accepted=[c for c in r.cases if c.status=='VERIFICAR'];els=[c for c in accepted if c.kind.startswith('ELS')];elu=[c for c in accepted if c.kind=='ELU'];n_els=sum(c.kind.startswith('ELS') for c in r.cases);n_elu=sum(c.kind=='ELU' for c in r.cases)
    # Report the full expected registry even when the solve was a sample.
    expected=r.mesh_audit.get('coverage',{}).get('expected_variant_ids')
    if expected and all(isinstance(v,(tuple,list)) and len(v)==2 for v in expected):
        n_els=sum(str(v[1]).startswith('ELS') for v in expected);n_elu=sum(v[1]=='ELU' for v in expected)
    candidate_bad={}
    for c in accepted:
        for v in c.horizontal_audit.get('ec2_candidate_checks',[]):
            if v.get('status')=='CANDIDATO DESFAVORÁVEL':
                name=v.get('element');candidate_bad[name]=candidate_bad.get(name,0)+1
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
        note=f'Conjunto: {r.status}; ELS {len(els)}/{n_els}; ELU {len(elu)}/{n_elu}; w máx. nodal; GEO/EC2 por verificar.' if ps else 'Sem envolvente ELS individual; consultar união física / casos rejeitados.'
        if checks:
            failed=[v for v in checks if v['status']=='NÃO OK']
            if failed:note+=f' {len(failed)} comparações GEO/ELS desfavoráveis.'
        if pressure:
            gov=max(pressure,key=lambda v:v['ratio']);note+=f' σadm ({gov["basis"]}): {gov["q_kPa"]:.2f}/{gov["limit_kPa"]:.2f} kPa.'
        if candidate_bad.get(name):note+=f' {candidate_bad[name]} comparações EC2 desfavoráveis para candidatos (não adotados).'
        out.append(dict(name=name,type='Sapata',state=state,q=max((p.q_max_kPa for p in ps),default=None),w=max_down(name),M=None,V=None,T=None,detail=note))
    # expose merged names, once per physical union, without assigning same reaction twice
    for name in sorted(({p.name for c in accepted for p in c.pads}|{u['name'] for u in r.union_audit})-set(members)):
        ps=[p for c in els for p in c.pads if p.name==name]
        pressure=[v for c in els for n,v in c.horizontal_audit.get('els_pressure',{}).items() if n==name]
        state='NÃO OK' if any(v['status']=='NÃO OK' for v in pressure+local_checks(name)) else ('VERIFICAR' if accepted else 'BLOQUEADO')
        out.append(dict(name=name,type='União física',state=state,q=max((p.q_max_kPa for p in ps),default=None),w=max_down(name),M=None,V=None,T=None,detail=f'ELS {len(els)}/{n_els}; resposta conjunta, não repartida pelos membros.'))
    from .beam_span_actions import beam_action_points
    for b in e.get('network',{}).get('beams',[]):
        values=[a for c in elu for x in c.beam_actions if x['name']==b['name'] for a,_ in beam_action_points(x)]
        out.append(dict(name=b['name'],type='Viga',state='VERIFICAR' if values else 'BLOQUEADO',q=None,w=None,M=max((abs(x[4]) for x in values),default=None),V=max((abs(x[2]) for x in values),default=None),T=max((abs(x[3]) for x in values),default=None),detail=f'ELU {len(elu)}/{n_elu}; máximos não concomitantes, EC2 por verificar.'+(f' {candidate_bad[b["name"]]} comparações desfavoráveis para candidatos.' if candidate_bad.get(b['name']) else '')))
    return out
