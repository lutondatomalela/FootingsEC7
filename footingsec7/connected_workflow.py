"""Derive a single calculation model from confirmed physical connections.

The original entries remain editable. Never silently choose inconsistent
alternatives or re-sign altered foundation geometry. Derived results are not
physical definitions and must not reintroduce removed beams.
"""
from copy import deepcopy
from hashlib import sha256
import json
from .network_dependencies import compose_networks, member_names, network_source_issues, sign_network_sources
from .foundation_network import NetworkError

MAX_SPATIAL_FOUNDATIONS = 20


def role(entry):
    return entry.get('network', {}).get('workflow_role', 'source')


def is_model(entry):
    return entry.get('kind') == 'network' and role(entry) in ('automatic', 'alternative')


def _key(value):
    return json.dumps(value, sort_keys=True, ensure_ascii=False, separators=(',', ':'))


def _connection(beam):
    return tuple(sorted(((str(beam.get('start','')), str(beam.get('start_node') or 'CENTRO')),
                         (str(beam.get('end','')), str(beam.get('end_node') or 'CENTRO')))))


def _deduplicated_configurations(entries):
    """Remove only byte-equivalent beam definitions, never distinct alternatives."""
    beams = {}; names = {}; configs = []
    for e in entries:
        c = deepcopy(e['network']); c.pop('workflow_role', None); c.pop('workflow_sources', None)
        fresh=[]
        for b in c.get('beams', []):
            k=_connection(b); n=str(b.get('name','')).casefold()
            if k in beams:
                if beams[k] != b:
                    raise NetworkError(f'Ligação {b.get("name", k)}: definições divergentes. Reveja as alternativas no cadastro.')
                continue
            if n and n in names and names[n]!=k:
                raise NetworkError(f'Nome de viga repetido: {b["name"]}. Distinga as ligações antes de calcular.')
            beams[k]=b; names[n]=k; fresh.append(b)
        c['beams']=fresh; configs.append(c)
    return configs


def _combine(entries, name):
    configs=_deduplicated_configurations(entries)
    if len(configs)==1:
        c=configs[0];c['name']=name;return c
    return compose_networks(configs,name)


def archive_equivalent_models(registry):
    """Mark existing multi-beam snapshots only if exactly reproduced by singles.

    This is non-destructive; intentionally different configurations stay visible.
    Called at project load so editing a physical beam cannot resurrect an old copy.
    """
    singles=[e for e in registry if e.get('kind')=='network' and role(e)=='source'
             and len(e.get('network',{}).get('beams',[]))==1]
    for entry in registry:
        if entry.get('kind')!='network' or role(entry)!='source':continue
        c=entry['network']; bs=c.get('beams',[])
        if len(bs)<2:continue
        matches=[]
        for b in bs:
            same=[e for e in singles if e['network']['beams'][0]==b]
            if len(same)!=1:break
            matches.append(same[0])
        if len(matches)!=len(bs):continue
        try:
            candidate=_combine(matches,entry['name'])
        except (ValueError, KeyError, TypeError):continue
        # All mechanical inputs (including special continuity and supplementary
        # loads) must match; recovery is output-only, not an alternative model.
        simple_keys=('analysis_engine','spatial_load_mode','mesh_nx','mesh_ny','self_weight_factor',
            'friction_contact','merged_plate_groups','embedded_beam_names','continuity_pairs','supplemental_nodal_loads')
        if any(candidate.get(k)!=c.get(k) for k in simple_keys):continue
        if candidate.get('ks_estimates',{})!=c.get('ks_estimates',{}):continue
        if {m['name']:_key(m) for m in candidate['members']} != {m['name']:_key(m) for m in c['members']}:continue
        c['workflow_role']='alternative'
    return registry


def connected_sources(registry, selected):
    """Transitive closure of declared beams, not just immediate neighbours."""
    if is_model(selected):
        if role(selected)=='alternative':return []  # explicitly selected historical analysis
        seed=set(member_names(selected))
    elif selected.get('kind')=='network':seed=set(member_names(selected))
    elif selected.get('kind') in ('isolated','combined','strip','core'):seed={selected['name']}
    else:return []
    sources=[e for e in registry if e.get('kind')=='network' and not is_model(e)]
    chosen=[]; pending=list(sources)
    while True:
        hit=[e for e in pending if seed.intersection(member_names(e))]
        if not hit:break
        for e in hit:seed.update(member_names(e)); chosen.append(e);pending.remove(e)
    return sorted(chosen,key=lambda e:e['name'].casefold())


def derive_component(registry, coords, selected):
    sources=connected_sources(registry,selected)
    if not sources:return None
    # Legacy strap definitions may represent other alternatives: do not omit one silently.
    nodes={n for e in sources for n in e['nodes']}
    legacy=[e['name'] for e in registry if e.get('kind')=='strap' and nodes.intersection(e.get('nodes',[]))]
    if legacy:raise NetworkError('Existem vigas 1D legadas ligadas ao conjunto: '+', '.join(legacy)+'. Converta ou reveja essas ligações antes de calcular.')
    for e in sources:
        issues=network_source_issues(e['network'],registry,coords)
        if issues:raise NetworkError(f'{e["name"]}: '+'; '.join(issues)+' Confirme a ligação no editor.')
    if len(sources)==1:return sources[0]
    names=sorted({n for e in sources for n in member_names(e)},key=str.casefold)
    token=sha256(_key(names).encode()).hexdigest()[:10]
    name=f'Conjunto {names[0]} ({len(names)} sapatas) [{token}]'
    cfg=_combine(sources,name)
    cfg['recover_plate_sections']=True
    cfg['workflow_role']='automatic';cfg['workflow_sources']=[e['name'] for e in sources]
    cfg=sign_network_sources(cfg,registry,coords)
    byname={e['name']:e for e in registry}
    ids=list(dict.fromkeys(n for m in cfg['members'] for n in byname[m['name']]['nodes']))
    return dict(name=name,kind='network',nodes=ids,network=cfg)


def install_component(registry, component):
    """Persist a single derived calculation per component, not per selected pad."""
    if role(component)!='automatic':return component
    names=set(member_names(component)); keep=[]
    for e in registry:
        if role(e)=='automatic' and names.intersection(member_names(e)):
            if e['name']==component['name'] and e.get('network')==component['network']:
                component=e
            continue
        keep.append(e)
    if any(e['name'].casefold()==component['name'].casefold() for e in keep):
        raise NetworkError('Nome interno do conjunto já utilizado; renomeie a entidade em conflito.')
    registry[:]=keep+[component]
    return component


def current_component(registry, coords, entry):
    """Export only the exact currently calculated topology."""
    if role(entry)=='alternative':return entry
    if role(entry)=='automatic' or entry.get('kind')=='network':
        return derive_component(registry,coords,entry)
    return entry


def inherit_connection_properties(config,registry,coords):
    """Use existing confirmed defaults without concealing inconsistent alternatives."""
    result=deepcopy(config)
    sources=connected_sources(registry,dict(kind='network',network=config))
    if not sources or any(network_source_issues(e['network'],registry,coords) for e in sources):return result
    configs=[e['network'] for e in sources]
    for key in ('analysis_engine','spatial_load_mode','mesh_nx','mesh_ny','self_weight_factor','friction_contact'):
        val=configs[0].get(key)
        if val is not None and all(c.get(key)==val for c in configs):result[key]=deepcopy(val)
    all_members=[m for c in configs for m in c.get('members',[])]
    ks={m['ks_kN_m3'] for m in all_members}
    for i,m in enumerate(result['members']):
        old=[v for v in all_members if v['name']==m['name']]
        if old and all(v==old[0] for v in old):
            result['members'][i]=deepcopy(old[0])
            refs=[c['ks_estimates'][m['name']] for c in configs if m['name'] in c.get('ks_estimates',{})]
            if refs and all(v==refs[0] for v in refs):result.setdefault('ks_estimates',{})[m['name']]=deepcopy(refs[0])
        elif not old and len(ks)==1:m['ks_kN_m3']=next(iter(ks))
    return result


def sync_registered_geometry(registry,coords,old):
    """Follow an explicit cadastral edit only for geometries matching the old proposal.

    Never silently replace a manually modelled pad or accept an already stale
    connection. Unsupported rotations remain subject to full review.
    """
    from .network_catalog import proposed_pad_geometry,resolve_network_joint_beams,_check_rotated_member
    from .foundation_network import NetworkPad,NetworkBeam,_validate
    from math import isclose
    name=old['name']; previous=[old if e['name']==name else e for e in registry]
    new=next(e for e in registry if e['name']==name)
    changed=[]
    keys=('x','y','B','L','h','angle_deg')
    for e in registry:
        if e.get('kind')!='network' or is_model(e) or name not in member_names(e):continue
        cfg=e['network']
        if network_source_issues(cfg,previous,coords):continue
        copycfg=deepcopy(cfg)
        try:
            m=next(m for m in copycfg['members'] if m['name']==name)
            if m.get('footprint_local'):continue
            p=proposed_pad_geometry(old,coords,m['ks_kN_m3']);q=proposed_pad_geometry(new,coords,m['ks_kN_m3'])
            if not all(isclose(float(m.get(k,0)),getattr(p,k),abs_tol=1e-8,rel_tol=0) for k in keys):continue
            _check_rotated_member(new,q)
            m.update({k:getattr(q,k) for k in keys})
            resolved=resolve_network_joint_beams(copycfg['beams'],registry,coords,members=copycfg['members'])
            _validate([NetworkPad(**{k:v for k,v in v.items() if k!='Ecm_source'}) for v in copycfg['members']],
                [NetworkBeam(**{k:v for k,v in v.items() if k!='Ecm_source'}) for v in resolved],[],grid=10,continuity_pairs=copycfg.get('continuity_pairs',[]))
            e['network']=sign_network_sources(copycfg,registry,coords);e.pop('calculation',None);changed.append(e['name'])
        except (ValueError,TypeError,KeyError):continue
    return changed


def synchronize_component_geometry(registry,coords,selected):
    """Explicit cadastral synchronization, atomically checking all beam endpoints.

    No attempt is made to change custom footprints or force loads to fit.
    Changes to endpoint coordinates are not automatically accepted.
    """
    from .network_catalog import proposed_pad_geometry,resolve_network_joint_beams,_check_rotated_member
    from .foundation_network import NetworkPad,NetworkBeam,_validate
    sources=connected_sources(registry,selected)
    if not sources:raise NetworkError('Selecione uma sapata ou viga física ligada.')
    byname={e['name']:e for e in registry};changes=[]
    for e in sources:
        cfg=deepcopy(e['network']);issues=network_source_issues(cfg,registry,coords)
        if not issues:continue
        members={m['name'] for m in cfg['members']}
        allowed={n+': geometria/implantação da fundação alterada após guardar a rede.' for n in members}
        if any(i not in allowed for i in issues):raise NetworkError(f'{e["name"]}: reveja manualmente a ligação: '+ '; '.join(issues))
        for m in cfg['members']:
            if m['name']+': geometria/implantação da fundação alterada após guardar a rede.' not in issues:continue
            if m.get('footprint_local'):raise NetworkError(f'{m["name"]}: contorno personalizado exige revisão manual.')
            base=byname[m['name']]
            # Scope restricted to known rotated strip transfer; the user sees
            # and confirms the cadastral geometry before calling this function.
            q=proposed_pad_geometry(base,coords,m['ks_kN_m3'])
            if base['kind']!='strip' or not base.get('extended',{}).get('frame'):raise NetworkError(f'{m["name"]}: reveja manualmente a alteração de geometria.')
            _check_rotated_member(base,q)
            m.update({k:getattr(q,k) for k in ('x','y','B','L','h','angle_deg')})
            if m['name'] in cfg.get('ks_estimates',{}):
                from .vertical_estimate import validate_record
                validate_record(cfg['ks_estimates'][m['name']],m)
        resolved=resolve_network_joint_beams(cfg['beams'],registry,coords,members=cfg['members'])
        _validate([NetworkPad(**{k:v for k,v in m.items() if k!='Ecm_source'}) for m in cfg['members']],
                  [NetworkBeam(**{k:v for k,v in b.items() if k!='Ecm_source'}) for b in resolved],[],grid=10,continuity_pairs=cfg.get('continuity_pairs',[]))
        changes.append((e,sign_network_sources(cfg,registry,coords)))
    # Confirm that all physical definitions can be assembled after the edit.
    tentative=deepcopy(registry);new={e['name']:cfg for e,cfg in changes}
    for e in tentative:
        if e['name'] in new:e['network']=new[e['name']]
    current=derive_component(tentative,coords,selected)
    if current is None:raise NetworkError('Conjunto sem ligações físicas.')
    cfg=current['network'];resolved=resolve_network_joint_beams(cfg['beams'],tentative,coords,members=cfg['members'])
    _validate([NetworkPad(**{k:v for k,v in m.items() if k!='Ecm_source'}) for m in cfg['members']],
              [NetworkBeam(**{k:v for k,v in b.items() if k!='Ecm_source'}) for b in resolved],[],grid=10,continuity_pairs=cfg.get('continuity_pairs',[]))
    for e,cfg in changes:e['network']=cfg;e.pop('calculation',None)
    for e in registry:
        if role(e)=='automatic' and set(member_names(e)).intersection(member_names(current)):e.pop('calculation',None)
    return [e['name'] for e,_ in changes]
