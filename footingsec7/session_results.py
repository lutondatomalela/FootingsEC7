"""Session results: invalidate by physical scope and actual input fingerprint.

A status in the registry is historical; a cached result is only current when its
physical inputs and connectivity still match. No resistant calculations here.
"""
from copy import deepcopy
from .project_export import foundation_input_fingerprint, _FingerprintContext
from .connected_workflow import connected_sources, current_component, role
from .network_dependencies import member_names


def current_entry(project, entry, signature):
    if not signature or foundation_input_fingerprint(project,entry)!=signature:
        return False
    if entry['kind']=='network':
        if role(entry)=='alternative':return False
        current=current_component(project.foundation_registry,project.node_coordinates,entry)
        return current is not None and current['network']==entry['network']
    if entry['kind'] in ('isolated','combined','strip','core'):
        return not connected_sources(project.foundation_registry,entry)
    return False


def prune_results(project, cache, *, affected=(), global_change=False):
    """Keep unrelated current results; affected is a set of physical names.

    Also invalidate a whole connected result when any of its members changes.
    Rejected/failed jobs are not represented as valid results.
    """
    affected=set(affected); byname={e['name']:e for e in project.foundation_registry}
    context=_FingerprintContext(project)
    def touched(e):
        return e['name'] in affected or (e['kind']=='network' and bool(set(member_names(e))&affected))
    for e in project.foundation_registry:
        c=e.get('calculation')
        if not c:continue
        signature=c.get('fingerprint')
        if global_change or touched(e) or (signature and foundation_input_fingerprint(project,e,_context=context)!=signature):
            e.pop('calculation',None)
    kept={}
    for key,job in cache.items():
        entry=byname.get(key)
        if global_change or entry is None or touched(entry) or affected.intersection(job.get('members',())):continue
        if job.get('result') is None:continue
        try:
            if current_entry(project,entry,job.get('signature')):kept[key]=job
        except (ValueError,TypeError,KeyError):continue
    return kept


def cache_job(project,entry,result):
    members=sorted(member_names(entry)) if entry['kind']=='network' else [entry['name']]
    return dict(entry=deepcopy(entry),members=members,error='',result=result,
                signature=foundation_input_fingerprint(project,entry))
