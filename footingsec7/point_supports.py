"""Explicit point-load support registration on a wall footing (network 3D only).
Geometry proposes candidates, never certifies column identity or force provenance.
Sections are cadastral until local EC2 checks are qualified.
"""
from copy import deepcopy
from math import isfinite, radians, cos, sin
from .data import CalculationError


def clean_points(rows):
    if not isinstance(rows,list):raise CalculationError('Pilares adicionais: lista inválida.')
    out=[];seen=set()
    for r in rows:
        if not isinstance(r,dict):raise CalculationError('Pilar adicional inválido.')
        n=str(r.get('node','')).strip();shape=r.get('shape','rectangular')
        raw_ref=r.get('independence_reference');ref=raw_ref.strip() if isinstance(raw_ref,str) else ''
        if not n or n in seen:
            raise CalculationError(f'Pilar {n or "sem nó"}: identificação ausente ou duplicada.')
        if shape not in ('rectangular','circular'):
            raise CalculationError(f'Pilar {n}: selecione uma secção válida.')
        try:bx=float(r['bx']);ly=bx if shape=='circular' else float(r['ly'])
        except (ValueError,TypeError,KeyError) as exc:raise CalculationError(f'Pilar {n}: introduza dimensões numéricas em metros.') from exc
        if not all(isfinite(x) and x>0 for x in (bx,ly)):
            raise CalculationError(f'Pilar {n}: as dimensões da secção devem ser positivas e finitas.')
        try:xyz=[float(x) for x in r['xyz']]
        except (ValueError,TypeError,KeyError) as exc:raise CalculationError(f'Pilar {n}: coordenadas XYZ inválidas.') from exc
        if len(xyz)!=3 or not all(isfinite(x) for x in xyz):
            raise CalculationError(f'Pilar {n}: coordenadas XYZ inválidas.')
        if not ref:
            raise CalculationError(f'Pilar {n}: indique a origem das ações nodais (modelo, ficheiro ou referência).')
        if r.get('confirmed_independent') is not True:
            raise CalculationError(f'Pilar {n}: confirme que as ações nodais não estão incluídas nas reações lineares.')
        if shape=='circular':ly=bx
        seen.add(n);out.append(dict(node=n,shape=shape,bx=bx,ly=ly,xyz=xyz,independence_reference=ref,confirmed_independent=True))
    return out


def candidates(entry,registry,coords,nodal_ids,linear_ids):
    """Use actual rotated plan and source level; do not treat higher supports as base loads."""
    from .network_catalog import proposed_pad_geometry
    from .network_interfaces import boundary
    from .site_plan_annotations import declared_support_node_ids,declared_wall_axes,_on_segment
    from shapely.geometry import Polygon,Point
    if entry['kind'] not in ('strip','core'):return []
    if not (entry['extended'].get('core_line_cases') or entry['extended'].get('line_cases')):return []
    p=proposed_pad_geometry(entry,coords);poly=Polygon(boundary(p));owned=declared_support_node_ids(registry)
    owned.update(str(r['node']) for e in registry for r in e.get('confirmed_point_supports',[]))
    own={r['node'] for r in entry.get('confirmed_point_supports',[])};axes=declared_wall_axes(registry,coords)
    zs=[float(coords[n]['z']) for n in entry['nodes'] if n in coords and 'z' in coords[n]]
    if not zs or max(zs)-min(zs)>.02:return []
    z=sum(zs)/len(zs);result=[]
    for n in sorted(set(map(str,nodal_ids))):
        if n in own:result.append(n);continue
        if n in owned or n in linear_ids or n not in coords:continue
        c=coords[n]
        if not all(k in c for k in ('x','y','z')) or abs(float(c['z'])-z)>.02:continue
        x,y=float(c['x']),float(c['y'])
        if not poly.buffer(1e-8).covers(Point(x,y)):continue
        if any(_on_segment(x,y,s,.025) for s in axes):continue
        result.append(n)
    return result


def combined_config(config,entries,project):
    """Read confirmed point loads once, from physical entries. No invented rows."""
    names={m['name'] for m in config['members']};byname={e['name']:e for e in entries}
    coords=project.node_coordinates;declared={str(n) for e in entries if e['kind'] in ('isolated','combined','strip','core') for n in e['nodes']}
    lines={str(r['node']) for r in project.linear_actions.get('rows',[])}
    extras=list(config.get('supplemental_nodal_loads',[]));seen={str(r['node']) for r in extras};new=[]
    all_confirmed=set()
    for e in entries:
        if e['kind'] not in ('strip','core'):continue
        for r in clean_points(e.get('confirmed_point_supports',[])):
            n=r['node']
            if n in all_confirmed or n in declared or n in lines:raise CalculationError(f'Nó {n}: associação pontual duplicada ou já presente nas ações de parede.')
            all_confirmed.add(n)
            if e['name'] not in names:continue
            if n in seen:raise CalculationError(f'Nó {n}: elimine a associação adicional antiga na rede antes de usar a confirmação do cadastro.')
            c=coords.get(n,{})
            if any(k not in c or abs(float(c[k])-v)>1e-8 for k,v in zip(('x','y','z'),r['xyz'])):raise CalculationError(f'Nó {n}: coordenadas alteradas; reconfirme o pilar.')
            zs=[float(coords[j]['z']) for j in e['nodes']]
            if max(abs(float(c['z'])-z) for z in zs)>.02:raise CalculationError(f'Nó {n}: cota diferente da parede; transferência vertical não definida.')
            new.append({**r,'foundation':e['name']});seen.add(n)
    return {**config,'supplemental_nodal_loads':extras+new} if new else config


def pending_candidates(project, names=None):
    """Diagnostic only: candidate IDs are not necessarily structural columns."""
    nodal={str(r.node) for r in project.reaction_table.rows if r.active}
    linear={str(r['node']) for r in project.linear_actions.get('rows',[])}
    old_associated={str(r['node']) for e in project.foundation_registry if e.get('kind')=='network' and e.get('network',{}).get('workflow_role','source')=='source' for r in e['network'].get('supplemental_nodal_loads',[])}
    result={}
    for e in project.foundation_registry:
        if e['kind'] not in ('strip','core') or (names is not None and e['name'] not in names):continue
        try:
            confirmed={r['node'] for r in e.get('confirmed_point_supports',[])}
            unresolved=[n for n in candidates(e,project.foundation_registry,project.node_coordinates,nodal,linear) if n not in confirmed and n not in old_associated]
            if unresolved:result[e['name']]=unresolved
        except (ValueError,TypeError,KeyError):continue
    return result
