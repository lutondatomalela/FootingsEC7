"""Vertical transport of moments in the existing bearing-resultant convention.

NetworkSpatialAction uses (Mx, My) = (-RX, RY) when applied to OpenSees.
With global Z upwards, r=(0,0,z), F=(Hx,Hy,-N), r×F=(-z*Hy,z*Hx,0).
Thus BOTH increments in the bearing convention are positive (Hy*z, Hx*z).
This does not certify the convention or datum of imported intrinsic moments.
"""
from math import isfinite
from .data import CalculationError


def reference_height(value):
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not isfinite(value) or value < 0:
        raise CalculationError('Altura das ações acima da base: valor finito e não negativo obrigatório.')
    return float(value)


def base_moments(mx, my, hx, hy, z):
    """Return intrinsic moments at base, before any XY eccentricity.

    Inputs and outputs are in bearing convention, NOT right-hand global RX/RY.
    No translation of the original applied force or change of source sign.
    """
    z = reference_height(z)
    if not all(isfinite(v) for v in (mx, my, hx, hy)):
        raise CalculationError('Transporte de momentos: ação não finita.')
    return mx + hy*z, my + hx*z


def apply_top_reference(project):
    """Apply the declared input policy, NOT to already reduced internal actions.

    Re-sign only previously valid networks, and only for this authorized height
    change. Never legitimise stale geometry or endpoint signatures.
    """
    if getattr(project, 'action_reference_policy', 'registered') != 'footing_top':
        return project
    from .network_dependencies import network_source_issues, sign_network_sources
    registry=project.foundation_registry; coords=project.node_coordinates
    valid=[e for e in registry if e.get('kind')=='network' and not network_source_issues(e['network'],registry,coords)]
    def height(value):
        h=reference_height(value)
        if h<=0:raise CalculationError('Espessura positiva obrigatória para altura de referência.')
        return h
    project.geometry.action_height_above_base=height(project.geometry.h)
    if project.extended_foundation:
        project.extended_foundation['reference_height']=height(project.extended_foundation.get('h',project.geometry.h))
    for g in project.node_geometries.values():
        g['action_height_above_base']=height(g.get('h',project.geometry.h))
    changed=set()
    for e in registry:
        if e.get('kind') not in ('isolated','combined','strip','core'):continue
        g=e['geometry' if e['kind']=='isolated' else 'extended']
        key='action_height_above_base' if e['kind']=='isolated' else 'reference_height'
        h=height(g['h'])
        if g.get(key)!=h:
            g[key]=h; e.pop('calculation',None); changed.add(e['name'])
    for e in valid:
        cfg=e['network']
        if changed & {m['name'] for m in cfg.get('members',[])}:
            e['network']=sign_network_sources(cfg,registry,coords);e.pop('calculation',None)
    return project


def audit_reference_levels(entries, coordinates, names, supplemental=(), *, policy='registered'):
    """Record relative source levels and inferred base/top, never certify datum.

    Imported node Z is evidence of node position only. Actual base elevations
    and the reaction reduction plane need separate documentary confirmation.
    No automatic height update or alteration of geometry.
    """
    byname={e['name']:e for e in entries}
    rows=[]
    for name in names:
        e=byname[name]; isolated=e['kind']=='isolated'
        g=e['geometry' if isolated else 'extended']
        key='action_height_above_base' if isolated else 'reference_height'
        h=float(g['h']); z=reference_height(h if policy=='footing_top' else g.get(key,0.55))
        if not isfinite(h) or h<=0:raise CalculationError('Espessura inválida: '+name)
        ids=list(dict.fromkeys([str(n) for n in e.get('nodes',[])]+[str(r['node']) for r in supplemental if r['foundation']==name]))
        levels=[];missing=[]
        for n in ids:
            raw=coordinates.get(n,{}).get('z')
            if isinstance(raw,bool) or not isinstance(raw,(int,float)) or not isfinite(raw):missing.append(n)
            else:levels.append(float(raw))
        spread=max(levels)-min(levels) if levels else None
        consistent=bool(ids) and not missing and spread is not None and spread<=0.02
        # Mean Z is descriptive only; never use it to create a datum for the solver.
        datum=sum(levels)/len(levels) if consistent else None
        rows.append(dict(member=name,kind=e['kind'],h_m=h,reference_height_m=z,height_source='Face superior — z=h' if policy=='footing_top' else 'Cadastro' if key in g else 'Valor predefinido',
            node_count=len(ids),missing_node_z=missing,source_z_min_m=min(levels) if levels else None,
            source_z_max_m=max(levels) if levels else None,source_z_spread_m=spread,
            source_z_mean_m=datum,inferred_base_z_m=datum-z if datum is not None else None,
            inferred_top_z_m=datum-z+h if datum is not None else None,
            source_above_inferred_top_m=z-h,source_level_consistent=consistent,
            status='HIPÓTESE ADOTADA — ação no topo da sapata' if policy=='footing_top' else 'POR VERIFICAR — cota de base e plano de redução não documentados'))
    return dict(rows=rows,policy=policy,reference_defined=policy=='footing_top',qualified=False,scope='Cotas inferidas sob a hipótese de altura adotada; não são cotas de execução. Verificar também sinais dos momentos intrínsecos e níveis das vigas.')


REFERENCE_HEADERS=['Fundação','Espessura (m)','Altura de referência (m)','Cota nó mín. (m)','Cota nó máx. (m)','Base inferida (m)','Topo inferido (m)','Origem da altura','Estado']

def reference_rows(result):
    for r in result.mesh_audit.get('action_reference',{}).get('rows',[]):
        yield [r.get(k) for k in ('member','h_m','reference_height_m','source_z_min_m','source_z_max_m','inferred_base_z_m','inferred_top_z_m','height_source','status')]
