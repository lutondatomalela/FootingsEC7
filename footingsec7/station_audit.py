"""Independent, full-model audits of selected physical sections.

Each station uses the same loads, geometry, material and contact configuration
but a separately constrained mesh. Results are not a common-mesh envelope.
"""
from copy import deepcopy
from .foundation_network import NetworkError


def station_configs(config):
    if config.get('analysis_engine')!='opensees3d' or config.get('spatial_load_mode')!='physical':
        raise NetworkError('Auditoria de estações exige MEF físico.')
    selection=config.get('audit_cut_selection')
    if not isinstance(selection,list) or not selection:
        raise NetworkError('Auditoria de estações exige seleção explícita não vazia.')
    try:
        keys=[(r['member'],r['id']) for r in selection]
        if any(not isinstance(v,str) or not v.strip() for k in keys for v in k):raise ValueError()
    except (TypeError,KeyError,ValueError) as exc:raise NetworkError('Identidade de estação inválida.') from exc
    if len(set(keys))!=len(keys):raise NetworkError('Estação duplicada.')
    members={r['name'] for r in config['members']}
    if not {m for m,_ in keys}<=members:raise NetworkError('Estação de fundação ausente do modelo físico.')
    if config.get('contact_policy','auto')=='auto':raise NetworkError('Auditoria por estações exige política de contacto fixa.')
    rows=[]
    for i,(member,station) in enumerate(keys,1):
        c=deepcopy(config)
        c.update(audit_cut_selection=[dict(member=member,id=station)],partition_members=[member],recover_plate_sections=True,local_strip_audit=True,conform_local_strips=True,full_partition_audit=True,auto_mesh_recovery=False)
        rows.append((f'E{i:03d}',c))
    return rows
