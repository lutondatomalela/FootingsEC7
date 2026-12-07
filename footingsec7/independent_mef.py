"""Use exactly the same plate/contact motor for a single physical foundation.
No fictitious beam, additional supports or implicit estimate of soil stiffness.
Explicit audit path: existing individual GUI/report contracts remain unchanged.
"""
from copy import deepcopy
from .foundation_network import NetworkError
from .network_catalog import proposed_pad_geometry, solve_registered_network
from math import isclose


def independent_config(entry, project, reference_config=None, *, ks=None, friction=None, nx=None, ny=None, local_strip_audit=False, conform_local_strips=False):
    """Reuse a declared member's contact/geometry from an existing network.
    For other projects ks and (if needed) friction must be explicitly supplied.
    """
    name=entry['name']; ref=reference_config or {}
    if ref and ref.get('analysis_engine')!='opensees3d':raise NetworkError('Referência deve utilizar OpenSeesPy 3D.')
    matches=[m for m in ref.get('members',[]) if m['name']==name]
    if len(matches)>1:raise NetworkError('Fundação repetida na referência MEF.')
    if matches:
        from .network_dependencies import source_signature
        signature=ref.get('member_source_signatures',{}).get(name)
        if signature and signature!=source_signature(entry,project.node_coordinates):raise NetworkError('Geometria de origem alterada; confirmar referência.')
        if any(name in group for group in ref.get('merged_plate_groups',[])):raise NetworkError('Fundação pertence a união monolítica; preservar continuidade física.')
        if ks is not None or friction is not None:raise NetworkError('Não misturar parâmetros de referência com parâmetros alternativos.')
        member=deepcopy(matches[0]); fc=deepcopy(ref.get('friction_contact'))
        if fc and fc.get('by_pad'):
            if name not in fc['by_pad']:raise NetworkError('Sem contacto tangencial para '+name)
            fc=deepcopy(fc['by_pad'][name])
    else:
        if ks is None:raise NetworkError('Defina ks fundamentado ou uma rede de referência com esta fundação.')
        from dataclasses import asdict
        member=asdict(proposed_pad_geometry(entry,project.node_coordinates,ks));member['Ecm_source']='auto'
        fc=deepcopy(friction)
    config=dict(name=name,analysis_engine='opensees3d',independent_mef=True,spatial_load_mode='physical',
        members=[member],beams=[],continuity_pairs=[],merged_plate_groups=[],embedded_beam_names=[],
        self_weight_factor=ref.get('self_weight_factor',1.),mesh_nx=nx if nx is not None else ref.get('mesh_nx',12),mesh_ny=ny if ny is not None else ref.get('mesh_ny',12),
        recover_plate_sections=True,auto_mesh_recovery=False,local_strip_audit=bool(local_strip_audit or conform_local_strips),conform_local_strips=bool(conform_local_strips))
    from .network_dependencies import source_signature
    config['member_source_signatures']={name:source_signature(entry,project.node_coordinates)}
    config['source_signature_schema']=1
    if fc:config['friction_contact']=fc
    if name in ref.get('ks_estimates',{}):config['ks_estimates']={name:deepcopy(ref['ks_estimates'][name])}
    # Supplemental confirmed points are gathered from the registry; old network entries
    # may contain additional points, so retain only the points belonging to this member.
    extra=[deepcopy(r) for r in ref.get('supplemental_nodal_loads',[]) if r.get('foundation')==name]
    if extra:config['supplemental_nodal_loads']=extra
    return config


def solve_independent(entry, project, reference_config=None, *, audit_cases=None, **options):
    cfg=independent_config(entry,project,reference_config,**options)
    return solve_registered_network(cfg,project.foundation_registry,project,audit_cases=audit_cases)


def configured_independent(entry, project):
    """Explicit project-wide settings for the independent MEF calculation.

    No inference of stiffness, friction or automatic analytical fallback.
    Connected foundations continue to use their declared network parameters.
    """
    from math import isfinite
    opt=project.independent_mef_settings
    if opt.get('enabled') is not True:raise NetworkError('Percurso MEF independente não ativado.')
    ks=float(opt.get('ks_kN_m3',0));kt=float(opt.get('kt_kN_m3',0));mu=float(opt.get('mu',0));ref=str(opt.get('reference','')).strip()
    if not all(isfinite(v) for v in (ks,kt,mu)) or ks<=0 or not ref:raise NetworkError('Defina ks positivo e referência de caracterização do contacto MEF.')
    if (kt==0 and mu!=0) or (mu==0 and kt!=0) or kt<0 or not 0<=mu<=2:raise NetworkError('Defina kt e μ conjuntamente, ou ambos nulos para contacto exclusivamente vertical.')
    nx,ny=opt.get('mesh_nx',12),opt.get('mesh_ny',12)
    if any(type(n) is not int or not 4<=n<=24 or n%2 for n in (nx,ny)):raise NetworkError('Malha nominal deve ter um número par entre 4 e 24 células por direção.')
    friction=dict(mu=mu,kt_kN_m3=kt,reference=ref) if kt else None
    cfg=independent_config(entry,project,ks=ks,friction=friction,nx=nx,ny=ny)
    cfg['independent_contact_reference']=ref
    return cfg
