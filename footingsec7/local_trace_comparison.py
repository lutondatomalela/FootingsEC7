"""Post-process archived local cuts without recalculating or certifying them.

The numerical thresholds are those for physical sections in convergence_audit.
No automatic mesh recommendation: archive metadata does not attest to identical
loads, material data, complete contact checks or all governing combinations.
"""
from math import isclose, isfinite
from .convergence_audit import FLOORS, ConvergenceLimits

COMPONENTS = ('Fn', 'Ft', 'Fz', 'Mn', 'Mt', 'Mz')


def _vector(value, size):
    if not isinstance(value, (list, tuple)) or len(value) != size:
        raise ValueError('Vetor incompleto.')
    if any(type(x) not in (int, float) or not isfinite(x) for x in value):
        raise ValueError('Componente não finita ou não numérica.')
    return tuple(value)


def _same(a, b):
    return len(a) == len(b) and all(isclose(x, y, rel_tol=0., abs_tol=1e-8) for x, y in zip(a,b))


def compare_components(a, b):
    """Signed comparison; no division by near-zero forces in acceptance."""
    a,b = _vector(a,6),_vector(b,6)
    rows = []
    for i, (name,x,y) in enumerate(zip(COMPONENTS,a,b)):
        unit = 'kN' if i < 3 else 'kNm'
        limit = max(FLOORS[unit],ConvergenceLimits().section*max(abs(x),abs(y)))
        delta = abs(y-x)
        rows.append(dict(component=name,unit=unit,a=x,b=y,delta=delta,limit=limit,
                         relative_to_max_pct=100*delta/max(abs(x),abs(y)) if max(abs(x),abs(y)) else 0.,
                         accepted=delta<=limit))
    return rows


def _extract(run):
    # Deliberately narrow archive format: a single station and case per file.
    if len(run['cases']) != 1 or len(run['cases'][0]['cuts']) != 1:
        raise ValueError('Esperado um único caso e corte por ficheiro.')
    case = run['cases'][0]; cut = case['cuts'][0]; trace = cut['local_trace']; mesh = run['mesh']
    if (cut['status'] != 'EQUILÍBRIO COMPLEMENTAR — POR VERIFICAR'
        or trace['status'] != 'TRAÇO CONSISTENTE — POR VERIFICAR'
        or trace['width_complete'] is not True or tuple(trace['components']) != COMPONENTS):
        raise ValueError('Corte sem cobertura física ou equilíbrio documentado.')
    plate = mesh['physical_plates'][cut['physical_element']]
    identity = tuple(run[k] for k in ('version','scenario','input_sha256')) + (run.get('refinement_depth_m',0.),
        case['case'],case['kind'],case['contact'],mesh['contact_policy'],cut['member'],cut['id'],cut['physical_element'],trace['side'])
    geometry = (*_vector(cut['origin_global'],2),*_vector(cut['normal_global'],2),
                *_vector([cut['length_m'],trace['width_requested_m'],trace['width_intersected_m'],trace['interface_length_m'],plate['area_m2']],5))
    if not isclose(trace['width_requested_m'],trace['width_intersected_m'],rel_tol=0,abs_tol=1e-8) or min(geometry[4:])<=0:
        raise ValueError('Geometria de corte inconsistente.')
    depth = run.get('refinement_depth_m',0.); div = run['trace_divisions']; edge = trace['max_local_edge_m']; count=plate['elements']
    if (type(div) is not int or div<=0 or type(count) is not int or count<=0
        or not isinstance(depth,(int,float)) or not isfinite(depth) or depth<0
        or not isinstance(edge,(int,float)) or not isfinite(edge) or edge<=0
        or not isinstance(plate['fingerprint'],str) or not plate['fingerprint']):
        raise ValueError('Identificação/refinamento físico inválido.')
    return dict(identity=identity,geometry=geometry,divisions=div,edge_m=edge,elements=count,
                fingerprint=plate['fingerprint'],status=run['status'],
                primary=_vector(trace['local_6d'],6),dual=_vector(trace['dual_local_6d'],6),
                full=_vector(trace['full_6d'],6))


def compare_series(runs):
    """Compare a homogeneous series, reject incomplete or repeated refinements."""
    data = sorted((_extract(r) for r in runs),key=lambda d:d['divisions'])
    if len(data)<3:
        raise ValueError('São necessárias pelo menos três malhas para duas transições.')
    base=data[0]
    if any(d['identity']!=base['identity'] or not _same(d['geometry'],base['geometry']) for d in data):
        raise ValueError('Cenário, caso, contacto, estação ou geometria alterados.')
    if len({d['fingerprint'] for d in data})!=len(data):
        raise ValueError('Malha física repetida.')
    recon=[dict(divisions=d['divisions'],components=compare_components(d['primary'],d['dual'])) for d in data]
    transitions=[]
    for a,b in zip(data,data[1:]):
        if b['divisions']<=a['divisions'] or b['edge_m']>=a['edge_m'] or b['elements']<=a['elements']:
            raise ValueError('Refinamento físico crescente não demonstrado.')
        groups={k:compare_components(a[k],b[k]) for k in ('primary','dual','full')}
        local_ok=all(r['accepted'] for k in ('primary','dual') for r in groups[k])
        full_ok=all(r['accepted'] for r in groups['full'])
        transitions.append(dict(coarse=a['divisions'],fine=b['divisions'],groups=groups,local_accepted=local_ok,full_accepted=full_ok))
    # Agreement of the two reconstructions is necessary but does not bound error.
    stable=(all(t['local_accepted'] and t['full_accepted'] for t in transitions[-2:])
            and all(r['accepted'] for d in recon[-3:] for r in d['components']))
    return dict(identity=base['identity'],geometry=base['geometry'],runs=data,
                reconstruction=recon,transitions=transitions,two_transitions_stable=stable,
                mesh_recommended=False,scope='Comparação local de arquivo; não demonstra cobertura de casos governantes, invariância integral das ações/contacto ou resistência EC2/EC7.')
