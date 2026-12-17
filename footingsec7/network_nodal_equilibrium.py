"""Independent nodal 6-DOF equilibrium audit of ShellMITC4/beam/soil networks.

This is a check of the assembled *discrete* finite-element equations, NOT
an equilibrated continuum stress reconstruction or a design sectional force.
At restrained DOFs reaction forces are expected. For a coincident equalDOF
pair the unknown constraint forces cancel only after summing the two nodes.
The audit therefore tests independent, unrestrained equation rows and does
not try to infer unsupported MPC force components.
"""
from __future__ import annotations

from math import isfinite, hypot
from .foundation_network import NetworkError


def _six(raw, *, label):
    try:
        values = tuple(float(v) for v in raw)
    except (TypeError, ValueError) as exc:
        raise NetworkError(f'Equilíbrio nodal: valores inválidos em {label}.') from exc
    if len(values) != 6 or not all(isfinite(v) for v in values):
        raise NetworkError(f'Equilíbrio nodal: esperadas seis componentes finitas em {label}.')
    return values


def audit_nodal_equilibrium(ops, nodes, quads, beams, rib_tags, rib_segments,
                            contact_points, nodal_loads, *, external_beam_nodes,
                            restraint_dofs=None, interface_ties=(),
                            relative_tolerance=1e-7, absolute_tolerance=1e-6, diagnostic_connectors=()):
    """Compare global element nodal forces with loads+soil, for every free DOF.

    ``restraint_dofs`` maps structural node id to six constrained DOF flags.
    All six rows of a coincident 6DOF equalDOF group are summed; a group
    containing a restrained row excludes that row from the free-row test.
    Non-coincident ties or unsupported, undocumented restraints fail closed.
    This function intentionally does not recast the 6DOF residual as EC2 VEd.
    """
    if not (isfinite(relative_tolerance) and relative_tolerance > 0 and
            isfinite(absolute_tolerance) and absolute_tolerance > 0):
        raise NetworkError('Equilíbrio nodal: tolerâncias inválidas.')
    xy = {n.tag: (float(n.x), float(n.y)) for n in nodes}
    if len(xy) != len(nodes) or not xy or any(not all(isfinite(q) for q in v) for v in xy.values()):
        raise NetworkError('Equilíbrio nodal: nós duplicados ou coordenadas inválidas.')
    soil_nodes=set(xy)
    for g in diagnostic_connectors:
        master=g['master'];ret=g['retained']
        if master in xy or len(ret)!=3 or len(set(ret))!=3 or not set(ret)<=soil_nodes:raise NetworkError('Ligação interpolada com identidade inválida.')
        actual=ops.nodeCoord(master)
        if len(actual)!=3 or max(abs(actual[i]-g['anchor'][i]) for i in (0,1))>1e-8 or abs(actual[2])>1e-8:raise NetworkError('Âncora interpolada não coincide com o plano.')
        xy[master]=tuple(actual[:2])
    internal = {tag: [0.] * 6 for tag in xy}

    def add(tag, values):
        if tag not in internal:
            raise NetworkError(f'Equilíbrio nodal: elemento ligado a nó desconhecido {tag}.')
        for k, value in enumerate(values):
            internal[tag][k] += value

    def response(tag, name, expected):
        raw = ops.eleResponse(tag, name)
        if raw is None or len(raw) != expected:
            raise NetworkError(f'Equilíbrio nodal: {tag} sem {expected} componentes {name}.')
        return _six(raw[:6], label=f'{tag}:{name}') if expected == 6 else tuple(
            item for j in range(expected // 6)
            for item in _six(raw[6*j:6*(j+1)], label=f'{tag}:{name}:{j}'))

    for k, (_, *tags) in enumerate(quads):
        if len(tags) not in (3,4):raise NetworkError('Equilíbrio nodal: topologia de casca desconhecida.')
        force = response(400000+k, 'forces', 6*len(tags))
        for j, tag in enumerate(tags):
            add(tag, force[j*6:j*6+6])
    for index, beam in enumerate(beams):
        tags = rib_tags.get(index)
        if tags is None:
            if index not in external_beam_nodes:
                raise NetworkError('Equilíbrio nodal: extremidades da viga ausentes.')
            tags = [500000+index]
            ends = [external_beam_nodes[index]]
        else:
            ends = rib_segments.get(index, ()) if tags else ()
        if len(tags) != len(ends):
            raise NetworkError('Equilíbrio nodal: segmentos da nervura incompletos.')
        for tag, (a, b) in zip(tags, ends):
            force = response(tag, 'globalForce', 12)
            add(a, force[:6]);add(b, force[6:])

    for g in diagnostic_connectors:
        tag=g['element'];ns=[g['master'],*g['retained']]
        if list(ops.eleNodes(tag))!=ns:raise NetworkError('Conectividade da ligação interpolada inválida.')
        f=_six(ops.eleForce(tag)[:6],label=f'ligação:{tag}:master')
        raw=ops.eleForce(tag)
        if len(raw)!=24:raise NetworkError('Ligação interpolada sem 24 forças nodais.')
        for j,t in enumerate(ns):add(t,_six(raw[6*j:6*j+6],label=f'ligação:{tag}:{j}'))
    soil = {}
    for row in contact_points:
        tag = row['node']
        if tag in soil or tag not in soil_nodes:
            raise NetworkError('Equilíbrio nodal: contacto duplicado ou nó desconhecido.')
        soil[tag] = _six((row['soil_Rx_kN'], row['soil_Ry_kN'],
                          row['soil_R_kN'], 0., 0., 0.), label=f'solo:{tag}')
    if set(soil) != soil_nodes:
        raise NetworkError('Equilíbrio nodal: reacções de contacto incompletas.')
    for tag in set(xy)-soil_nodes:soil[tag]=(0.,)*6
    for tag, force in nodal_loads.items():
        if tag not in xy:
            raise NetworkError('Equilíbrio nodal: carga em nó desconhecido.')
        _six(force, label=f'carga:{tag}')

    fixed = {}
    for tag, mask in (restraint_dofs or {}).items():
        if tag not in xy or len(mask) != 6 or any(type(v) is not bool for v in mask):
            raise NetworkError('Equilíbrio nodal: restrições não especificadas corretamente.')
        fixed[tag] = tuple(mask)

    parent = {tag: tag for tag in xy}
    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    for tie in interface_ties:
        if len(tie) < 2:
            raise NetworkError('Equilíbrio nodal: MPC sem os dois nós.')
        a, b = tie[:2]
        if a not in xy or b not in xy or a == b or hypot(xy[a][0]-xy[b][0],xy[a][1]-xy[b][1]) > 1e-7:
            raise NetworkError('Equilíbrio nodal: MPC não coincidente; forças não recuperáveis desta forma.')
        parent[find(b)] = find(a)

    groups = {}
    for tag in xy:
        groups.setdefault(find(tag), []).append(tag)
    rows = []
    max_force = max_moment = max_ratio = 0.
    total_tested = 0
    residual_vectors = {}
    total_scale = sum(sum(abs(x) for x in soil[t]+_six(nodal_loads.get(t,(0.,)*6), label=f'carga:{t}'))
                      for t in xy)
    tolerance = max(absolute_tolerance, relative_tolerance*max(1., total_scale))
    for tags in groups.values():
        # All tied nodes are coincident; no moment-arm correction is required.
        residual = [sum(internal[t][k] - soil[t][k] - nodal_loads.get(t,(0.,)*6)[k]
                        for t in tags) for k in range(6)]
        mask = [any(fixed.get(t,(False,)*6)[k] for t in tags) for k in range(6)]
        tested = [k for k in range(6) if not mask[k]]
        for k in tested:
            max_ratio = max(max_ratio, abs(residual[k]) / tolerance)
            if k < 3: max_force = max(max_force, abs(residual[k]))
            else: max_moment = max(max_moment, abs(residual[k]))
        total_tested += len(tested)
        residual_vectors[str(min(tags))] = dict(nodes=sorted(tags),residual_6d=residual,
                                                 constrained_dofs=[k+1 for k in range(6) if mask[k]])
        if any(abs(residual[k]) > tolerance for k in tested):
            rows.append(dict(nodes=sorted(tags),residual_6d=residual,
                             failed_dofs=[k+1 for k in tested if abs(residual[k]) > tolerance]))
    return dict(status=('EQUILIBRIO_NODAL_LIVRE_CONFORME' if not rows and total_tested else
                        'NAO_CONFORME_EQUILIBRIO_NODAL'),
                free_equations_checked=total_tested,
                tied_groups=sum(len(tags)>1 for tags in groups.values()),
                diagnostic_connector_count=len(diagnostic_connectors),
                constrained_equations_excluded=sum(6-len([k for k in range(6) if not any(
                    fixed.get(t,(False,)*6)[k] for t in tags)]) for tags in groups.values()),
                max_free_force_residual_kN=max_force,
                max_free_moment_residual_kNm=max_moment,
                tolerance=tolerance,
                max_tolerance_ratio=max_ratio,
                failing_groups=rows[:20],
                interpretation='Fecho das equações nodais do MEF, não recuperação de fluxo em corte nem EC2.',
                # Keep a small number of per-node diagnostics, not megabytes per run.
                largest_absolute_residual_groups=sorted(residual_vectors.values(),
                    key=lambda r:max(abs(x) for x in r['residual_6d']), reverse=True)[:8])
