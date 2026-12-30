"""Bounded contact recovery with predeclared grid translations only."""
from dataclasses import replace
from math import isfinite


def solve_level(solve, options, rows, level, history, status=None):
    current = list(options)
    queues = []
    for option, row in zip(current, rows, strict=True):
        shifts = row.get('contact_retry_shifts', [])
        if not isinstance(shifts, list) or len(shifts) > 5:
            raise ValueError('Indique até cinco deslocamentos alternativos por grupo.')
        for pair in shifts:
            if (not isinstance(pair, list) or len(pair) != 2 or
                    not all(type(x) in (float, int) and isfinite(x)
                            and abs(x) < option.step / 2 for x in pair)):
                raise ValueError('Deslocamento inválido ou superior ao domínio permitido.')
        queues.append(iter(dict.fromkeys(tuple(p) for p in shifts
                                        if tuple(p) != option.grid_shift)))
    while True:
        try:
            result = solve(list(current))
        except RuntimeError as exc:
            message = str(exc)
            if not message.startswith('Component analysis failed at '):
                raise
            matches = [i for i, opt in enumerate(current)
                       if f': Contact did not converge. Grupo {", ".join(opt.names)}. ' in message]
            if len(matches) != 1:
                raise
            i, = matches
            shift = next(queues[i], None)
            if shift is None:
                if history:
                    raise RuntimeError(f'{message} Alternativas esgotadas. {history}') from exc
                raise
            old = current[i]
            history.append(dict(level=level, group=old.names, failed=old.grid_shift,
                                retry=shift, reason=message))
            current[i] = replace(old, grid_shift=shift)
            if status:
                status(f'{level} | {", ".join(old.names)} | contacto sem convergência | nova grelha {shift} m')
        else:
            return result


def diagnostics(data):
    """Report evidence and missing checks separately. No global pass flag."""
    rows = [['Elemento', 'Malha', 'Direção', 'Verificação', 'Estado', 'Utilização']]
    for name, region in data['regions'].items():
        meshes = region.get('governing_by_mesh') or {}
        if not meshes:
            rows.append([name, '', '', 'Armadura longitudinal', 'Sem seleção', None])
        for level, mesh in meshes.items():
            detail = mesh.get('detail') or {}
            for axis in ('X', 'Y'):
                shear = detail.get('shear', {}).get(axis, {})
                for key, label in [('strut', 'Escora'), ('reinforced' if shear.get('reinforced')
                                    else 'unreinforced', 'Corte')]:
                    value = (shear.get(key) or {}).get('value')
                    if value is None or not isfinite(value):
                        state = 'Sem secção B' if shear.get('status') == 'no_B_section' else 'Sem resultado'
                        value = None
                    else:
                        state = 'Limite excedido' if value > 1 else 'Dentro do limite no corte avaliado'
                    rows.append([name, level, axis, label, state, value])
    for name, beam in data['summary'].get('beam_nm', {}).items():
        search = beam.get('search') or {}
        state = {'limit_reached': 'Limite de tentativas atingido',
                 'exhausted': 'Catálogo esgotado sem seleção conjunta'}.get(search.get('status'))
        if not state:
            state = {'no_layout': 'Sem disposição no catálogo N–M',
                     'sampled': 'Triagem em secções amostradas',
                     'search_failed': 'Verificação conjunta não demonstrada'}.get(
                         beam.get('assessment'), 'Por confirmar')
        rows.append([name, '', '', 'Viga', state, None])
    return rows
