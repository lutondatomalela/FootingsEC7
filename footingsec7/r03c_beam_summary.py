"""One interpretation of beam coverage for JSON, PDF, HTML and Excel."""


from math import isclose, isfinite

_CRITERIA = {
    'sigma_c_C': ('Betão CAR', 'MPa'),
    'sigma_c_QP': ('Betão QP', 'MPa'),
    'sigma_s_C': ('Aço CAR', 'MPa'),
    'wk_QP': ('Fendas QP', 'mm'),
}


def _number(x):
    return type(x) in (float, int) and isfinite(x)


def service_summary(service):
    """Check both faces. Preserve known exceedances even with partial data."""
    checks = service.get('checks') or {}
    complete = True
    worst = None
    for face in ('top', 'bottom'):
        for key in _CRITERIA:
            item = checks.get(face+'_'+key) or {}
            value, limit = item.get('value'), item.get('limit')
            if not (_number(value) and value >= 0 and _number(limit) and limit > 0
                    and item.get('face') == face and item.get('check') == key):
                complete = False
                continue
            trace = item.get('trace') or {}
            expected = 'ELS_QP' if key.endswith('_QP') else 'ELS_C'
            if (trace.get('kind') != expected or not _number(trace.get('x_m'))
                    or not trace.get('mesh') or trace.get('case') in (None,'')):
                complete = False
            ratio = value/limit
            if not _number(item.get('ratio')) or not isclose(item['ratio'], ratio, rel_tol=1e-8):
                complete = False
            if worst is None or ratio > worst['ratio']:
                worst = dict(item, ratio=ratio)
    status = service.get('status')
    if status == 'limit_exceeded' or (worst and worst['ratio'] > 1):
        status = 'limit_exceeded'
    elif status != 'screening_only' or not complete:
        status = 'not_assessed'
    return status, worst


def biaxial_ok(data):
    n = data.get('checked')
    return (data.get('status') == 'sampled_equilibrium' and type(n) is int and n > 0
            and n == data.get('stations') and data.get('unresolved') == 0)


def _detail(item):
    label, unit = _CRITERIA[item['check']]
    face = 'sup.' if item['face'] == 'top' else 'inf.'
    trace = item.get('trace') or {}
    parts = [f"{label} {face} {item['value']:.3f} de {item['limit']:.3f} {unit} ({item['ratio']:.1%})"]
    if trace.get('case') is not None:
        parts.append('comb. '+str(trace['case']))
    if _number(trace.get('x_m')):
        parts.append(f"x = {trace['x_m']:.3f} m")
    if trace.get('mesh'):
        parts.append('malha '+str(trace['mesh']))
    return ', '.join(parts)


def assessment(beam):
    if not beam:
        return 'not_requested'
    if not beam.get('least_area_nm'):
        return 'no_layout'
    if 'constraints' not in beam:
        return 'manual_nm'
    if beam.get('search') and not beam['search'].get('selected'):
        return 'search_failed'
    if beam.get('search') and (beam['search']['selected'] != beam['least_area_nm']
                               or beam['search'].get('status') != 'screening_only'):
        return 'incomplete'
    if beam.get('search'):
        matches=[a for a in beam['search'].get('attempts',[])
                 if a.get('label')==beam['least_area_nm']]
        if len(matches)!=1 or matches[0].get('failures')!=[] or matches[0].get('biaxial_skipped'):
            return 'incomplete'
    service,_=service_summary(beam.get('service',{}))
    cage=beam.get('cage_vt',{})
    biax=beam.get('biaxial',{}).get('status')
    if service=='limit_exceeded' or cage.get('issues') or biax=='not_demonstrated':
        return 'rejected'
    if (service!='screening_only' or not cage.get('links')
            or beam.get('status') != 'screening_only'
            or not beam.get('candidates',{}).get(beam['least_area_nm'],{}).get('within_nm')):
        return 'incomplete'
    if 'biaxial_divisions' not in beam['constraints']:
        return 'uniaxial_only'
    return 'sampled' if biaxial_ok(beam.get('biaxial',{})) else 'incomplete'


LABELS={
    'not_requested':'Sem triagem pedida',
    'no_layout':'Sem candidato N–My admissível',
    'manual_nm':'Só N–My manual',
    'search_failed':'Sem seleção conjunta',
    'rejected':'Critérios não satisfeitos',
    'incomplete':'Triagem incompleta',
    'uniaxial_only':'Triagem sem flexão desviada',
    'sampled':'Triagem satisfeita nas secções avaliadas',
}


def overview(summary):
    rows=[['Viga','Resultado preliminar','Disposição selecionada','Vy–Vz–T','ELS N–My','N–My–Mz','Observações']]
    for name in summary['beams']:
        b=summary.get('beam_nm',{}).get(name,{})
        state=assessment(b)
        search=b.get('search',{})
        cage=b.get('cage_vt',{})
        service=b.get('service',{})
        biax=b.get('biaxial',{})
        selected=b.get('least_area_nm') if state in ('sampled','uniaxial_only') else None
        notes=[]
        status,worst=service_summary(service)
        if b.get('status')=='no_passing_layout':
            notes.append('Nenhuma disposição passou a triagem N–My e as reservas exigidas')
            near=b.get('closest_rejected_nm') or {}
            if _number(near.get('moment_ratio')):
                notes.append(f"Menor utilização N–My rejeitada {near['moment_ratio']:.1%}")
        if state=='search_failed':
            notes.append({'limit_reached':'Limite de tentativas atingido',
                          'exhausted':'Catálogo esgotado'}.get(search.get('status'),'Pesquisa incompleta'))
            notes.append('Valores da primeira disposição apenas para diagnóstico')
        if state=='manual_nm':
            notes.append('Candidato N–My: '+str(b['least_area_nm']))
        if b.get('status')=='no_feasible_layout':
            notes.append('Geometria ou limites de área incompatíveis com o catálogo')
        notes.extend(cage.get('issues',[]))
        for check in (service,biax):
            if check.get('reason'):notes.append(check['reason'])
        if worst:
            notes.append(('ELS parcial ' if status=='not_assessed' else 'ELS ') + _detail(worst))
        if selected:notes.append('Confirmar pormenorização e amarrações')
        rows.append([name,LABELS[state],selected,
            'Disposição encontrada' if cage.get('links') and not cage.get('issues') else 'Sem solução' if cage.get('issues') else 'Por avaliar',
            {'screening_only':'Dentro dos limites','limit_exceeded':'Limite excedido'}.get(status,'Por avaliar'),
            {'sampled_equilibrium':f"Equilíbrio em {biax.get('checked',0)} estados" if biaxial_ok(biax) else "Cobertura incompleta",
             'not_demonstrated':'Não demonstrado'}.get(biax.get('status'),'Por avaliar' if biax else 'Inativa'),
            ' / '.join(notes)])
    return rows


def attempt_status(beam, trial):
    search=beam.get('search',{})
    if trial.get('label') and trial['label']==search.get('selected'):
        if assessment(beam) in ('sampled','uniaxial_only'):
            return 'Selecionada para triagem'
        return 'Seleção não confirmada'
    return {'limit_reached':'Limite de tentativas atingido',
            'exhausted':'Catálogo esgotado'}.get(search.get('status'),'Não selecionada')


def review(summary):
    return {name:dict(state=assessment(summary.get('beam_nm',{}).get(name)),
                      selected=selected,notes=row[-1],design_eligible=False)
            for name,_,selected,*row in overview(summary)[1:]}
