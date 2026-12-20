"""One interpretation of beam coverage for JSON, PDF, HTML and Excel."""


def assessment(beam):
    if not beam:
        return 'not_requested'
    if not beam.get('least_area_nm'):
        return 'no_layout'
    if 'constraints' not in beam:
        return 'manual_nm'
    if beam.get('search') and not beam['search']['selected']:
        return 'search_failed'
    service=beam.get('service',{}).get('status')
    cage=beam.get('cage_vt',{})
    biax=beam.get('biaxial',{}).get('status')
    if service=='limit_exceeded' or cage.get('issues') or biax=='not_demonstrated':
        return 'rejected'
    if service!='screening_only' or not cage.get('links'):
        return 'incomplete'
    if 'biaxial_divisions' not in beam['constraints']:
        return 'uniaxial_only'
    return 'sampled' if biax=='sampled_equilibrium' else 'incomplete'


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
        if state=='search_failed':
            notes.append('Limite de tentativas atingido' if search['status']=='limit_reached' else 'Catálogo esgotado')
            notes.append('Valores da primeira disposição apenas para diagnóstico')
        if state=='manual_nm':
            notes.append('Candidato N–My: '+str(b['least_area_nm']))
        if b.get('status')=='no_feasible_layout':
            notes.append('Geometria ou limites de área incompatíveis com o catálogo')
        notes.extend(cage.get('issues',[]))
        for check in (service,biax):
            if check.get('reason'):notes.append(check['reason'])
        if selected:notes.append('Confirmar pormenorização e amarrações')
        rows.append([name,LABELS[state],selected,
            'Disposição encontrada' if cage.get('links') else 'Sem solução' if cage.get('issues') else 'Por avaliar',
            {'screening_only':'Dentro dos limites','limit_exceeded':'Limite excedido'}.get(service.get('status'),'Por avaliar'),
            {'sampled_equilibrium':f"Equilíbrio em {biax.get('checked',0)} estados",
             'not_demonstrated':'Não demonstrado'}.get(biax.get('status'),'Por avaliar' if biax else 'Inativa'),
            ' / '.join(notes)])
    return rows
