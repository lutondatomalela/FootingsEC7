"""Nominal four-face screening in the normal network postprocessor.
No adoption; old symmetric plate consumers must not silently use these rows.
"""
from collections import defaultdict, Counter
from .individual_plate_design import IndividualEnvelope, design_nominal, FACES
from .individual_beam_design import select_and_audit_beam
from .beam_span_actions import beam_action_points
from .calculation_progress import report, checkpoint


def face_candidate(row):
    """Explicit adapter: one physical base family, not the local reinforcement."""
    v=row.get('base_candidate')
    if not v or not row.get('candidate_cage_compatible') or not row.get('complete'):return None
    return {**row,'As_provided':v['As_mm2_m'],'d_mm':v['d_mm'],'bar_diameter_mm':v['diameter_mm'],'bar_spacing_mm':v['spacing_mm']}


def plate_candidates(result):
    return {(r['element'],r['face']):v for r in result.design_screen if r.get('face') in FACES and (v:=face_candidate(r)) is not None}


def design_screen_individual(result,config,entries,project,expected):
    expected=sorted(map(tuple,expected));manifest=result.mesh_audit.get('physical_plates')
    result.mesh_audit['individual_design']={'scope':'Triagem por elemento, quatro faces; P99 diagnóstico em suporte físico fixo e base RAW integral; nenhuma armadura adotada.'}
    audit=result.mesh_audit['individual_design'];rows=[];cases=defaultdict(list)
    for c in result.cases:cases[c.case,c.kind].append(c)
    # Failed or absent variants count as absent field; extra/duplicate responses block all screening.
    if set(cases)-set(expected) or any(len(v)!=1 for v in cases.values()):
        audit['error']='Inventário de variantes inválido.';return []
    if manifest:
        try:
            env=IndividualEnvelope(config['members'],result.union_audit,manifest,expected)
            for i,(case,kind) in enumerate(expected):
                checkpoint();report('Solicitações individuais de placa',i,len(expected),case)
                cs=cases.get((case,kind),[]);c=cs[0] if cs and cs[0].status=='VERIFICAR' else None
                ad=c.horizontal_audit.get('adaptive_shell_fields',[]) if c else []
                if isinstance(ad,dict):ad=[e for group in ad.values() for e in group]
                env.add(case,kind,c.plate_elements if c else [],ad)
            rows=design_nominal(env,entries,project)
            from .individual_zone_context import classify_zones
            try:classify_zones(rows,config,entries,project)
            except (ValueError,TypeError,KeyError,AttributeError,ArithmeticError) as exc:audit['zone_context_error']=str(exc)
            audit.update(zone_coverage=env.coverage_rows(),field_errors=env.errors,case_stats=env.stats,common_case_stats=env.common_stats)
            if env.common_member_stats or any(z['common'] for z in env.coverage_rows()):
                from .individual_common_design import audit_common_cages
                try:audit['common_cage_audit']=audit_common_cages(env.common_member_stats,env.coverage_rows(),rows,config['members'],project,expected)
                except (ValueError,TypeError,KeyError,ArithmeticError) as exc:audit['common_cage_error']=str(exc)
            from .individual_peak_nm import audit_nominal_peaks
            try:audit['nominal_peak_nm_audit']=audit_nominal_peaks(env.stats,env.coverage_rows(),rows,config['members'],project,expected)
            except (ValueError,TypeError,KeyError,ArithmeticError) as exc:audit['nominal_peak_nm_error']=str(exc)
            from .individual_field_nm import audit_cases
            try:audit['field_nm_els_audit']=audit_cases(env,cases,rows,project)
            except (ValueError,TypeError,KeyError,ArithmeticError) as exc:audit['field_nm_els_error']=str(exc)
        except (ValueError,TypeError,KeyError,ArithmeticError) as exc:audit['error']=str(exc)
    else:audit['error']='Manifesto físico indisponível.'
    if not rows:
        rows=[dict(element=m['name'],section=f,face=f,status='POR VERIFICAR',complete=False,candidate_search_state='SEM_RESPOSTA',reason=audit.get('error','Campo indisponível.'),design_eligible=False,local_zones=[]) for m in config.get('members',[]) for f in FACES]
    for r in rows:
        base=r.get('base_candidate');d=r.get('demands',{}).get('ELU')
        if base:
            r.update(bars=f"Ø{base['diameter_mm']:g}//{base['spacing_mm']:g} mm (base)",MEd=d['base']['base'] if d else None,MEd_case=d['base']['case'] if d else None,wk_mm=base.get('wk_mm'),screen_utilization=base.get('screen_utilization'))
    def pending_beam(n,reason):
        for (case,kind),cs in cases.items():
            if kind=='ELU' and cs[0].status=='VERIFICAR':cs[0].horizontal_audit.setdefault('beam_interaction_reserve',[]).append(dict(element=n,status='POR VERIFICAR',reason=reason,design_eligible=False))
    expected_set=set(expected);beam_data=defaultdict(list);case_lookup={}
    for c in result.cases:
        if c.status!='VERIFICAR':continue
        case_lookup[c.case,c.kind]=c;counts=Counter(b.get('name') for b in c.beam_actions)
        for b in c.beam_actions:
            if counts[b.get('name')]!=1 or b.get('internal_rib') or not b.get('span_sections'):continue
            pts=beam_action_points(b)
            if pts:beam_data[b['name']].append((c.case,c.kind,pts))
    for i,b in enumerate(config.get('beams',[])):
        n=b['name'];report('Pesquisa individual das vigas',i,len(config['beams']),n);checkpoint();rs=beam_data[n]
        if {(case,kind) for case,kind,_ in rs}!=expected_set or not any(k=='ELU' for _,k,_ in rs):
            rows.append(dict(element=n,section='Viga — quatro faces',status='POR VERIFICAR',candidate_search_state='SEM_RESPOSTA',design_eligible=False,complete=False,reason='Cobertura ou secção física da viga incompleta.'));pending_beam(n,'Cobertura física incompleta.');continue
        group=lambda kinds:[(a,case,sec) for case,kind,pts in rs if kind in kinds for a,sec in pts]
        try:
            candidate,checks=select_and_audit_beam(b,group(('ELU',)),group(('ELS_QP',)),group(('ELS_C','ELS_F','ELS_QP')),project.geometry,project.materials)
        except (ValueError,TypeError,KeyError,ArithmeticError) as exc:
            candidate=dict(element=n,section='Viga — quatro faces',status='POR VERIFICAR',candidate_search_state='ERRO_PESQUISA',complete=False,design_eligible=False,reason=str(exc));checks=[]
        rows.append(candidate)
        if not checks:pending_beam(n,candidate.get('reason','Sem disposição candidata.'))
        for r in checks:case_lookup[r['case'],'ELU'].horizontal_audit.setdefault('beam_interaction_reserve',[]).append({'element':n,**r})
    from .individual_detailing import audit_detailing
    try:
        audit['detailing']=audit_detailing(rows,config,entries,project)
        from .individual_detailing import audit_beam_anchors
        checks=defaultdict(list);geometries=defaultdict(set)
        for c in result.cases:
            if c.kind!='ELU' or c.status!='VERIFICAR':continue
            for b in c.beam_actions:
                if not b.get('internal_rib') and b.get('global_A') is not None and b.get('global_B') is not None:geometries[b['name']].add((tuple(b['global_A']),tuple(b['global_B'])))
            for v in c.horizontal_audit.get('beam_interaction_reserve',[]):checks[v['element']].append(v)
        geo={n:dict(zip(('A','B'),next(iter(v)))) for n,v in geometries.items() if len(v)==1}
        audit['detailing']['beam_anchors']=audit_beam_anchors(audit['detailing'],rows,config,entries,project,checks,[c for c,k in expected if k=='ELU'],geo)
    except (ValueError,TypeError,KeyError,AttributeError,ArithmeticError) as exc:audit['detailing_error']=str(exc)
    audit['beam_interaction_inline']=True
    return rows
