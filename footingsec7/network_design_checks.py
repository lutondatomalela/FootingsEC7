"""Conservative comparisons for proposed reinforcement, not final STR approval.
Use concomitant actions and explicit candidate geometry. No inferred anchorage,
no replacement of physical section/region-D checks by shell peaks.
"""
from math import hypot, isfinite, pi, sqrt, cos, sin, radians
from .foundation import concrete_properties, shear_resistance_vrdc
from .network_geo_checks import _comparison, _pending

REF='NP EN 1992-1-1:2010 §§6.2.2, 6.2.3, 6.3.2, 9.2.3'


def beam_shear_torsion_bounds(actions, b, h, d, cover, stirrup, bar, mat, cot=2.):
    """EC2 §6.3.2(4), 6.29 for the Vz/T plane, same end and case.
    b,h,d,cover,stirrup,bar in mm; forces in kN, moments in kNm.
    Only concrete strut resistance and indicative reinforcement demands.
    Axial and biaxial effects are not covered. No credit for axial compression.
    """
    if len(actions)!=6 or not all(isfinite(float(v)) for v in actions):
        raise ValueError('Seis esforços concomitantes finitos obrigatórios.')
    if not all(isfinite(x) and x>0 for x in (b,h,d,cover,stirrup,bar,cot)) or not 1<=cot<=2.5 or d>=h:
        raise ValueError('Geometria EC2 da viga fora do domínio.')
    cp=concrete_properties(mat); fcd,fyd=cp['fcd'],cp['fyd'];nu=.6*(1-mat.fck/250)
    z=.9*d; area=b*h; per=2*(b+h)
    tef=max(area/per,2*(cover+stirrup+bar/2))
    if min(b,h)<=2*tef:raise ValueError('Contorno resistente à torção sem núcleo admissível.')
    ak=(b-tef)*(h-tef);uk=2*(b+h-2*tef)
    vrd=b*z*nu*fcd/(cot+1/cot)/1000
    trd=2*nu*fcd*ak*tef/(cot+1/cot)/1e6
    if min(vrd,trd,fyd)<=0:raise ValueError('Resistência inválida.')
    N,Vy,Vz,T,My,Mz=map(abs,actions)
    vratio=Vz/vrd;tratio=T/trd
    # Do not silently interpret these as proof of combined axial/biaxial resistance.
    asw=max(.08*sqrt(mat.fck)/mat.fyk*b,Vz*1000/(z*fyd*cot))+T*1e6/(ak*fyd*cot)
    asl=T*1e6*uk*cot/(2*ak*fyd)
    return dict(VRdmax_kN=vrd,TRdmax_kNm=trd,interaction=vratio+tratio,
        Asw_s_required_mm2_mm=asw,Asl_torsion_required_mm2=asl,
        VEd_kN=Vz,TEd_kNm=T,N_abs_kN=N,Vy_abs_kN=Vy,Mz_abs_kNm=Mz,
        tef_mm=tef,Ak_mm2=ak,cot_theta=cot)


def beam_biaxial_shear_torsion_screen(actions,b,h,d,cover,stirrup,bar,mat,cot=2.):
    """Conservative simultaneous concrete-strut and closed-loop demand screen.
    Horizontal and vertical legs checked separately; no axial compression
    credit or longitudinal torsion steel credit. Linear sum of the two
    shear ratios and torsion ratio is an internal conservative screen, NOT
    an EC2 expression for general spatial stress fields.
    """
    v=beam_shear_torsion_bounds(actions,b,h,d,cover,stirrup,bar,mat,cot)
    cp=concrete_properties(mat);dy=b-cover-stirrup-bar/2;zy=.9*dy
    if not 0<dy<b:raise ValueError('Altura útil transversal inválida.')
    vrdy=h*zy*.6*(1-mat.fck/250)*cp['fcd']/(cot+1/cot)/1000
    if vrdy<=0:raise ValueError('Resistência transversal inválida.')
    vy=abs(actions[1]);torsion=abs(actions[3])*1e6/(v['Ak_mm2']*cp['fyd']*cot)
    demand_y=max(.08*sqrt(mat.fck)/mat.fyk*h,vy*1000/(zy*cp['fyd']*cot))+torsion
    v.update(VRdmax_y_kN=vrdy,Vy_ratio=vy/vrdy,interaction_biaxial_screen=v['interaction']+vy/vrdy,
        Asw_s_required_y_mm2_mm=demand_y,Asw_s_required_closed_loop_mm2_mm=max(demand_y,v['Asw_s_required_mm2_mm']),
        scope_biaxial='Triagem conservadora interna: Vy/VRdmax,y + Vz/VRdmax,z + T/TRdmax; dois ramos em cada direção. Interação de tensões, N–M, aço longitudinal de torção e regiões D por verificar.')
    return v


def candidate_checks(result, config, project):
    """Attach comparisons to accepted cases. Failures concern the candidate,
    not impossibility of the geometry. Missing evidence remains pending."""
    from .calculation_progress import report
    from .beam_span_actions import beam_action_points
    candidates={}
    for r in result.design_screen:
        if r.get('section','').startswith(('x —','y —')) and r.get('As_provided') and r.get('d_mm'):
            candidates[(r['element'],r['section'][0])]=r
    beam_candidates={r['element']:r for r in result.design_screen if r.get('section','').startswith('Viga')}
    beams={b.get('name') or f'{b["start"]}_{b["end"]}':b for b in config.get('beams',[])}
    angles={p['name']:radians(p.get('angle_deg',0.)) for p in config.get('members',[])}
    from .plate_field_coverage import REASONS
    pending_fields={(r['case'],r['kind']):r['plates'] for r in result.mesh_audit.get('plate_field_coverage',{}).get('pending_by_case',[])}
    individual=result.mesh_audit.get('individual_design')
    if individual:
        from .network_individual_design import plate_candidates
        faces=plate_candidates(result);case_stats={}
        for r in individual.get('case_stats',[]):case_stats.setdefault((r['case'],r['kind']),[]).append(r)
    for index,c in enumerate(result.cases):
        report('Verificações EC2',index,len(result.cases),c.case)
        if c.status!='VERIFICAR' or c.kind!='ELU':continue
        out=[]; peaks={}
        pending=pending_fields.get((c.case,c.kind),{})
        for n,code in pending.items():
            for k in ('x','y'):out.append(_pending(n,'Corte da placa '+k,REF,REASONS[code]))
        # Per-metre shear screen: compare mean shell resultants in local axes;
        # not a critical-section design and not proof of longitudinal anchorage.
        for e in ([] if individual else c.plate_elements):
            n=e['pad']
            if n in pending:continue
            a=angles.get(n,0.);u,v=cos(a),sin(a)
            if 'Vx_kN_m' not in e or 'Vy_kN_m' not in e:continue
            qx,qy=e['Vx_kN_m'],e['Vy_kN_m']
            for k,q in [('x',qx*u+qy*v),('y',-qx*v+qy*u)]:
                key=(n,k)
                if key not in peaks or abs(q)>peaks[key][0]:peaks[key]=(abs(q),e['element'])
        for (n,k),(q,tag) in peaks.items():
            r=candidates.get((n,k))
            if r is None:
                out.append(_pending(n,'Corte da placa '+k,REF,'Armadura candidata indisponível.'));continue
            try:
                limit,*_=shear_resistance_vrdc(r['As_provided'],r['d_mm'],project.materials)
                row=_comparison(n,'Corte da placa '+k,q,limit,'kN/m',REF,
                    f'Média de Gauss, elemento {tag}; As candidata, sem ancoragem ou secção crítica validada. Excedência indicativa, não rotura demonstrada.')
                row['status']='CANDIDATO DESFAVORÁVEL' if row['status']=='NÃO OK' else row['status'];out.append(row)
            except (ValueError,ArithmeticError) as exc:out.append(_pending(n,'Corte da placa '+k,REF,str(exc)))
        if individual:
            stats={(r['element'],r['face']):r for r in case_stats.get((c.case,c.kind),[])}
            for m in config.get('members',[]):
                n=m['name']
                for face in ('x_inf','x_sup','y_inf','y_sup'):
                    st=stats.get((n,face));r=faces.get((n,face));title='Corte RAW da placa — '+face
                    if not st or not r:
                        out.append(_pending(n,title,REF,'Campo/candidato físico da face indisponível.'));continue
                    try:
                        limit,*_=shear_resistance_vrdc(r['As_provided'],r['d_mm'],project.materials)
                        row=_comparison(n,title,st['shear_raw'],limit,'kN/m',REF,f"Gauss RAW {st['shear_tag']}; base da face, sem crédito de reforço local não ancorado. Comparação indicativa, não secção crítica.")
                        row['status']='CANDIDATO DESFAVORÁVEL' if row['status']=='NÃO OK' else row['status'];out.append(row)
                    except (ValueError,ArithmeticError) as exc:out.append(_pending(n,title,REF,str(exc)))
        for action in c.beam_actions:
            n=action.get('name');b=beams.get(n);r=beam_candidates.get(n)
            if action.get('internal_rib'):
                out.append(_pending(n or '?','Corte/torção da nervura',REF,'Esforços incrementais; exige secção composta.'));continue
            if not b or not r or not r.get('beam_bar_diameter_mm'):
                out.append(_pending(n or '?','Corte/torção da viga',REF,'Sem candidato longitudinal definido.'));continue
            # Preserve comparisons for adverse common candidates; a separated
            # fallback is not a single geometry for simultaneous checks.
            if r.get('candidate_search_state') in ('SEM_CANDIDATO_COMUM','ERRO_PESQUISA','SEM_RESPOSTA','INAPLICAVEL'):
                out.append(_pending(n,'Corte/torção da viga',REF,'Sem candidato conjunto; dados separados de flexão/corte são apenas diagnósticos.'))
                continue
            # Legacy response without recovered span stations: missing or
            # truncated ends are explicit pending evidence, never silently
            # omitted from the section comparisons.
            points=beam_action_points(action) if action.get('span_sections') else [(action.get('end_'+end),end) for end in ('A','B')]
            for values,end in points:
                if values is None or not hasattr(values,'__len__') or len(values)!=6:
                    out.append(_pending(n,'Corte/torção da viga '+end,REF,'Extremo sem seis componentes concomitantes.'))
                    continue
                try:
                    v=beam_biaxial_shear_torsion_screen(values,b['b']*1000,b['h']*1000,r['d_mm'],project.geometry.c_nom*1000,r.get('beam_stirrup_diameter_mm',16.),r['beam_bar_diameter_mm'],project.materials)
                    row=_comparison(n,'Triagem Vy–Vz–T, secção '+end,v['interaction_biaxial_screen'],1.,'—',REF,
                        'Triagem interna conservadora das duas direções de corte e torção; EC2 (6.29) na direção Vz. N–M, ancoragens e regiões D por verificar.')
                    row['status']='CANDIDATO DESFAVORÁVEL' if row['status']=='NÃO OK' else row['status'];row.update(v);out.append(row)
                    if r.get('Asw_s_provided_mm2_mm') is not None:
                        st=_comparison(n,'Estribos fechados Vy–Vz–T, secção '+end,v['Asw_s_required_closed_loop_mm2_mm'],r['Asw_s_provided_mm2_mm'],'mm²/mm',REF,'Dois ramos por direção; torção e corte concomitantes. Comparação de área; pormenor de estribos e armadura longitudinal por verificar.')
                        st['status']='CANDIDATO DESFAVORÁVEL' if st['status']=='NÃO OK' else st['status'];out.append(st)
                except (ValueError,KeyError,ArithmeticError) as exc:out.append(_pending(n,'Corte/torção da viga '+end,REF,str(exc)))
        c.horizontal_audit['ec2_candidate_checks']=out
