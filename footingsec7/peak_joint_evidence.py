"""Concomitant joint evidence for plate peak screens; never an EC2 approval.

The exterior port is a nominal elastic beam cut; its free-body budget includes
all soil, plate and incident beam actions. The axial/biaxial tension bound is
an optimistic relaxation, not the force in a particular STM tie. The straight
bond geometry is a separate necessary geometric check for the stated detail.
"""
from collections import defaultdict
from math import hypot, isfinite
from .joint_domain_budget import audit_joint_budget
from .joint_port_geometry import isolated_joint, screen_port
from .joint_entry_actions import recover_entry_action
from .joint_nominal_tension import nominal_actions, tension_lower_bound, relaxed_bar_equilibrium
from .section_biaxial import candidate_bars
from .joint_d_regions import straight_bond_screen
from .foundation import concrete_properties
from .data import LONGITUDINAL_BAR_DIAMETERS_MM

SCOPE = ('Amostra de casos ELU condicionantes dos picos, não envolvente integral. '
         'Torsor no corte nominal exterior, equilíbrio no plano médio MEF. '
         'Limite inferior de tração com compressão ilimitada; sem resistência de escoras/nós, '
         'corte/torção, compatibilidade, amarração coletiva ou qualificação EC2. '
         'Não altera ações, armaduras, malha nem estados resistentes.')


def screen_candidate_hooks(base,face,node_xy,direction,member,geometry,spec,mat,beam_cover_m,candidate,bars,side):
    """Conditional single-layer common-mandrel study, exact candidate axes.

    This is not a designed cage: the start face is a hypothesis, and paths
    of the two layers and of other incident beams are not collision checked.
    No result here is credited as a resistance or anchorage approval.
    """
    from .joint_hook_screen import screen_hooks
    phi=float(candidate['beam_bar_diameter_mm']);ds=float(candidate['beam_stirrup_diameter_mm'])
    ys=sorted({y for y,z,_ in bars if z==max(t[1] for t in bars)})
    if len(ys)<2:raise ValueError('Camada candidata sem dois eixos.')
    pitch=(ys[-1]-ys[0])/(len(ys)-1)
    if any(abs(y-(ys[0]+i*pitch))>1e-7 for i,y in enumerate(ys)):raise ValueError('Eixos da camada não equidistantes.')
    h=screen_hooks(base,face,node_xy,direction,width_mm=1000*float(spec['b']),height_mm=1000*float(spec['h']),cover_mm=1000*float(geometry['c_nom']),beam_cover_mm=1000*beam_cover_m,phi_mm=phi,mat=mat,spacing_mm=pitch,stirrup_mm=ds,other_phi_mm=phi,centered_group=True)
    actual=sorted(v['offset_mm'] for v in h['rows']);target=sorted((1 if side=='A' else -1)*y for y in ys)
    # The helper's transverse axis is opposite to the span-frame axis; the
    # candidate is symmetric in both cases. Verify coordinates, not counts.
    if len(actual)!=len(target) or any(abs(a-b)>1e-6 for a,b in zip(actual,target)):
        return dict(status='EIXOS DA HIPÓTESE INCOMPATÍVEIS — POR VERIFICAR',phi_mm=phi,expected_axes=len(target),sampled_axes=len(actual),adopted=False)
    g=h['group'];z_expected=1000*float(member['h'])/2-max(t[1] for t in bars);z_aligned=abs(z_expected-h['z_start_mm'])<=1e-6
    return dict(status='HIPÓTESE DE CAMADA — POR VERIFICAR' if g else 'SEM MANDRIL COMUM NESTA HIPÓTESE — POR VERIFICAR',phi_mm=phi,expected_axes=len(target),feasible_axes=h['feasible_axes'],sampled_axes=len(actual),spacing_mm=pitch,group=g,rows=h['rows'],z_start_mm=h['z_start_mm'],z_limit_mm=h['z_limit_mm'],clear_gap_mm=h['clear_gap_mm'],fbd_MPa=h['fbd_MPa'],fcd_bend_MPa=h['fcd_bend_MPa'],fyd_MPa=h['fyd_MPa'],ab_mm=h['ab_mm'],candidate_z_aligned=bool(z_aligned),side_bars_excluded=len(bars)!=2*len(ys),adopted=False,scope=h['scope']+' Não verifica colisões entre camadas, vigas incidentes ou armadura da sapata; não prova o ponto de início da amarração.')


def physical_beam_specs(config, union_audit):
    """Resolve nominal endpoints to the explicitly audited physical owners.

    Never accept a raw endpoint merely because its name begins with UNIAO__.
    Only the declared disjoint groups and the corresponding solver manifest
    may explain a changed owner. The beam identity and nominal node stay fixed.
    """
    members=[m['name'] for m in config['members']]
    if len(set(members))!=len(members):raise ValueError('Cadastro nominal repetido.')
    groups=[tuple(g) for g in config.get('merged_plate_groups',[])]
    expected={'UNIAO__'+'__'.join(g):g for g in groups}
    if len(expected)!=len(groups):raise ValueError('Grupos de união repetidos.')
    actual={r['name']:tuple(r['members']) for r in union_audit if 'members' in r}
    if len(actual)!=sum('members' in r for r in union_audit) or actual!=expected:
        raise ValueError('Cadastro de proprietários físicos de união incompatível.')
    owner={n:n for n in members};seen=set()
    for key,group in expected.items():
        if len(group)<2 or len(set(group))!=len(group) or key in owner or any(n not in owner or n in seen for n in group):
            raise ValueError('União nominal inválida.')
        for n in group:owner[n]=key;seen.add(n)
    specs={}
    for b in config.get('beams',[]):
        if b['name'] in specs or b['start'] not in owner or b['end'] not in owner:raise ValueError('Cadastro de vigas incompatível.')
        specs[b['name']]=dict(b,nominal_start=b['start'],nominal_end=b['end'],start=owner[b['start']],end=owner[b['end']])
    return specs


def audit_port(raw_beam, side, member, geometry, spec, mat, beam_cover_m, candidate=None, *, allow_circular=False):
    if raw_beam['name'] != spec['name'] or (raw_beam['start'],raw_beam['end']) != (spec['start'],spec['end']):
        raise ValueError('Identidade da viga incompatível.')
    for label,key in [('A','start_node'),('B','end_node')]:
        if spec.get(key) and str(raw_beam.get('node_'+label))!=str(spec[key]):
            raise ValueError('Nó de extremidade incompatível.')
    if raw_beam['start' if side=='A' else 'end'] != member['name']:
        raise ValueError('Extremidade não pertence à sapata.')
    base,face,radius=isolated_joint(member,geometry,raw_beam['global_'+side],allow_circular=allow_circular)
    port=recover_entry_action(raw_beam,side,base,float(spec['b']))
    dx,dy=(b-a for a,b in zip(port['nominal_xy_m'],port['cut_xy_m'])); length=hypot(dx,dy)
    direction=[dx/length,dy/length]; b,h=float(spec['b']),float(spec['h'])
    a=nominal_actions(port['action_cut_global_6d'],direction)
    low=tension_lower_bound(a['N_kN'],a['Mt_kNm'],a['Mz_kNm'],b,h)
    fyd=concrete_properties(mat)['fyd']
    if not isfinite(fyd) or fyd<=0:raise ValueError('fyd inválido.')
    g=screen_port(base,face,raw_beam['global_'+side],direction,b,h,float(member['h']),float(geometry['c_nom']),beam_cover_m,LONGITUDINAL_BAR_DIAMETERS_MM,face_radius_m=radius)
    for bar in g['diameters']:
        fbd,_,lb=straight_bond_screen(bar['phi_mm'],mat)
        bar.update(full_yield_required_mm=lb,fbd_MPa=fbd,full_yield_geometry_possible=bar['max_straight_mm']>=lb-1e-7)
    r=dict(beam=spec['name'],side=side,entry=port,section=a,section_width_m=b,tension_lower_bound_kN=low,steel_lower_bound_mm2=1000*low/fyd,straight_geometry=g,status='POR VERIFICAR — LIMITE NECESSÁRIO',candidate_status='SEM CANDIDATO CONJUNTO DE VIGA')
    # The candidate is never adopted; the relaxed test grants full yield even
    # to bars whose anchorage has not been demonstrated. A failure is useful;
    # a pass says nothing about concrete or combined resistance.
    if candidate is not None:
        try:
            if not candidate.get('beam_bar_diameter_mm') or not candidate.get('beam_stirrup_diameter_mm') or not candidate.get('As_provided'):
                raise ValueError('Candidato de secção conjunta indisponível.')
            bars=candidate_bars(spec,candidate,beam_cover_m,mat)
            # B reverses the lateral axis relative to A; the catalogue layout
            # is symmetric but transform explicitly rather than rely on that.
            sign=1 if side=='A' else -1
            r['candidate_relaxation']=relaxed_bar_equilibrium(a['N_kN'],a['Mt_kNm'],a['Mz_kNm'],b,h,[(sign*y/1000,z/1000,area*fyd/1000) for y,z,area in bars])
            r['candidate_complete']=bool(candidate.get('complete',False))
            r['candidate_status']=('LIMITE NECESSÁRIO NÃO EXCEDIDO — POR VERIFICAR' if r['candidate_relaxation']['relaxed_within_limits'] else 'CANDIDATO INSUFICIENTE MESMO EM RELAXAÇÃO')
            if radius is not None:
                r['hook_hypothesis']=dict(status='NÃO AVALIÁVEL',reason='Dobra com início na face circular por qualificar.',adopted=False)
                return r
            try:r['hook_hypothesis']=screen_candidate_hooks(base,face,raw_beam['global_'+side],direction,member,geometry,spec,mat,beam_cover_m,candidate,bars,side)
            except (ValueError,TypeError,KeyError,ArithmeticError,RuntimeError) as exc:r['hook_hypothesis']=dict(status='NÃO AVALIÁVEL',reason=str(exc),adopted=False)
        except (ValueError,TypeError,KeyError,ArithmeticError,RuntimeError) as exc:r['candidate_status']='SEM COMPARAÇÃO — '+str(exc)
    return r


def attach_joint_evidence(result,config,entries,materials,beam_cover_m,*,search_hooks=False):
    """One audit per unique member/case, never reuse across combinations."""
    result.mesh_audit['peak_joint_evidence']=out=[]
    if not result.mesh_audit.get('coverage',{}).get('variant_identity_ok'):return
    targets=defaultdict(set)
    for row in result.design_screen:
        if any(s.get('kind')=='EXTREMO_VIGA' for s in row.get('peak_mechanics',{}).get('nearby_sources',[])):
            targets[(row['element'],row['MEd_case'])].add(row['section'])
    if not targets:return
    entries_by={e['name']:e for e in entries};members={m['name']:m for m in config['members']}
    try:specs=physical_beam_specs(config,result.union_audit)
    except (ValueError,TypeError,KeyError):specs={}
    cases=defaultdict(list);candidates=defaultdict(list)
    for c in result.cases:
        if c.kind=='ELU' and c.status=='VERIFICAR':cases[c.case].append(c)
    if search_hooks:
        # The same geometry must cover every ELU variant actually analysed.
        for name in sorted({k[0] for k in targets}):
            for c in result.cases:
                if c.kind=='ELU':targets.setdefault((name,c.case),set())
    for row in result.design_screen:
        if row.get('section','').startswith('Viga'):candidates[row['element']].append(row)
    for (name,case),directions in sorted(targets.items()):
        record=dict(member=name,case=case,directions=sorted(directions),status='NÃO AVALIÁVEL',scope=SCOPE,ports=[],ec2_design_eligibility='NÃO')
        out.append(record)
        try:
            if len(cases[case])!=1 or len(specs)!=len(config.get('beams',[])):raise ValueError('Identidade dos casos ou vigas inválida.')
            entry=entries_by[name];member=members[name];c=cases[case][0]
            if entry['kind']!='isolated' or any(name in u.get('members',[]) for u in result.union_audit):raise ValueError('Domínio não é sapata retangular independente.')
            if entry['geometry'].get('column_shape') not in ('rectangular','circular'):raise ValueError('Face de pilar declarada necessária.')
            raw={**vars(c),'pads':[vars(p) for p in c.pads]}
            # Budget is an independent full-plate check; no omission of the
            # other beam when only one direction governs the moment peak.
            budget=audit_joint_budget(raw,name,entry['geometry'],member,specs,allow_circular=True)
            record['budget']=budget
            for b in c.beam_actions:
                for side,key in [('A','start'),('B','end')]:
                    if b[key]!=name:continue
                    cs=candidates[b['name']];candidate=cs[0] if len(cs)==1 else None
                    try:record['ports'].append(audit_port(b,side,member,entry['geometry'],specs[b['name']],materials,beam_cover_m,candidate,allow_circular=True))
                    except (ValueError,TypeError,KeyError,ArithmeticError,RuntimeError) as exc:record['ports'].append(dict(beam=b['name'],side=side,status='NÃO AVALIÁVEL',reason=str(exc)))
            from .joint_hook_interference import audit_interference
            record['hook_interference']=audit_interference(record['ports'],member['h'])
            if not budget['geometry']['all_ports_unique']:record['reason']='Cortes de entrada não constituem fronteiras exteriores únicas.'
            elif any(p['status']=='NÃO AVALIÁVEL' for p in record['ports']):record['reason']='Há entradas não avaliáveis.'
            else:record['status']='EQUILÍBRIO DISCRETO — RESISTÊNCIA POR VERIFICAR'
        except (ValueError,TypeError,KeyError,ArithmeticError,RuntimeError) as exc:record['reason']=str(exc)

    if search_hooks:
        from .joint_hook_layout import search_layout,SCOPE as LAYOUT_SCOPE
        for name in sorted({r['member'] for r in out}):
            rows=[r for r in out if r['member']==name]
            expected=[c.case for c in result.cases if c.kind=='ELU'];actual=[r['case'] for r in rows]
            if len(set(expected))!=len(expected) or sorted(expected)!=sorted(actual) or any(r['status']!='EQUILÍBRIO DISCRETO — RESISTÊNCIA POR VERIFICAR' for r in rows):
                search=dict(status='BLOQUEADO — VARIANTES ELU INCOMPLETAS',scope=LAYOUT_SCOPE,ports=[],pairs_checked=0,adopted=False,ec2_design_eligibility='NÃO')
            else:
                search=search_layout(rows[0]['ports'],members[name]['h'],other_states=[r['ports'] for r in rows[1:]],materials=materials)
            # Store once, refer to the common result on the other records.
            search['cases']=actual;search['coverage_scope']='Apenas variantes ELU incluídas nesta execução, não qualificação integral.'
            rows[0]['hook_layout_search']=search


def tables(result,name=None):
    records=[r for r in result.mesh_audit.get('peak_joint_evidence',[]) if name is None or name==r['member'] or any(p['beam']==name for p in r['ports'])]
    if not records:return
    yield 'Ligações junto aos picos — balanço 6D',['Sapata','Caso','Entradas','Maior resíduo (kN/kNm)','Volume sobreposto (m³)','Peso duplicado hipotético (kN)','Estado / motivo'],[[r['member'],r['case'],len(r['ports']),max(map(abs,b['enlarged_residual_6d'])) if b else None,b['geometry']['duplicate_volume_m3'] if b else None,(b.get('overlap_weight_diagnostic') or {}).get('removed_duplicate_weight_kN') if b else None,r['status']+' '+r.get('reason','')] for r in records for b in [r.get('budget')]]
    yield 'Entradas das vigas — ações concomitantes e limite de tração',['Sapata','Caso','Viga','Extremo','Dist. corte (m)','N (kN)','Vt (kN)','Vz (kN)','T (kNm)','Mt (kNm)','Mz (kNm)','Tração mín. (kN)','As mín. teórica (mm²)','Util. relaxada','Estado / motivo'],[[r['member'],r['case'],p['beam'],p['side'],p.get('entry',{}).get('station_from_node_m'),*[p.get('section',{}).get(k) for k in ('N_kN','Vt_kN','Vz_kN','Torsion_kNm','Mt_kNm','Mz_kNm')],p.get('tension_lower_bound_kN'),p.get('steel_lower_bound_mm2'),p.get('candidate_relaxation',{}).get('min_peak_ratio'),p.get('candidate_status',p['status']+' '+p.get('reason',''))] for r in records for p in r['ports'] if name is None or name in (r['member'],p['beam'])]
    yield 'Ligações — limite geométrico de amarração reta',['Sapata','Caso','Viga','Extremo','Ø (mm)','Comprimento máx. (mm)','Mín. básico (mm)','lbd a fyd (mm)','Limite geométrico permite lbd?','Estado'],[[r['member'],r['case'],p['beam'],p['side'],b['phi_mm'],b['max_straight_mm'],b['min_basic_mm'],b['full_yield_required_mm'],b['full_yield_geometry_possible'],b['status']] for r in records for p in r['ports'] if name is None or name in (r['member'],p['beam']) for b in p.get('straight_geometry',{}).get('diameters',[])]
    yield 'Ligações — hipótese de dobra de uma camada, não adotada',['Sapata','Caso','Viga','Extremo','Ø (mm)','Eixos previstos','Eixos viáveis','Mandril comum (mm)','Força hipotética camada (kN)','Estado / motivo'],[[r['member'],r['case'],p['beam'],p['side'],h.get('phi_mm'),h.get('expected_axes'),h.get('feasible_axes'),(h.get('group') or {}).get('mandrel_mm'),(h.get('group') or {}).get('equal_stress_force_sum_kN'),h['status']+' '+h.get('reason','')] for r in records for p in r['ports'] if name is None or name in (r['member'],p['beam']) for h in [p.get('hook_hypothesis')] if h]
    yield 'Ligações — interferências na hipótese de dobras',['Sapata','Caso','Varões modelados','Pares próximos','Colisões certas','Entre entradas','Incertos','Entradas em falta','Estado'],[[r['member'],r['case'],i.get('bars'),i.get('pairs_tested'),len(i.get('clashes',[])),sum(c['between_ports'] for c in i.get('clashes',[])),len(i.get('uncertain',[])),len(i.get('missing',[])),i['status']] for r in records for i in [r.get('hook_interference')] if i]
    yield 'Ligações — âmbito da auditoria',['Observação'],[[SCOPE]]

    if any('hook_layout_search' in r for r in records):
        yield 'Ligações — pesquisa discreta de dobras, não adotada',['Sapata','Variantes da amostra','Entradas','Pares ensaiados','Estado','Âmbito'],[[r['member'],', '.join(q.get('cases',[r['case']])),len(q['ports']),q['pairs_checked'],q['status']+' '+q.get('reason',''),q['scope']+' '+q.get('coverage_scope','')] for r in records for q in [r.get('hook_layout_search')] if q]
        selected=[[r['member'],', '.join(q.get('cases',[r['case']])),p['beam'],p['side'],v['face'],v['inset_mm'],v['setback_mm'],v['mandrel_mm'],v['tail_mm'],p['relaxed_ratio'],sum(w.get('compatible_witness',False) for w in p.get('section_witnesses',[])),len(p.get('section_witnesses',[]))] for r in records for q in [r.get('hook_layout_search',{})] for p in q.get('selected',[]) if name is None or name in (r['member'],p['beam']) for v in p['layers']]
        if selected:
            yield 'Ligações — parâmetros da hipótese não adotada',['Sapata','Variantes da amostra','Viga','Extremo','Face','Recuo vertical (mm)','Recuo da dobra (mm)','Mandril (mm)','Cauda (mm)','Util. relaxada máxima','Testemunhos compatíveis','Testemunhos avaliados'],selected
