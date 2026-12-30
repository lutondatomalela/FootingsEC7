"""Integrated FootingsEC7 R03C study entry point. Never promotes design eligibility.
Use explicit JSON settings for mesh levels, load patches, cages and limits.
Outputs include a study memorandum, not an approved execution design.
"""
import argparse,json,html
from time import perf_counter
from datetime import datetime,timezone
from .data import VERSION
from .r03c_report_details import cage_rows,face_checks,shear_checks
from pathlib import Path
from dataclasses import asdict,is_dataclass
import numpy as np
import shapely as s
from .r03c_quantities import measure_plan
from .r03c_design_workflow import regions_from_pads,uniform_candidates,screen_design
from .r03c_region_design import Layer,Cut
from .r03c_section_resistance import Material
from .r03c_output import COMPONENTS,summarize_analysis
from .r03c_memo import prepare_visuals,write_memo,governing_rows
from .r03c_local_workflow import screen_interfaces,screen_contours,Contour


SCOPE=f'FootingsEC7 v{VERSION} — análise elástica e verificações simplificadas no âmbito R03C. Os resultados de triagem não constituem aprovação integral EC2/EC7 nem autorização de execução.'


def beam_layer_table(beams):
    table=[['Viga','Disposição','Face','Camada','Varões','Ø (mm)','Eixo à face (mm)',
            'Passo horizontal (mm)','Passo vertical (mm)','As da camada (mm²)','Centroide à face (mm)','Estado']]
    for name,beam in beams.items():
        if not beam.get('constraints',{}).get('double_layer'):
            continue
        search=beam.get('search',{})
        for label,section in beam['candidates'].items():
            status='Triagem inicial'
            if search:
                status='Selecionada para triagem' if search['selected']==label else 'Apenas diagnóstico'
            for face,title in [('top','Superior'),('bottom','Inferior')]:
                group=section[face]
                rows=group.get('layers',[group])
                for i,row in enumerate(rows):
                    table.append([name,label,title,'Interior' if i else 'Exterior',
                        row['count'],row['diameter_mm'],row['axis_mm'],
                        row['pitch_mm'] if row['count']>1 else None,
                        row['axis_mm']-rows[0]['axis_mm'] if i else None,
                        row['area_mm2'],group['axis_mm'],status])
    return table


def run_study(project,settings,progress=None,*,status=None):
    from .r03c_registry import read_registry
    from .r03c_project import _analyze_project,MeshOptions
    props=settings.get('standalone_properties');plan=read_registry(project,standalone_properties=props);analyses={}
    notices=[]
    if settings.get('point_patch_axes')=='global_xy':
        notices.append('Hipótese a confirmar nos apoios pontuais associados a paredes — bx e ly segundo os eixos globais X e Y.')
    patches_in=settings.get('load_patches_wkt',{})
    for group in plan.components:
        missing=[n for n in group if not patches_in.get(n)]
        if missing and settings.get('design'):
            notices.append(f"Áreas de carga em falta em {', '.join(missing)}. A triagem longitudinal fica indisponível para o grupo {', '.join(group)}.")
    if status:
        for notice in notices:
            status(notice)
    from .r03c_contact_retry import solve_level
    recovery=[]
    component_cache={}
    analysis_start=perf_counter()
    levels=settings['mesh_sets']
    for index,(name,rows) in enumerate(levels.items(),1):
        if status:
            status(f'Malha {index}/{len(levels)} | {name}')
        opts=[MeshOptions(tuple(x['names']),x['step'],tuple(x.get('grid_shift',(0,0))),x.get('refinement_wkt'),x.get('single_divisions',12),tuple(x.get('recovery_cases',[0]))) for x in rows]
        def solve(selected):
            return _analyze_project(project,selected,cache=component_cache,workers=settings.get("workers",1),elu_selection=settings['elu_selection'],fill_thickness_cap_m=settings['fill_thickness_cap_m'],standalone_properties=props,progress=progress)
        analyses[name]=solve_level(solve,opts,rows,name,recovery,status)
    for event in recovery:
        notices.append(f"Malha {event['level']} | {', '.join(event['group'])} | contacto sem convergência em {event['failed']} m | tentativa em {event['retry']} m. Rever sensibilidade da malha.")
    if status:
        status(f'Análise de todas as malhas concluída em {perf_counter()-analysis_start:.2f} s')
    if not analyses:raise ValueError('Explicit mesh sets required')
    mat=Material(**settings['material']);fck=settings['fck'];fyk=settings['fyk'];limits=settings['limits']
    regions=regions_from_pads(plan.pads,settings.get('partitions'),frames=settings.get('design_frames'));options={}
    for name,o in settings.get('design',{}).items():
        reg=regions[name];candidates={n:{k:tuple(Layer(**v) for v in layers) for k,layers in c.items()} for n,c in o.get('candidates',{}).items()}
        if 'uniform_catalogue' in o:
            u=o['uniform_catalogue'];generated=uniform_candidates(reg.h_m*1000,u['cover_mm'],u['diameters'],u['spacings'],max_candidates=u.get('max_candidates',500))
            if set(generated)&set(candidates):raise ValueError('Duplicate candidate identifiers')
            candidates.update(generated)
        z=dict(candidates=candidates,asw_by_direction=o['asw_by_direction'])
        if 'seed' in o:z.update(seed=[Cut(**v) for v in o['seed']],seed_frame=o['seed_frame'])
        if 'seed_support_wkt' in o:z['seed_support_polygon']=s.from_wkt(o['seed_support_wkt'])
        options[name]=z
    patches={n:[s.from_wkt(w) for w in rows] for n,rows in settings.get('load_patches_wkt',{}).items()}
    design_start=last_region=perf_counter()
    region_names=tuple(regions)
    def design_progress(i,n):
        nonlocal last_region
        now=perf_counter()
        status(f'Dimensionamento EC2 | região {i}/{n} | {region_names[i-1]} | {now-last_region:.2f} s')
        last_region=now
    if status:
        status(f'Início da triagem EC2 | {len(regions)} regiões')
    design=screen_design(analyses,regions,options,material=mat,fck=fck,fyk=fyk,limits=limits,load_patches=patches,progress=design_progress if status else None)
    if status:
        status(f'Triagem EC2 concluída em {perf_counter()-design_start:.2f} s')
        skipped=[n for n,r in design['regions'].items() if r['status'].startswith('not_assessed')]
        if skipped:
            status(f"Regiões sem triagem EC2 | {', '.join(skipped)}")
    soil=project['independent_mef_settings'];g=project['geometry'];summary=summarize_analysis(plan,analyses,**settings['ground_limits'],soil_mu=soil['mu'],concrete_weight=g['gamma_concrete'])
    if 'beam_nm' in settings:
        from .r03c_beam_nm import screen_beams
        summary['beam_nm']=screen_beams(analyses,settings['beam_nm'],mat,g['gamma_concrete'],fyk=fyk,fck=fck,limits=limits)
        double=any(b.get('constraints',{}).get('double_layer') for b in summary['beam_nm'].values())
        notices.append(('Vigas com uma ou duas camadas por face.' if double else 'Vigas com uma camada por face.')+
                       ' Modo automático com reserva longitudinal Vz–T. Triagem conjunta Vy–Vz–T experimental. N–My–Mz só nas secções amostradas quando ativado. ELS uniaxial N–My sem barras laterais, efeitos diferidos ou Mz. Pormenorização pendente.')
    quantities=measure_plan(plan,grade_above_top_m=settings['grade_above_top_m'],blinding_m=settings.get('blinding_m',.05))
    local={};lc=settings.get('local',{});contours=lc.get('contours',[]);known_contours=set()
    for label,a in analyses.items():
        if status:status(f'Verificações locais | {label}')
        local[label]={'interfaces':{},'contours':{}}
        for c in a['components']:
            r=c['analysis'];names=tuple(c['names'])
            if 'ctt_MPa' in lc:
                z=screen_interfaces(r,fyd=mat.fyd,fcd=mat.fcd,ctt=lc['ctt_MPa'])
                for (n,end),value in z['interfaces'].items():local[label]['interfaces'][n+'/'+end]={k:v for k,v in value.items() if k!='rows'}
            selected=[]
            for i,v in enumerate(contours):
                if tuple(v['component'])!=names:continue
                known_contours.add(i);selected.append(Contour(v['identifier'],s.from_wkt(v['region_wkt']),s.from_wkt(v['perimeter_wkt']),v['d_m'],v['h_m'],v['a_d'],v['resistance_MPa']))
            if selected:
                z=screen_contours(r,selected,fyd=mat.fyd)
                for n,v in z['contours'].items():
                    if n in local[label]['contours']:raise ValueError('Duplicate contour IDs across components')
                    local[label]['contours'][n]=dict(geometry_integrated=v['geometry_integrated'],balanced_states=int(np.sum(v['balanced_screen'])),states=len(v['variant_indices']),max_utilization=float(np.max(v['util'])) if v['util'] is not None else None,max_force_error=float(np.max(v['force_error'])),max_moment_error=float(np.max(v['moment_error'])))
    if len(known_contours)!=len(contours):raise ValueError('Unknown contour component')
    region_summary={}
    for n,z in design['regions'].items():
        rr=regions[n];row=dict(status=z['status'],parent=rr.parent,h_m=rr.h_m,area_m2=rr.polygon.area)
        if 'result' in z:
            v=z['result'];row.update(selected=v['selected'],candidates={k:{x:y for x,y in a.items() if x!='meshes'} for k,a in v['candidates'].items()})
            row['candidate_diagnostics']={key:{m:dict(status=g['status'],reason=g.get('reason'),rejected_cut_count=len(g.get('detail',{}).get('rejected_cuts',[])),rejected_cut_examples=g.get('detail',{}).get('rejected_cuts',[])[:10],two_sided_cut_count=len(g.get('detail',{}).get('two_sided_cuts',[]))) for m,g in a.get('meshes',{}).items()} for key,a in v['candidates'].items()}
            if v['selected'] is not None:
                k=v['selected'];row['cage']=options[n]['candidates'][k];row['governing_by_mesh']=v['candidates'][k]['meshes']
        region_summary[n]=row
    visuals=prepare_visuals(plan,analyses,regions,patches,mesh_label=settings.get('report_mesh_label'))
    action_basis=next(iter(analyses.values()))
    parameters={'Combinações ELU': 'C1/C2 importadas separadamente' if action_basis['policy']=='R03C_EXPLICIT_IMPORTED_C1_C2' else 'ELU genéricas reutilizadas em C1/C2','fck (MPa)':fck,'fyk (MPa)':fyk,'fcd (MPa)':mat.fcd,'fyd (MPa)':mat.fyd,'E concreto - secção (MPa)':mat.E,'Es (MPa)':mat.Es,'fct (MPa)':mat.fct,'Peso volúmico betão (kN/m3)':g['gamma_concrete'],'Peso volúmico aterro (kN/m3)':g['gamma_backfill'],'Atrito mu (hipótese)':soil['mu'],'kt (kN/m3)':soil['kt_kN_m3'],'Profundidade D (m)':g['D'],'Limite de espessura para aterro (m)':settings['fill_thickness_cap_m'],**limits}
    from .r03c_mesh_peaks import mesh_peaks
    peaks=mesh_peaks(analyses)
    if peaks:
        notices.append('Picos locais de casca — compare o mesmo caso e secção em várias malhas. '
                       'Um pico isolado não demonstra singularidade. Consulte Picos locais no HTML ou Excel.')
    return dict(mesh_peaks=peaks,contact_recovery=recovery,program_version=VERSION,action_basis=dict(policy=action_basis['policy'],declared_generation_reference=action_basis['action_generation_reference'],independent_da1_verified=False),generated_at=datetime.now(timezone.utc).strftime('%Y-%m-%d %H:%M UTC'),visuals=visuals,parameters=parameters,variant_catalogue=design['variant_catalogue'],project_name=project.get('project_name',''),author=project.get('author',''),scope=SCOPE,design_eligible=False,da1_qualified=False,summary=summary,quantities=quantities,regions=region_summary,local=local,pending=notices+['DA1 e resistência do terreno: dependem da proveniência das ações e parâmetros fornecidos','Punçoamento e regiões D: diagnóstico simplificado quando configurado','Excluídos: amarrações, sobreposições, arranques, compatibilidade executiva e validação integral das vigas','Validação e aprovação do projeto: responsabilidade do projetista'])


def _json_value(v):
    if is_dataclass(v):return _json_value(asdict(v))
    if isinstance(v,np.ndarray):return _json_value(v.tolist())
    if isinstance(v,np.generic):return _json_value(v.item())
    if isinstance(v,dict):return {str(k):_json_value(x) for k,x in v.items()}
    if isinstance(v,(list,tuple)):return [_json_value(x) for x in v]
    if isinstance(v,float) and not np.isfinite(v):return None
    return v


def tables(data):
    r=data['summary'];p=[['Fundação','Pressão CAR (kPa)','Pressão ELU (kPa)','Assentamento QP (mm)']];b=[['Viga','Classe','Componente','Valor','Caso','Variante','Malha','x (m)','N (kN)','Vy (kN)','Vz (kN)','T (kNm)','My (kNm)','Mz (kNm)','Fator do peso próprio']];d=[['Região','Fundação física','h (m)','Área (m²)','Estado de triagem','Armadura selecionada']];q=[['Categoria','Escavação (m³)','Regularização (m³)','Betão (m³)','Cofragem (m²)']];a=[['Malha','Interface','Estados','Sem solução CTT','Sem solução fcd']]
    for n,v in r['pads'].items():p.append([n,*[v[k]['value'] for k in ('pressure_CAR_kPa','pressure_ELU_kPa','settlement_QP_mm')]])
    for n,g in r['beams'].items():
        for cl,rows in g.items():
            for k,v in rows.items():b.append([n,cl,k,v['value'],v['case'],v['variant'],v['mesh'],v['x_m'],
                *(v.get('actions',{}).get(key) for key in COMPONENTS),v.get('weight_factor')])
    for n,v in data['regions'].items():d.append([n,v['parent'],v['h_m'],v['area_m2'],v['status'],v.get('selected')])
    for k in ('pad','beam','total'):
        v=data['quantities'][k];q.append([k,*[v[x] for x in ('excavation_m3','blinding_m3','concrete_m3','formwork_m2')]])
    for name,v in data['local'].items():
        for n,x in v['interfaces'].items():a.append([name,n,x['states'],x['CTT_infeasible'],x['Fcd_infeasible']])
    layers=[['Região','Face','Camada','Diâmetro (mm)','Espaçamento (mm)','z (mm)','As (mm²/m)']]
    checks=[['Região','Face','Verificação','Unidade','Valor','Limite','Utilização','Caso','Classe','Variante','Malha','Secção','Desvio de traço (m)','N (kN/m)','M (kNm/m)','Posição local (m)','Início da faixa (m)','Fim da faixa (m)','Desvio (µm)','M antes do acréscimo (kNm/m)','Acréscimo de M (kNm/m)','V usado no acréscimo (kN/m)','Largura B válida (m)']]
    for name,r in data['regions'].items():
        layers.extend([[name,*row] for row in cage_rows(r)])
        checks.extend([[name,*[v[k] for k in ('face','check','unit','value','limit','utilization','case','kind','tag','mesh','cut','trace_offset_m','N','M','station_m','lo_m','hi_m','offset_um','M_before','M_shift','V_shift','B_width_m')]] for v in face_checks(data,name)])
    shear=[['Região','Direção','Verificação','Unidade','Valor','Caso','Classe','Variante','Malha','Secção','Desvio de traço (m)']]
    contours=[['Malha','Contorno','Geometria integrada','Estados','Estados equilibrados (diagnóstico)','Util. máxima (diagnóstico)','Erro força','Erro momento']]
    for name in data['regions']:
        shear.extend([[name,*[v[k] for k in ('direction','check','unit','value','case','kind','tag','mesh','cut','trace_offset_m')]] for v in shear_checks(data,name)])
    for name,local in data['local'].items():
        contours.extend([[name,n,v['geometry_integrated'],v['states'],v['balanced_states'],v['max_utilization'],v['max_force_error'],v['max_moment_error']] for n,v in local.get('contours',{}).items()])
    out={'Fundações':p,'Vigas':b,'Armaduras':d,'Camadas':layers,'Verificações':checks,'Quantidades':q}
    if data['summary']['beams']:
        from .r03c_beam_summary import overview
        out['Vigas Síntese']=overview(data['summary'])
    for key,rows in [('Corte B',shear),('Interfaces',a),('Punçoamento',contours)]:
        if len(rows)>1:out[key]=rows
    if data['summary'].get('beam_nm'):
        from .r03c_beam_summary import attempt_status,biaxial_ok,service_summary
        nm=[['Viga','Candidato','As por face (mm²)','Eixo à face (mm)','Estados','Fora do domínio',
             'Caso','Variante','Malha','x (m)','N (kN)','My (kNm)','MR(N) (kNm)','|My|/MR(N)','Triagem N–My','As sup. (mm²)','As inf. (mm²)','Passo sup. (mm)','Passo inf. (mm)']]
        for name,beam in data['summary']['beam_nm'].items():
            if not beam['candidates']:
                reason='Sem disposição geometricamente admissível ou dentro dos limites de área' if beam['status']=='no_feasible_layout' else 'Nenhuma disposição passou a triagem N–My'
                nm.append([name,reason]+[None]*12+['Não demonstrada']+[None]*4)
            for label,c in beam['candidates'].items():
                t=c['governing']
                nm.append([name,label,c.get('As_face_mm2'),c.get('axis_mm'),c['states'],c['invalid_states'],
                    t['case'],t['variant'],t['mesh'],t['x_m'],t['actions']['N'],t['actions']['My'],
                    c['MR_at_N_kNm'],c['moment_ratio'],'Satisfeita' if c['within_nm'] else 'Não demonstrada',
                    *(c.get(face,{}).get('area_mm2',c.get('As_face_mm2')) for face in ('top','bottom')),
                    *(c.get(face,{}).get('pitch_mm') for face in ('top','bottom'))])
        out['Vigas N-My']=nm
        beam_layers=beam_layer_table(data['summary']['beam_nm'])
        if len(beam_layers)>1:out['Vigas Camadas']=beam_layers
        attempts=[['Viga','Disposição','Critérios não demonstrados','Resultado','Observações','Motivos e utilizações excedidas']]
        for name,beam in data['summary']['beam_nm'].items():
            search=beam.get('search')
            if not search:continue
            for trial in search['attempts']:
                attempts.append([name,trial['label'],', '.join(trial['failures']),
                    attempt_status(beam,trial),
                    'N–My–Mz dispensado após rejeição em ELS' if trial.get('biaxial_skipped') else '',
                    ' / '.join(trial.get('details',[]))])
        if len(attempts)>1:out['Vigas Seleção']=attempts
        vt=[['Viga','Critério','Caso','Variante','Malha','x (m)','Vz (kN)','T (kNm)',
             'Util. escoras','Asw/s total necessário (mm²/m)','As adicional T (mm²)',
             'Ø (mm)','Passo isolado Vz–T (mm)','Asw/s total proposto (mm²/m)','Máx. |Vy| fora desta tabela (kN)',
             'Máx. ΔFtd (kN)','Estado preliminar']]
        for name,beam in data['summary']['beam_nm'].items():
            v=beam.get('vt')
            if not v:continue
            for key,criterion in [('strut','Escoras'),('steel','Estribos'),('torsion','Longitudinal de torção')]:
                c=v[key]
                t=c['trace']
                vt.append([name,criterion,t['case'],t['variant'],t['mesh'],t['x_m'],
                           t['actions']['Vz'],t['actions']['T'],c['strut_ratio'],c['required_mm2_m'],
                           c['additional_longitudinal_T_mm2'],v['diameter_mm'],v['pitch_mm'],
                           v['provided_mm2_m'],v['max_abs_Vy_unchecked_kN'],v['max_additional_tension_V_kN'],
                           ' / '.join(v['issues']) or 'Só Vz–T. Consultar Vigas Vy-Vz-T'])
        if len(vt)>1:out['Vigas Vz-T']=vt
        cage=[['Viga','Critério','Caso','Variante','Malha','x (m)','Vy (kN)','Vz (kN)','T (kNm)',
               'Interação escoras','As lateral por face necessária (mm²)','Varões por face lateral',
               'Ø lateral (mm)','Passo lateral (mm)','As lateral por face proposta (mm²)',
               'Ramos verticais','Ramos horizontais','Ø estribo (mm)','Passo comum (mm)','Estado preliminar',
               'Afastamento máximo com 3 ramos verticais (mm)','Afastamento máximo com 3 ramos horizontais (mm)']]
        for name,beam in data['summary']['beam_nm'].items():
            c=beam.get('cage_vt')
            if not c:continue
            bars=c['side'] or {}
            links=c['links'] or {}
            note='Confirmar geometria dos ramos, ancoragens e Mz'
            if links.get('inner_tie_vertical') or links.get('inner_tie_horizontal'):
                note='Cinta exterior fechada e travessa interior para corte. Verificar amarrações, cruzamentos e Mz'
            criteria=[('Escoras',c['strut']),('Laterais',c['side_state'])]
            if links:
                criteria.extend([('Ramos verticais',links['vertical_state']),('Ramos horizontais',links['horizontal_state'])])
            for label,state in criteria:
                t=state['trace']
                cage.append([name,label,t['case'],t['variant'],t['mesh'],t['x_m'],
                    *(t['actions'][key] for key in ('Vy','Vz','T')),state['ratio'],state['side_mm2'],
                    *(bars.get(k) for k in ('count','diameter_mm','pitch_mm','area_mm2')),
                    *(links.get(k) for k in ('vertical','horizontal','diameter_mm','pitch_mm')),
                    ' / '.join(c['issues']) or note,links.get('vertical_gap_mm'),links.get('horizontal_gap_mm')])
        if len(cage)>1:out['Vigas Vy-Vz-T']=cage
        combined=[['Viga','Candidato','Face','Caso','Variante','Malha','x (m)','N (kN)','My (kNm)',
                   'Vz (kN)','T (kNm)','ΔM por corte (kNm)','|M| com acréscimo (kNm)','MR residual (kNm)',
                   'Utilização','Reserva T por face horizontal (mm²)','Máx. por face lateral a detalhar (mm²)']]
        for name,beam in data['summary']['beam_nm'].items():
            for label,c in beam['candidates'].items():
                if 'reserve' not in c:continue
                reserve=c['reserve']
                gov=reserve['governing']
                t=gov['trace']
                combined.append([name,label,gov['face'],t['case'],t['variant'],t['mesh'],t['x_m'],
                    *(t['actions'][key] for key in ('N','My','Vz','T')),gov['shift_kNm'],
                    gov['demand_kNm'],gov['capacity_kNm'],gov['ratio'],gov['torsion_per_horizontal_face_mm2'],
                    reserve['max_per_side_mm2']])
        if len(combined)>1:out['Vigas reserva ELU']=combined
        biax=[['Viga','Estado experimental','Secções avaliadas','Não demonstradas','Caso','Variante',
               'Malha','x (m)','N (kN)','My (kNm)','My ajustado (kNm)','Mz (kNm)',
               'Extensão máxima de compressão (‰)','Equilíbrio','Domínio de extensões']]
        for name,beam in data['summary']['beam_nm'].items():
            check=beam.get('biaxial')
            if not check:continue
            t=check.get('trace',{})
            actions=t.get('actions',{})
            ev=check.get('evidence') or {}
            status=check.get('reason') or ('Equilíbrio nas secções avaliadas' if
                biaxial_ok(check) else 'Não demonstrado')
            biax.append([name,status,check['checked'],check['unresolved'] if check['checked'] else None,
                         *(t.get(k) for k in ('case','variant','mesh','x_m')),actions.get('N'),
                         actions.get('My'),check.get('My_adjusted_kNm'),actions.get('Mz'),
                         1000*ev['max_concrete_compression'] if ev else None,
                         ev.get('equilibrium_ok'),ev.get('strain_domain_ok')])
        if len(biax)>1:out['Vigas N-My-Mz']=biax
        sls=[['Viga','Face','Verificação','Valor','Limite','Unidade','Utilização','Caso','Variante',
              'Malha','x (m)','N (kN)','My (kNm)','Mz excluído (kNm)','Estado','Método de fendilhação']]
        labels={'sigma_c_C':'Compressão do betão CAR','sigma_c_QP':'Compressão do betão QP',
                'sigma_s_C':'Tração do aço CAR','wk_QP':'Abertura de fendas QP'}
        for name,beam in data['summary']['beam_nm'].items():
            service=beam.get('service')
            if not service:continue
            if service_summary(service)[0]=='not_assessed':
                sls.append([name]+[None]*13+[service.get('reason') or 'Triagem ELS incompleta',None])
            for c in (service.get('checks') or {}).values():
                r=c.get('trace') or {}
                if c.get('check') not in labels or c.get('face') not in ('top','bottom'):
                    continue
                value,limit=c.get('value'),c.get('limit')
                valid=all(type(v) in (float,int) and np.isfinite(v) for v in (value,limit)) and value>=0 and limit>0
                ratio=value/limit if valid else None
                sls.append([name,'Superior' if c['face']=='top' else 'Inferior',labels[c['check']],
                    value,limit,'mm' if c['check']=='wk_QP' else 'MPa',ratio,
                    r.get('case'),r.get('variant'),r.get('mesh'),r.get('x_m'),*((r.get('actions') or {}).get(k) for k in ('N','My','Mz')),
                    'Por avaliar' if not valid else 'Excede' if ratio>1 else 'Dentro do limite uniaxial',
                    ('Duas camadas. Taxa com aço exterior e sem tração do betão' if c.get('method')
                     else 'Camada única') if c['check']=='wk_QP' else None])
        if len(sls)>1:out['Vigas ELS']=sls
    if data.get('mesh_peaks'):
        out['Picos locais']=[['Grupo','Malha','Triângulos','Caso','Classe','Variante','Componente',
            'Pico absoluto com sinal','Unidade','Triângulo','Ponto','X centroide (m)','Y centroide (m)','Contacto'],
            *[[', '.join(a['group']),a['mesh'],a['triangles'],a['case'],a['kind'],a['variant'],a['component'],
               a['signed'],a['unit'],a['triangle'],a['point'],a['center_x_m'],a['center_y_m'],
               'Tolerância alargada' if a['relaxed'] else 'Tolerância normal'] for a in data['mesh_peaks']]]
    out['Condicionantes']=[['Fundação','Classe','Unidade','Máximo','Limite adotado','Utilização','Caso','Variante','Malha'],*governing_rows(data['summary'])]
    from .r03c_contact_retry import diagnostics
    out['Diagnóstico']=diagnostics(data)
    out.update({'Âmbito':[['Nota'],[data['scope']],*[[x] for x in data['pending']]]});return out


def write_outputs(data,destination):
    """New directory only: JSON, HTML, XLSX and PDF study memorandum."""
    from tempfile import TemporaryDirectory
    dest=Path(destination)
    if dest.exists() or dest.is_symlink():
        raise FileExistsError(str(dest))
    dest.parent.mkdir(parents=True,exist_ok=True)
    with TemporaryDirectory(dir=dest.parent,prefix='.r03c-') as tmp:
        staging=Path(tmp)/'reports'
        _write_reports(data,staging)
        if dest.exists() or dest.is_symlink():
            raise FileExistsError(str(dest))
        staging.rename(dest)


def _write_reports(data,dest):
    dest.mkdir(parents=True,exist_ok=False)
    if data['summary'].get('beams'):
        from .r03c_beam_summary import review
        data=dict(data,beam_review=review(data['summary']))
    (dest/'R03C_resultados.json').write_text(json.dumps(_json_value(data),ensure_ascii=False,allow_nan=False,indent=2),encoding='utf-8')
    ts=tables(data)
    _write_html(data,ts,dest)
    _write_xlsx(ts,dest)
    if 'visuals' in data:write_memo(data,dest/'R03C_memoria_estudo.pdf')


def _write_html(data,ts,dest):
    from functools import lru_cache

    @lru_cache(maxsize=2048)
    def escaped(value):
        return html.escape(value)

    def esc(x):
        return escaped('' if x is None else f'{x:.3f}' if isinstance(x,float) else str(x))

    doc=['<!doctype html><html lang="pt"><meta charset="utf-8"><style>body{font:14px/1.5 "Courier New",monospace;color:#222;margin:28px}h1{font-size:23px}h2{font-size:16px;margin-top:30px}table{border-collapse:collapse;font-size:12px;width:100%}td,th{padding:7px;border:1px solid #ccc;text-align:left}th{background:#19354b;color:white;position:sticky;top:0}tbody tr:nth-child(even){background:#eff5f7}td{overflow-wrap:anywhere}footer{margin-top:30px}a{color:inherit;text-decoration:none}@media screen{div{overflow:auto;max-height:75vh}}</style><title>FootingsEC7 — Síntese R03C</title>','<h1>Síntese de resultados — R03C</h1><p>'+esc(data['project_name'])+' | '+esc(data['author'])+'</p><p>'+esc(data['scope'])+'</p>']
    for title,rows in ts.items():
        doc.append('<h2>'+esc(title)+'</h2><div><table>')
        precise={j for j,h in enumerate(rows[0]) if h=='Desvio de traço (m)'}
        for i,row in enumerate(rows):
            tag='td' if i else 'th'
            if i and precise:
                row=[f'{x:.6f}' if j in precise and x is not None else x for j,x in enumerate(row)]
            doc.append('<tr>'+''.join(f'<{tag}>{esc(x)}</{tag}>' for x in row)+'</tr>')
        doc.append('</table></div>')
    doc.append('<footer><a href="https://github.com/lutondatomalela/FootingsEC7">FootingsEC7</a></footer></html>');(dest/'R03C_sintese.html').write_text(''.join(doc),encoding='utf-8')


def _write_xlsx(ts,dest):
    from openpyxl import Workbook
    from openpyxl.utils import get_column_letter
    from openpyxl.cell import WriteOnlyCell
    from openpyxl.styles import Font,PatternFill
    heading=Font(name='Courier New',size=10,bold=True,color='FFFFFF')
    body=Font(name='Courier New',size=10,bold=False,color='19354B')
    fill=PatternFill('solid',fgColor='19354B')
    wb=Workbook(write_only=True)
    for title,rows in ts.items():
        ws=wb.create_sheet(title);ws.freeze_panes='D2' if title=='Verificações' else 'A2'
        for col,header in enumerate(rows[0],1):
            width=max((len(str(row[col-1])) for row in rows if len(row)>=col),default=0)
            ws.column_dimensions[get_column_letter(col)].width=min(60,max(14,len(header)+4,width+3))
        if len(rows)>1 and len(rows[0])>1:
            ws.auto_filter.ref=f'A1:{get_column_letter(len(rows[0]))}{len(rows)}'
        for i,row in enumerate(rows):
            cells=[]
            for x in row:
                c=WriteOnlyCell(ws,value=x)
                if isinstance(x,str):c.data_type='s'
                c.font=body if i else heading
                if not i:c.fill=fill
                if isinstance(x,float):c.number_format='0.000'
                cells.append(c)
            ws.append(cells)
    wb.save(dest/'R03C_resultados.xlsx')



def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('project',type=Path);p.add_argument('settings',type=Path);p.add_argument('output',type=Path,nargs='?');p.add_argument('--progress',action='store_true')
    p.add_argument('--workers',type=int,choices=range(1,5))
    p.add_argument('--review-grid',action='store_true')
    a=p.parse_args(argv)
    if a.review_grid:
        from .r03c_grid_review import review
        ok=review(json.loads(a.project.read_text(encoding='utf-8-sig')),
                  json.loads(a.settings.read_text(encoding='utf-8-sig')),
                  lambda line:print(line,flush=True))
        return 0 if ok else 2
    if a.output is None:p.error('Choose an output directory')
    if a.output.exists():p.error('Choose a new output directory')
    def notify(names,i,n):print(f"Componente {', '.join(names)} | variante {i}/{n}",flush=True)
    settings=json.loads(a.settings.read_text(encoding='utf-8-sig'))
    if a.workers is not None:
        settings['workers']=a.workers
    status=(lambda text:print(text,flush=True)) if a.progress else None
    if status:
        status(f"Limite de processos por malha | {settings.get('workers',1)}")
    started=perf_counter()
    data=run_study(json.loads(a.project.read_text(encoding='utf-8-sig')),settings,
                   progress=notify if a.progress else None,status=status)
    if a.progress:print('A exportar a memória e os resultados...',flush=True)
    export_start=perf_counter()
    write_outputs(data,a.output)
    if status:
        end=perf_counter()
        status(f'Exportação concluída em {end-export_start:.2f} s | Tempo total do estudo {end-started:.2f} s')
    return 0


if __name__=='__main__':raise SystemExit(main())
