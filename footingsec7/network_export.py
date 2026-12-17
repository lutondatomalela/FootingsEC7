"""Readable network reports and complete tabular result export.

Only numerically accepted combinations contribute to indicative envelopes.
Rejections remain visible; no geotechnical or structural approval is implied.
"""
from dataclasses import asdict
from collections import Counter
from html import escape
from itertools import chain
from pathlib import Path
from tempfile import TemporaryDirectory
from math import isfinite, radians, cos, sin
import json, os
from .network_summary import case_summary_rows, HEADERS, maximum_downward_by_pad
from .report_geometry import footer_html, pdf_footer

LIMITATION='Triagem numérica experimental. EC2/EC7, convergência de malha e dimensionamento integral por verificar. Envolventes apenas de variantes aceites.'


def accepted(c):
    return c.status == 'VERIFICAR' and bool(c.pads)


def counts(r):
    from .continuous_pressure_evidence import raw_solved
    return dict(total=len(r.cases),accepted=sum(accepted(c) for c in r.cases),
                raw_solved=sum(raw_solved(c) for c in r.cases),
                blocked=sum(c.status=='BLOQUEADO' for c in r.cases),
                rejected=sum(c.status=='NÃO OK' for c in r.cases),
                without=sum(c.status not in ('NÃO OK','BLOQUEADO') and not accepted(c) and not raw_solved(c) for c in r.cases))


def _fmt(v, decimals=2):
    if v is None:return '—'
    if isinstance(v,(int,float)):
        if isinstance(v,float) and isfinite(v) and 0<abs(v)<10**(-decimals):return f'{v:.6g}'.replace('.',',')
        return f'{v:.{decimals}f}'.replace('.',',')
    from .report_language import value
    return value(v)


def envelopes(r):
    """Keep exact governing concomitant case; absolute w, signed value retained."""
    from .beam_span_actions import beam_action_points
    from .variant_coverage import result_inventory
    if result_inventory(r)["invalid"]:return [],[]
    pads={}; beams={}
    for c in r.cases:
        if not accepted(c):continue
        downward=maximum_downward_by_pad(c)
        for p in c.pads:
            if not str(c.kind).startswith('ELS'):continue
            row=pads.setdefault(p.name,{'name':p.name,'q':None,'q_case':'','w':None,'w_case':'','w_max':None,'w_max_case':'','w_max_complete':True,'contact':None,'contact_case':''})
            for k,val,better in [('q',p.q_max_kPa,lambda a,b:a>b),('w',p.settlement_mm,lambda a,b:abs(a)>abs(b)),('contact',p.contact_fraction,lambda a,b:a<b)]:
                if row[k] is None or better(val,row[k]):row[k]=val;row[k+'_case']=c.case
            if p.name not in downward:row['w_max_complete']=False
            elif row['w_max'] is None or downward[p.name]>row['w_max']:
                row['w_max']=downward[p.name];row['w_max_case']=c.case
        if c.kind!='ELU':continue
        for b in c.beam_actions:
            name=b.get('name') or f'{b["start"]}–{b["end"]}'
            row=beams.setdefault(name,{'name':name})
            for actions,end in beam_action_points(b):
                for key,val in zip(('N','Vy','Vz','T','My','Mz'),actions):
                    if key not in row or abs(val)>abs(row[key]):
                        row[key]=val;row[key+'_case']=c.case;row[key+'_end']=end
    for row in pads.values():
        if not row['w_max_complete']:row.update(w_max=None,w_max_case='')
    return list(pads.values()),list(beams.values())


def summary_text(r):
    n=counts(r);pads,beams=envelopes(r)
    lines=[f'{r.name} — {r.status}',
        f'{n["accepted"]}/{n["total"]} variantes aceites · {n["rejected"]} rejeitadas · {n["blocked"]} bloqueadas · {n["without"]} sem resposta',
        LIMITATION]
    if n['raw_solved']:
        lines.append(f'{n["raw_solved"]} variantes T3 resolvidas em bruto — bloqueadas para dimensionamento; não incluídas nas envolventes resistentes.')
    review=r.mesh_audit.get('review_overview',{})
    if review:
        lines+=['','PRIORIDADES DE REVISÃO (não equivalem a aprovação)']
        for area,status,note in review.get('inputs',[]):
            lines.append(f'{area}: {status} — {note}')
        for area,bad,pending,limit,note in review.get('checks',[]):
            lines.append(f'{area}: '+(f'{bad} desfavoráveis, {pending} pendentes, {limit} comparações com limite satisfeito.' if bad is not None else 'Sem registos nesta amostra.'))
    overlap=r.mesh_audit.get('concrete_overlap',{})
    if overlap.get('nominal_duplicate_volume_m3'):
        lines.append(f"Sobreposição nominal de betão: {overlap['nominal_duplicate_volume_m3']:.3f} m³ — confirmar cotas e peso; sem correção automática.")
    lines+=['','SAPATAS — envolvente parcial ELS (pressão efetiva; assentamento de referência)',
        'Sapata                 qmax [kPa]   w ref [mm]   w máx [mm]   contacto mín.']
    for p in pads:
        lines.append(f'{p["name"]:<22} {_fmt(p["q"]):>10} {_fmt(p["w"]):>12} {_fmt(p["w_max"]):>12} {_fmt(100*p["contact"]):>10}%')
    if not pads:lines.append('Sem resultados ELS aceites.')
    from .variant_coverage import result_inventory
    inv=result_inventory(r);lines.append("Identidade das variantes: "+inv["state"])
    eligible=[c for c in r.cases if accepted(c)] if not inv["invalid"] else []
    pressure=[(v['ratio'],c.case,n,v) for c in eligible for n,v in c.horizontal_audit.get('els_pressure',{}).items() if v.get('ratio') is not None]
    if pressure:
        u,case,name,v=max(pressure,key=lambda x:x[0]);lines.append(f'Comparação σadm: {name} / {case} = {v["q_kPa"]:.2f}/{v["limit_kPa"]:.2f} kPa ({100*u:.3f}%) | {v["status"]}.')
    sliding=[(c.horizontal_audit["ec7_sliding_screen"]["utilization"],c.case) for c in eligible if c.horizontal_audit.get('ec7_sliding_screen',{}).get('utilization') is not None]
    if sliding:
        u,case=max(sliding);lines.append(f'Deslizamento EC7 (triagem drenada, Rp=0): max Hd/Rd={u:.3f} ({case}); DA1 e mecanismos locais por verificar.')
    lines+=['','VIGAS — envolvente parcial ELU, secções extremas no vão (valores absolutos, não concomitantes)',
            'Viga                   |My| [kNm]  |T| [kNm]  |Vz| [kN]']
    for b in beams:
        lines.append(f'{b["name"]:<22} {_fmt(abs(b["My"]) if "My" in b else None):>10} {_fmt(abs(b["T"]) if "T" in b else None):>10} {_fmt(abs(b["Vz"]) if "Vz" in b else None):>10}')
    if not beams:lines.append('Sem resultados ELU aceites.')
    if r.design_screen:
        lines+=['','CANDIDATOS EC2 — não verificados']
        for v in r.design_screen:lines.append(f"{v['element']} / {v['section']}: {v.get('bars','pendente')} | {v.get('reason','verificar interação, ancoragem e regiões D')}")
    lines+=['','Selecione uma combinação na tabela para consultar os esforços concomitantes.','A memória XLSX contém os dados de detalhe.']
    return '\n'.join(lines)


def cage_summary(cage):
    return {k:v for k,v in cage.items() if k not in ('clashes','uncertain','layouts')}


def cage_search_rows(search):
    return {**{k:v for k,v in search.items() if k not in ('best','details','individual_details')},
            **{'best_'+k:v for k,v in cage_summary(search.get('best',{})).items()},
            'best_clashes':len(search.get('best',{}).get('clashes',[])),
            'best_uncertain':len(search.get('best',{}).get('uncertain',[]))}


def cage_layout_rows(cage):
    for r in cage.get('layouts',[]):
        overrides={v['bar_index']:v['axis_long_z_mm'] for v in r.get('individual_paths',[])}
        for i,t in enumerate(r['transverse_axes_mm'],1):
            yield dict(axis=r['axis'],face=r['face'],bar_index=i,diameter_mm=r['diameter_mm'],spacing_mm=r['spacing_mm'],phase_mm=r['phase_mm'],transverse_axis_mm=t,axis_long_z_mm=overrides.get(i,r['bar_axis_long_z_mm']),individual=i in overrides)


def _tables(r,config=None):
    from .report_network_presentation import display_name
    n=counts(r);pads,beams=envelopes(r)
    name,token=display_name(r.name)
    yield 'Estado e âmbito', ['Parâmetro','Valor'], [
        ['Conjunto',name],['Referência interna do conjunto',token or '—'],['Estado',r.status],['Variantes',n['total']],['Aceites numericamente',n['accepted']],
        ['Rejeitadas',n['rejected']],['Bloqueadas',n['blocked']],*([['Resolvidas em bruto T3',n['raw_solved']]] if n['raw_solved'] or r.mesh_audit.get('continuous_pressure_evidence') else []),['Sem resposta',n['without']],['Método',r.method],['Limitação',LIMITATION]]
    if r.mesh_audit:
        a=r.mesh_audit
        yield 'Discretização efetiva', ['Parâmetro','Valor'], [
            ['Solicitada',' × '.join(map(str,a.get('requested',[]))) or '—'],['Utilizada',' × '.join(map(str,a.get('used',[]))) or '—'],
            ['Recuperação automática', ('Sim' if a['recovered'] else 'Não') if 'recovered' in a else '—'],['Âmbito',a.get('scope','—')]]
        yield 'Tentativas de malha', ['nx','ny','Estado','Nós','Elementos','Diagnóstico'], [
            [v.get(k) for k in ('nx','ny','status','nodes','elements','reason')] for v in a.get('attempts',[])]
    if r.mesh_audit.get('concrete_overlap'):
        from .model_overlap import overlap_summary,overlap_rows,OVERLAP_HEADERS
        a=r.mesh_audit['concrete_overlap']
        yield 'Sobreposição nominal de betão — diagnóstico',['Parâmetro','Valor'],overlap_summary(a)
        yield 'Sobreposição nominal por viga',OVERLAP_HEADERS,list(overlap_rows(a))
    if r.mesh_audit.get('overlap_energy'):
        audit=r.mesh_audit['overlap_energy']
        yield 'Energia nominal em sobreposições — apenas auditoria',['Caso','Tipo','Estado','Energia nominal (kNm)','Energia em sobreposição (kNm)','Fração','Motivo'],[[v.get(k) for k in ('case','kind','status','nominal_energy_kNm','overlap_energy_kNm','overlap_fraction','reason')] for v in audit['cases']]
        yield 'Âmbito da energia nominal',['Observação'],[[audit['scope']]]
    if r.mesh_audit.get('strip_conformity_plan'):
        fields=('member','physical_element','id','status','reason','target_area_m2')
        yield 'Malha — estações físicas das faixas',list(fields),[[v.get(k) for k in fields] for v in r.mesh_audit['strip_conformity_plan']]
    if r.mesh_audit.get('normal_patch_audit'):
        from .local_mesh_evidence import PATCH_HEADERS,patch_rows
        yield 'Refinamento normal bilateral — evidência geométrica',list(PATCH_HEADERS),list(patch_rows(r))
    if r.mesh_audit.get('coverage'):
        yield 'Cobertura do cálculo',['Parâmetro','Valor'],list(r.mesh_audit['coverage'].items())
    yield 'Picos MEF (diagnóstico)', ['Caso','Fundação','Campo','Área (m²)','Elementos','P95','P99','Máximo abs.','Pico assinado','Elemento','X (m)','Y (m)','Fração acima P99','Âmbito'], [[c.case]+[v.get(k) for k in ('pad','field','area_m2','elements','p95','p99','maximum','signed_peak','peak_element','peak_x_m','peak_y_m','area_above_p99','scope')] for c in r.cases for v in c.horizontal_audit.get('shell_peak_diagnostics',[])]
    yield 'Equilíbrio extremos de vigas',['Caso','Viga','Residual F (kN)','Residual M (kNm)','Âmbito'],[[c.case]+[v.get(k) for k in ('beam','residual_force_kN','residual_moment_kNm','scope')] for c in r.cases for v in c.horizontal_audit.get('beam_end_balance',[])]
    if any(c.horizontal_audit.get('residual_shear_checks') for c in r.cases):
        fields=('case','element','physical_element','support_node','station','VEd_kN','VRdc_min_reference_kN','comparison_ratio','comparison','scope_status','status','reason')
        yield 'Cortes residuais — referência mínima EC2 6.2.2', ['Caso','Fundação','Placa física','Nó','Secção','VEd (kN)','VRd,c ref. (kN)','Razão indicativa','Comparação','Âmbito','Estado','Motivo'], [[v.get(k) for k in fields] for c in r.cases for v in c.horizontal_audit.get('residual_shear_checks',[])]
    if 'physical_cut_manifest' in r.mesh_audit:
        from .cut_evidence import export_coverage
        fields=('caso','tipo','estado_caso','previstos','registados','estacoes_por_definir','diagnostico','quantidade')
        yield 'Cobertura dos cortes físicos — diagnóstico, não resistência', ['Caso','Tipo','Estado do caso','Cortes previstos','Registados','Definição pendente','Diagnóstico','Quantidade'],[[v.get(k) for k in fields] for v in export_coverage(r)]
    if r.mesh_audit.get('physical_cut_manifest',{}).get('stations') or any(c.horizontal_audit.get('physical_plate_cuts') for c in r.cases):
        from .physical_plate_cuts import export_rows
        fields=('caso','elemento','placa_fisica','corte','lado_particao','largura_m','d_referencia_m','Fz_kN','M_tracao_inferior_assinado_kNm','estado','motivo','acao_necessaria')
        yield 'Cortes integrais da placa — resultantes não locais', ['Caso','Fundação de origem','Placa física','Corte','Partição','Largura (m)','d ref. (m)','Fz (kN)','M inferior assinado (kNm)','Estado','Motivo','Ação necessária'], [[v.get(k) for k in fields] for v in export_rows(r)]
        if any(v.get('element_partition_6d') for c in r.cases for v in c.horizontal_audit.get('physical_plate_cuts',[])):
            from .physical_plate_cuts import export_discrete_partition_rows
            fields=('caso','elemento','placa_fisica','corte','limite','lado','estado','equilibrio','continuo_qualificado','nmv_estado','nmv_conditional','nmv_motivo')
            yield 'Cortes discretos 6D e N–M–V — diagnóstico condicionado',list(fields),[[v.get(k) for k in fields] for v in export_discrete_partition_rows(r)]
        if any(c.horizontal_audit.get('physical_cut_nodal_plate_audit') for c in r.cases):
            def components(values):
                return ' / '.join('—' if x is None else format(x,'.6g') for x in values) if values is not None else '—'
            def plate_audit_rows():
                for c in r.cases:
                    for owner,v in c.horizontal_audit.get('physical_cut_nodal_plate_audit',{}).items():
                        ref=v.get('nodal_reference',{})
                        yield [c.case,owner,ref.get('status'),components(ref.get('residual')),components(v.get('contact_centroid_transport')),components(v.get('contact_measure_error')),components(v.get('contact_clipping_error')),ref.get('reason') or ref.get('scope')]
            yield 'Referência nodal dos cortes — diagnóstico sem crédito resistente', ['Caso','Placa física','Estado','Residual 6D','Transporte 6D','Medida 6D','Recorte 6D','Âmbito'],list(plate_audit_rows())
            yield 'Ordem das componentes do torsor', ['Forças (kN)','Momentos (kNm)','Âmbito'],[['Fx / Fy / Fz','Mx / My / Mz','Limites concomitantes dos cortes individuais no XLSX; não são fluxos de casca.']]
    if any(c.horizontal_audit.get('discrete_strip_patches') for c in r.cases):
        from .discrete_strip_patch import export_rows as patch_rows
        fields=('caso','member','physical_element','id','status','patch_cells','coverage_target','coverage_patch','target_geometry_match','geometry_hausdorff_m','interior_max_residual','max_relative_residual','reason')
        yield 'Volumes discretos locais — coincidência geométrica auditada',list(fields),[[v.get(k) for k in fields] for v in patch_rows(r)]
    if any(c.horizontal_audit.get('complementary_partitions') for c in r.cases):
        from .partition_audit import export_rows as partition_rows
        fields=('caso','member','physical_element','id','status','length_m','head_negative_6d','head_positive_6d','residual_6d','max_relative_residual','reason')
        yield 'Partições complementares integrais — ação/reação',list(fields),[[v.get(k) for k in fields] for v in partition_rows(r)]
    if any(p.get('local_trace') for c in r.cases for p in c.horizontal_audit.get('complementary_partitions',[])):
        from .section_trace import export_rows as trace_rows
        fields=('caso','member','physical_element','id','status','width_requested_m','width_intersected_m','width_complete','local_6d','nodal_action_reaction_residual','N_tension_kN','M_bottom_kNm','V_kN','reason')
        yield 'Traços locais consistentes — diagnóstico',list(fields),[[v.get(k) for k in fields] for v in trace_rows(r)]
        from .section_nm import export_rows as nm_rows
        fields=('caso','member','id','status','N_tension_kN','M_bottom_kNm','M_min_kNm','M_max_kNm','As_top_mm2','As_bottom_mm2','comparison_performed','candidate_complete','blocker','candidate_source_reason','reason')
        yield 'Interação uniaxial N-M — comparação candidata',list(fields),[[v.get(k) for k in fields] for v in nm_rows(r)]
    if r.mesh_audit.get('strip_conformity_plan'):
        from .discrete_strip_patch import head_rows
        fields=('caso','member','physical_element','id','status','component','lower','upper','head_length_m','head_ambiguous_nodes','crossing_line_sources','reason')
        yield 'Cabeça das faixas — limites de transferência nodal',list(fields),[[v.get(k) for k in fields] for v in head_rows(r)]
    if any(v.get('local_strip') for c in r.cases for v in c.horizontal_audit.get('physical_plate_cuts',[])):
        from .local_strip_balance import export_rows as strip_rows
        fields=('caso','elemento','placa_fisica','corte','status','width_requested_m','head_width_m','max_relative_residual','head_Mnn_kNm','head_Qn_kN','head_Nnn_kN','head_Mnt_kNm','gauss_trace_status','gauss_trace_max_relative_residual','gauss_trace_head_wrench','As_bottom_pure_bending_mm2','As_top_pure_bending_mm2','reason')
        yield 'Faixas locais — fecho de equilíbrio e flexão condicional', list(fields), [[v.get(k) for k in fields] for v in strip_rows(r)]
    if any(v.get('console_stm',{}).get('compression') for c in r.cases for v in c.horizontal_audit.get('independent_sections',{}).get('sections',[])):
        from .console_stm import export_compression_rows
        fields=('caso','elemento','corte','face','force_kN','reference_MPa','required_area_m2','geometric_upper_bound_m2','minimum_geometric_ratio','status','clause')
        yield 'Regiões D — áreas efetivas de compressão requeridas',list(fields),[[v.get(k) for k in fields] for v in export_compression_rows(r)]
    if any(c.horizontal_audit.get('independent_sections') for c in r.cases):
        yield 'Consolas independentes — cortes físicos', ['Caso','Fundação','Corte','Posição (m)','d (mm)','Largura (m)','M líquido (kNm)','V líquido (kN)','Face tracionada','VRd,c condicional (kN)','Util. corte','Estado'], [[c.case]+[v.get(k) for k in ('element','id','station_m','d_mm','width_m','M_kNm','V_kN','tension_face','VRd_c_kN','shear_ratio','status')] for c in r.cases for v in c.horizontal_audit.get('independent_sections',{}).get('sections',[])]
        yield 'Amarração inferior — consolas independentes', ['Caso','Fundação','Direção','Lado','x (m)','Fs (kN)','σsd (MPa)','lbd (mm)','Disponível (mm)','Util. comprimento','Util. aço','Estado','Observação'], [[c.case]+[v.get(k) for k in ('element','axis','side','x_m','Fs_kN','sigma_sd_MPa','lbd_mm','available_mm','ratio','steel_ratio','status','reason')] for c in r.cases for v in c.horizontal_audit.get('independent_sections',{}).get('anchorage',[])]
        yield 'Amarração superior — diagnóstico de flexão invertida', ['Caso','Fundação','Direção','Lado','x (m)','Fs (kN)','σsd (MPa)','lbd (mm)','Disponível (mm)','Util. comprimento','Util. aço','Estado','Observação'], [[c.case]+[v.get(k) for k in ('element','axis','side','x_m','Fs_kN','sigma_sd_MPa','lbd_mm','available_mm','ratio','steel_ratio','status','reason')] for c in r.cases for v in c.horizontal_audit.get('independent_sections',{}).get('upper_anchorage',[])]
        yield 'Amarração — alternativas com dobra a 90°', ['Caso','Fundação','Direção','Lado','Mandril (mm)','Mandril mínimo betão (mm)','Comprimento req. (mm)','Percurso disponível (mm)','Cauda req. (mm)','Cauda disponível (mm)','Estado'], [[c.case,v['element'],v['axis'],v['side']]+[b.get(k) for k in ('mandrel_mm','mandrel_concrete_min_mm','required_length_mm','available_path_mm','required_tail_mm','available_tail_mm','status')] for c in r.cases for v in c.horizontal_audit.get('independent_sections',{}).get('anchorage',[]) if (b:=v.get('bend90'))]
        yield 'Consolas — âmbito e equilíbrio', ['Caso','Âmbito','Impedimento','Residual N (kN)','Residuais de momentos nodais (kNm)','Erro reconstrução de momentos (kNm)'], [[c.case,a.get('scope'),a.get('reason'),a.get('balance',{}).get('vertical_residual_kN'),a.get('balance',{}).get('discrete_moment_residual_kNm'),a.get('balance',{}).get('reconstruction_moment_error_kNm')] for c in r.cases if (a:=c.horizontal_audit.get('independent_sections'))]

    if any(v.get('console_stm') for c in r.cases for v in c.horizontal_audit.get('independent_sections',{}).get('sections',[])):
        yield 'Regiões D — tirante plano da consola', ['Caso','Fundação','Face','Biela (kN)','Tirante (kN)','As req. (mm²)','Util. tirante','Estado'], [[c.case,v['element'],v['id']]+[v['console_stm'].get(k) for k in ('strut_kN','tie_kN','tie_As_required_mm2','tie_utilization','status')] for c in r.cases for v in c.horizontal_audit.get('independent_sections',{}).get('sections',[]) if v.get('console_stm')]
    if (cage:=r.mesh_audit.get('candidate_cage')):
        yield 'Gaiola candidata — interferências', ['Parâmetro','Valor'], list(cage_summary(cage).items())
        yield 'Gaiola candidata — conflitos', ['Varão A','Varão B','Folga inferior (mm)','Folga superior (mm)','Folga req. (mm)','Motivo'], [[v.get(k) for k in ('bar_A','bar_B','clearance_lower_mm','clearance_upper_mm','required_clear_mm','reason')] for v in cage.get('clashes',[])+cage.get('uncertain',[])]
    if (search:=r.mesh_audit.get('cage_search')):
        yield 'Procura da gaiola — alternativa não adotada',['Parâmetro','Valor'],list(cage_search_rows(search).items())
        fields=('axis','face','bar_index','diameter_mm','spacing_mm','phase_mm','transverse_axis_mm','axis_long_z_mm','individual')
        yield 'Gaiola alternativa — eixos dos varões (mm)',list(fields),[[v.get(k) for k in fields] for v in cage_layout_rows(search.get('best',{}))]
        fields=('axis','side','bar_index','setback_mm','mandrel_mm','required_length_mm','available_path_mm','required_tail_mm','available_tail_mm','status')
        yield 'Gaiola alternativa — dobras recalculadas',list(fields),[[v.get(k) for k in fields] for v in search.get('details',[])+search.get('individual_details',[])]
        fields=('bar_A','bar_B','clearance_lower_mm','clearance_upper_mm','required_clear_mm','reason')
        yield 'Gaiola alternativa — conflitos remanescentes',list(fields),[[v.get(k) for k in fields] for v in search.get('best',{}).get('clashes',[])+search.get('best',{}).get('uncertain',[])]
    if r.mesh_audit.get('independent_bend_envelope'):
        yield 'Dobra comum — envolvente amostrada ELU', ['Fundação','Direção','Lado','Mandril (mm)','Cauda req. (mm)','Cauda disponível (mm)','ELU avaliados','ELU esperados','Completa','Estado'], [[v.get(k) for k in ('element','axis','side','mandrel_mm','required_tail_mm','available_tail_mm','ELU_evaluated','ELU_expected','complete','status')] for v in r.mesh_audit['independent_bend_envelope']]
    if config:
        yield 'Fundações — geometria', ['Sapata','B (m)','L (m)','h (m)','ks (kN/m³)','X (m)','Y (m)'], [
            [m.get(k) for k in ('name','B','L','h','ks_kN_m3','x','y')] for m in config.get('members',[])]
        yield 'Vigas — geometria', ['Viga','Início','Fim','b (m)','h (m)'], [[b.get(k) for k in ('name','start','end','b','h')] for b in config.get('beams',[])]
        if (config.get('friction_contact') or {}).get('by_pad'):
            yield 'Contacto por fundação', ['Sapata','μ','kt (kN/m³)','Referência'], [[n,v['mu'],v['kt_kN_m3'],v['reference']] for n,v in config['friction_contact']['by_pad'].items()]
        from .vertical_estimate import describe
        if config.get('ks_estimates'):
            yield 'Estimativas de ks', ['Sapata','Hipóteses / fonte'], [[n,describe(v)] for n,v in config['ks_estimates'].items()]
        fr=config.get('friction_contact') or {}
        yield 'Contacto e discretização',['Parâmetro','Valor'],[['μ',format(fr['mu'],'.9g') if fr.get('mu') is not None else None],['kt (kN/m³)',fr.get('kt_kN_m3')],['Referência',fr.get('reference')],['Malha solicitada',f'{config.get("mesh_nx")} × {config.get("mesh_ny")}']]
    yield 'Sapatas — envolvente ELS aceite', ['Sapata','q máx. (kPa)','Caso q','w ref. (mm)','Caso w ref.','w máx. descendente (mm)','Caso w máx.','Contacto (%)'], [
        [p['name'],p['q'],p['q_case'],p['w'],p['w_case'],p['w_max'],p['w_max_case'],100*p['contact']] for p in pads]
    yield 'Vigas — envolvente ELU aceite (secções extremas, não concomitantes)', ['Viga','My (kNm)','Caso My / ext.','T (kNm)','Caso T / ext.','Vz (kN)'], [
        [b['name'],b.get('My'),f'{b.get("My_case", "")} / {b.get("My_end", "")}',b.get('T'),f'{b.get("T_case", "")} / {b.get("T_end", "")}',b.get('Vz')] for b in beams]
    yield 'Contacto e deslizamento — triagem', ['Caso','Método de contacto','Incrementos','Reequilíbrio','Atrito local (%)','Resultante (%)','Área saturada (%)','uH máx. (mm)','Hd/Rd EC7'], [
        [c.case,c.horizontal_audit.get('contact_method'),c.horizontal_audit.get('increments'),c.horizontal_audit.get('hold_steps'),*[(100*c.horizontal_audit[k] if c.horizontal_audit.get(k) is not None else None) for k in ('peak_friction_ratio','resultant_friction_ratio','saturated_area_fraction')],c.horizontal_audit.get('horizontal_displacement_max_mm'),c.horizontal_audit.get('ec7_sliding_screen',{}).get('utilization')] for c in r.cases if 'peak_friction_ratio' in c.horizontal_audit]
    yield 'Pressões ELS — comparação σadm', ['Caso','Fundação','Base','q (kPa)','Limite (kPa)','Utilização','Estado'], [[c.case,n,v['basis'],v['q_kPa'],v['limit_kPa'],v['ratio'],v['status']] for c in r.cases for n,v in c.horizontal_audit.get('els_pressure',{}).items()]
    if any(c.horizontal_audit.get('geo_checks') for c in r.cases):
        yield 'GEO/ELS — comparações por caso', ['Caso','Elemento','Verificação','Atuante','Limite','Unidade','Estado','Hipóteses / referência'], [[c.case,v['element'],v['check'],v['effect'],v['limit'],v['unit'],v['status'],v['note']+' '+v['reference']] for c in r.cases for v in c.horizontal_audit.get('geo_checks',[])]
    if any(c.horizontal_audit.get('beam_interaction_reserve') for c in r.cases):
        yield 'EC2 — interação das vigas e reserva longitudinal', ['Caso','Viga','Secção','Flexão composta biaxial','Reserva longitudinal','Triagem de betão','Utilização de estribos','Défice de aço (mm²)','Estado'], [[c.case,v.get('element'),v.get('section'),v.get('nm_satisfied'),v.get('reserve_satisfied'),v.get('concrete_screen'),v.get('stirrup_ratio'),v.get('max_shortage_mm2'),v['status']] for c in r.cases for v in c.horizontal_audit.get('beam_interaction_reserve',[])]
    if any(c.horizontal_audit.get('ec2_candidate_checks') for c in r.cases):
        yield 'EC2 — comparações dos candidatos', ['Caso','Elemento','Verificação','Atuante','Limite','Unidade','Estado','Hipóteses / referência'], [[c.case,v['element'],v['check'],v['effect'],v['limit'],v['unit'],v['status'],v['note']+' '+v['reference']] for c in r.cases for v in c.horizontal_audit.get('ec2_candidate_checks',[])]
    if any(c.horizontal_audit.get('ec7_sliding_screen',{}).get('combined_interaction') for c in r.cases):
        yield 'Atrito Hx–Hy–Mz — modelo discreto', ['Caso','Estado','Limite inferior','Limite superior'], [[c.case,v.get('status'),v.get('lambda_outer'),v.get('lambda_inner',v.get('lambda_upper'))] for c in r.cases if (v:=c.horizontal_audit.get('ec7_sliding_screen',{}).get('combined_interaction'))]
    from .review_overview import CANDIDATE_HEADERS,candidate_search_rows
    search=list(candidate_search_rows(r))
    if search:yield 'Pesquisa de armaduras — estado por secção',CANDIDATE_HEADERS,search
    if r.mesh_audit.get('plate_field_coverage'):
        from .plate_field_coverage import HEADERS as PLATE_FIELD_HEADERS,report_rows
        yield 'Cobertura dos campos das placas físicas',PLATE_FIELD_HEADERS,list(report_rows(r))
    yield 'Candidatos EC2 — triagem', ['Elemento','Secção','MEd','Caso','Armadura','wk (mm)','Utilização','Observação'], [[v.get(k) for k in ('element','section','MEd','MEd_case','bars','wk_mm','screen_utilization','reason')] for v in r.design_screen]
    if r.mesh_audit.get('individual_design'):
        from .individual_reports import tables as individual_tables
        yield from list(individual_tables(r))[5:]
    if any(v.get('rebar_search_code') for v in r.design_screen):
        yield 'Pesquisa de armaduras — limites da triagem de flexão', ['Elemento','Direção','MEd (kNm/m)','MRd máximo da triagem (kNm/m)','Pares admissíveis sem momento','Pares ELU X exterior','Pares ELU Y exterior (diagnóstico)','Motivo / âmbito'], [[v.get('element'),v.get('section'),v.get('MEd'),v.get('rebar_screen_MRd_max_kNm_m'),v.get('rebar_screen_geometric_pairs'),v.get('rebar_screen_flexural_pairs'),v.get('rebar_screen_reverse_order_pairs'),v.get('reason','')+' '+v.get('rebar_screen_scope','')] for v in r.design_screen if v.get('rebar_search_code')]
    from .native_review import report_tables as native_review_tables
    yield from native_review_tables(r)
    from .peak_mechanics import tables as peak_tables
    yield from peak_tables(r)
    from .peak_joint_evidence import tables as joint_tables
    yield from joint_tables(r)
    from .simple_joint_scope import HEADERS as SIMPLE_JOINT_HEADERS,rows as simple_joint_rows
    if r.mesh_audit.get('simple_joint_scope'):yield 'Regiões D e amarração reta — âmbito simples',SIMPLE_JOINT_HEADERS,list(simple_joint_rows(r))
    if any(v.get('rebar_peak_P99_kNm_m') is not None for v in r.design_screen):
        yield 'Concentração de momentos — diagnóstico sem redução', ['Elemento','Direção','Caso','Máx. (kNm/m)','P95 (kNm/m)','P99 (kNm/m)','Área elemento máx. (m²)','Área acima do limite da triagem (%)','Âmbito'], [[v.get('element'),v.get('section'),v.get('MEd_case'),v.get('rebar_peak_max_kNm_m'),v.get('rebar_peak_P95_kNm_m'),v.get('rebar_peak_P99_kNm_m'),v.get('rebar_peak_area_m2'),100*v['rebar_peak_fraction_above_screen'] if v.get('rebar_peak_fraction_above_screen') is not None else None,v.get('rebar_peak_scope')] for v in r.design_screen if v.get('rebar_peak_P99_kNm_m') is not None]
    from .punching_beta import BETA_AUDIT_HEADERS,beta_audit_rows
    beta_rows=list(beta_audit_rows(r))
    if beta_rows:
        # PDF/HTML keep case and support node on every row; the XLSX sheet
        # retains separate columns and both numerical comparison directions.
        yield 'Punçoamento — aplicabilidade de β simplificado', ['Caso','Fundação / nó','Classe face / controlo','β solicitado','Contornos comparados / recurso ao geral','Simpl. ≤ 1 e geral > 1 / inverso','Estado e fundamento'], [[v[0],str(v[1])+' / '+str(v[2]),str(v[3])+' / '+str(v[4]),v[5],f'{v[6]} / {v[9]}',f'{v[7]} / {v[8]}',v[11]+' — '+v[10]+' — '+v[12]] for v in beta_rows]
    if any(v.get('section','').startswith('Punçoamento —') for v in r.design_screen):
        yield 'Punçoamento — armadura comum ELU', ['Fundação','Nó','Estado','Fiadas','Asw/sr req. (mm²/mm)','vRd,cs u1 (MPa)','Casos avaliados','Observação'], [[v.get(k) for k in ('element','node','status','bars','Asw_sr_required_mm2_per_mm','vRd_cs_u1_MPa','elu_evaluated','reason')] for v in r.design_screen if v.get('section','').startswith('Punçoamento —')]
    if any(c.horizontal_audit.get('punching_d_regions') for c in r.cases):
        yield 'Regiões D — ações de fronteira para modelo resistente', ['Caso','Fundação','Nó','N líquido (kN)','Mx (kNm)','My (kNm)','Estado'], [[c.case,v['element'],v['node'],v['N_red_kN'],v['Mx_red_kNm'],v['My_red_kNm'],v['status']] for c in r.cases for v in c.horizontal_audit.get('punching_d_regions',[])]
    if any(v.get('volume_wrench_6d_local') is not None for c in r.cases for v in c.horizontal_audit.get('punching_d_regions',[])):
        yield 'Regiões D — torsor local do volume (kN / kNm)', ['Caso','Fundação','Nó','Fx','Fy','Fz','Mx','My','Mz'], [[c.case,v['element'],v['node'],*v['volume_wrench_6d_local']] for c in r.cases for v in c.horizontal_audit.get('punching_d_regions',[]) if v.get('volume_wrench_6d_local') is not None]
    if any(v.get('perimeter_checks') for v in r.design_screen):
        yield 'Punçoamento — auditoria da disposição', ['Fundação','Nó','Perímetros','Desfavoráveis','Interiores pendentes','Exteriores pendentes','Amarrações geométricas insuficientes'], [[v.get('element'),v.get('node'),len(v['perimeter_checks']),v.get('adverse'),v.get('inner_pending'),v.get('outer_pending'),v.get('anchorage_geometry_adverse')] for v in r.design_screen if v.get('perimeter_checks')]
    if any(v.get('beam_stirrup_spacing_mm') for v in r.design_screen):
        yield 'Vigas — candidatos de corte e torção', ['Viga','Estribos','Asw/s req. (mm²/mm)','Asw/s prov. (mm²/mm)','Asl torção adicional (mm²)','Interação Vz–T'], [[v.get(k) for k in ('element','stirrups','Asw_s_required_mm2_mm','Asw_s_provided_mm2_mm','Asl_torsion_additional_required_mm2','combined_VT_ratio')] for v in r.design_screen if v.get('beam_stirrup_spacing_mm')]
    yield 'Combinações — estado e diagnóstico', ['Caso','Tipo','Estado','Motivo'], [[c.case,c.kind,c.status,c.reason] for c in r.cases]
    yield 'Advertências',['Observação'],[[w] for w in r.warnings]


def export_html(r,path,config=None):
    from .report_network_presentation import summary_tables,plan_svg,display_name
    from .report_language import table_for_reading
    def table(headers,rows):
        headers,rows=table_for_reading(headers,rows)
        return '<table><thead><tr>'+''.join('<th>'+escape(str(v))+'</th>' for v in headers)+'</tr></thead><tbody>'+''.join('<tr>'+''.join('<td>'+escape(str(v)).replace('\n','<br>')+'</td>' for v in row)+'</tr>' for row in rows)+'</tbody></table>'
    with open(path,'w',encoding='utf-8') as f:
        f.write('<!doctype html><html lang="pt"><meta charset="utf-8"><title>FootingsEC7 — conjunto</title><style>body{font-family:Courier New,Courier,monospace;color:#20374c;max-width:1200px;margin:32px auto;padding:0 20px;font-size:13px;line-height:1.5}h1{font-size:23px}h2{font-size:17px;margin-top:24px}table{border-collapse:collapse;width:100%;margin-bottom:16px}th,td{padding:7px;border-bottom:1px solid #d6dfe7;text-align:left;overflow-wrap:anywhere}th{background:#e1e9ef;color:#19354b}details{margin:8px 0;border:1px solid #d6dfe7;padding:8px 10px;border-radius:4px}summary{cursor:pointer;font-weight:bold}nav a{display:inline-block;margin:3px;padding:5px 8px;border:1px solid #d6dfe7;color:#20374c;text-decoration:none}.plan svg{max-width:100%;height:auto}.plan{margin:10px 0}.table-wrap{overflow-x:auto}.summary{padding:12px 16px;border:1px solid #d6dfe7;margin:12px 0}.summary p{margin:4px 0}table{font-size:12px}tbody tr:nth-child(even){background:#f7f9fa}@media print{nav,.controls{display:none}body{margin:0;padding:0}.table-wrap{overflow:visible}table{font-size:9px}thead{display:table-header-group}tr{break-inside:avoid}}</style><h1>Conjunto de fundações — '+escape(display_name(r.name)[0])+'</h1>')
        n=counts(r)
        f.write('<section class="summary"><h2>Síntese do cálculo</h2><p><strong>Estado global:</strong> '+escape(r.status)+'</p><p>'+str(n['accepted'])+' de '+str(n['total'])+' variantes numericamente aceites.</p><p>'+escape(LIMITATION)+'</p></section>')
        if n['raw_solved']:f.write('<p>'+str(n['raw_solved'])+' variantes T3 resolvidas em bruto; dimensionamento bloqueado.</p>')
        f.write('<nav aria-label="Índice"><a href="#sintese">Síntese e envolventes</a><a href="#auditoria">Auditoria técnica</a><a href="#variantes">Variantes concomitantes</a></nav>'+plan_svg(config,r))
        f.write('<h2 id="sintese">Síntese e referências</h2>')
        for title,headers,rows in summary_tables(r,config):
            f.write('<h3>'+escape(title)+'</h3>'+ ('<div class="table-wrap">'+table(headers,rows)+'</div>' if rows else '<p>Sem resultados disponíveis.</p>'))
        f.write('<h2 id="auditoria">Auditoria técnica integral</h2><p>Abra cada capítulo para consultar os dados de detalhe.</p><div class="controls"><button type="button" onclick="document.querySelectorAll(\'details\').forEach(d=>d.open=true)">Expandir tudo</button> <button type="button" onclick="document.querySelectorAll(\'details\').forEach(d=>d.open=false)">Recolher tudo</button></div>')
        for title,headers,rows in _tables(r,config):
            f.write('<details><summary>'+escape(title)+'</summary>'+ ('<div class="table-wrap">'+table(headers,rows)+'</div>' if rows else '<p>Sem resultados disponíveis.</p>')+'</details>')
        f.write('<h2 id="variantes">Esforços concomitantes por variante</h2>')
        for c in r.cases:
            f.write('<details><summary>'+escape(f'{c.case} · {c.kind} · {c.status}')+'</summary>')
            if c.pads:
                downward=maximum_downward_by_pad(c)
                f.write(table(['Sapata','N (kN)','Rsolo (kN)','Transferência (kN)','q máx (kPa)','w ref. (mm)','w máx. (mm)','Contacto (%)'],[[p.name,p.N_applied_kN,p.R_soil_kN,p.R_transfer_kN,p.q_max_kPa,p.settlement_mm,downward.get(p.name),p.contact_fraction*100] for p in c.pads]))
            if c.beam_actions:f.write(table(['Viga','Extremo','N (kN)','Vy (kN)','Vz (kN)','T (kNm)','My (kNm)','Mz (kNm)'],[[b.get('name'),end,*b.get('end_'+end,[])] for b in c.beam_actions for end in ('A','B')]))
            if any(b.get('span_sections') for b in c.beam_actions):f.write(table(['Viga','Secção','x (m)','g (kN/m)','N (kN)','Vy (kN)','Vz (kN)','T (kNm)','My (kNm)','Mz (kNm)'],[[b.get('name'),p['section'],p['x_m'],b['uniform_weight_kN_m'],*p['actions']] for b in c.beam_actions for p in b.get('span_sections',[])]))
            if not c.pads and not c.beam_actions:
                if r.mesh_audit.get('native_campaign'):f.write('<p>Resposta nativa arquivada; dimensionamento bloqueado. Consulte Campanha T3 — variantes.</p>')
                else:f.write('<p>Sem resultados de contacto aceites. Consulte o diagnóstico.</p>')
            f.write('</details>')
        f.write('<p>Os resultados nodais, de casca, cortes e auditorias detalhadas estão nos arquivos de cálculo; consulte o âmbito da exportação.</p>'+footer_html(r)+"<script>let opened=[];addEventListener('beforeprint',()=>{opened=[...document.querySelectorAll('details')].filter(d=>!d.open);opened.forEach(d=>d.open=true)});addEventListener('afterprint',()=>opened.forEach(d=>d.open=false));</script></html>")


def export_pdf(r,path,config=None,*,profile="integral"):
    from .report_network_presentation import summary_tables,plan_drawing,display_name
    if profile not in ("integral","sintese"):raise ValueError("Perfil de relatório desconhecido.")
    from reportlab.platypus import SimpleDocTemplate, Paragraph, Spacer, Table, TableStyle
    from .report_language import table_for_reading
    from reportlab.lib.styles import ParagraphStyle
    from reportlab.lib import colors
    from reportlab.lib.pagesizes import A4
    from .reports import _register_pdf_courier_new
    fonts=_register_pdf_courier_new(); regular=fonts['regular']; bold=fonts['bold']; ink=colors.HexColor('#20374c')
    body=ParagraphStyle('Body',fontName=regular,fontSize=9 if profile=="sintese" else 8,leading=13.5 if profile=="sintese" else 12,textColor=ink,wordWrap='CJK')
    header=ParagraphStyle('Header',parent=body,fontName=bold,fontSize=8,leading=10,wordWrap='LTR')
    h1=ParagraphStyle('H1',fontName=bold,fontSize=14,leading=18,spaceAfter=12,textColor=ink)
    h2=ParagraphStyle('H2',fontName=bold,fontSize=12 if profile=='sintese' else 10,leading=15,spaceBefore=13,spaceAfter=7,textColor=ink,keepWithNext=True)
    def p(value,style=body):return Paragraph(escape(_fmt(value)).replace('\n','<br/>'),style)
    n=counts(r)
    story=[p(('Memória de cálculo' if profile=='integral' else 'Síntese técnica')+' — '+display_name(r.name)[0],h1),p('Estado global: '+r.status),p(f'{n["accepted"]} de {n["total"]} variantes numericamente aceites.'),p(LIMITATION),Spacer(1,8)]
    if n['raw_solved']:story.append(p(f'{n["raw_solved"]} variantes T3 resolvidas em bruto; dimensionamento bloqueado.'))
    drawing=plan_drawing(config,r)
    if drawing is not None:story.append(drawing)
    story.append(p('O perfil síntese não substitui a memória integral e os dados XLSX.' if profile=='sintese' else 'Síntese executiva, seguida da auditoria integral.'))
    width=A4[0]-72
    tables=summary_tables(r,config) if profile=="sintese" else chain(summary_tables(r,config),_tables(r,config))
    if config and config.get('report_condensed'):
        from .report_network_presentation import condensed_pdf_tables
        tables=condensed_pdf_tables(tables,r,config,profile)
    for title,headers,rows in tables:
        if not rows:continue
        headers,rows=table_for_reading(headers,rows)
        # Wide engineering tables are broken into groups of columns with the
        # case/element identification repeated, not compressed beyond legibility.
        keys=list(range(min(2,len(headers))))
        groups=[list(range(len(headers)))] if len(headers)<=7 else [keys+list(range(i,min(i+5,len(headers)))) for i in range(len(keys),len(headers),5)]
        for index,cols in enumerate(groups,1):
            story.append(p(title+(f' ({index}/{len(groups)})' if len(groups)>1 else ''),h2))
            hh=[headers[i] for i in cols]
            widths=[width*.30,width*.70] if len(cols)==2 else [width/len(cols)]*len(cols)
            t=Table([[p(h,header) for h in hh]]+[[p(row[i]) for i in cols] for row in rows],colWidths=widths,repeatRows=1,hAlign='LEFT',splitInRow=1)
            t.setStyle(TableStyle([('BACKGROUND',(0,0),(-1,0),colors.HexColor('#e1e9ef')),('VALIGN',(0,0),(-1,-1),'TOP'),('LINEBELOW',(0,0),(-1,0),.7,ink),('LINEBELOW',(0,1),(-1,-1),.3,colors.HexColor('#d6dfe7')),('TOPPADDING',(0,0),(-1,-1),5),('BOTTOMPADDING',(0,0),(-1,-1),5)]))
            story.append(t)
    story.append(Spacer(1,10));story.append(p('Consulte a memória XLSX e os arquivos de cálculo para os dados de detalhe, conforme o âmbito da exportação.'))
    def footer(canvas,doc):pdf_footer(canvas,r,36,A4[0]-36,23,regular)
    SimpleDocTemplate(str(path),pagesize=A4,leftMargin=36,rightMargin=36,topMargin=36,bottomMargin=40,title='FootingsEC7 — '+r.name).build(story,onFirstPage=footer,onLaterPages=footer)


def _archive_report_index(result, records):
    """Check the inventory of an explicitly linked private report.

    File/payload hashes must be verified by the archive reader before calling
    this exporter. This function checks the sheet's identity and completeness,
    not the contents of files outside the workbook.
    """
    records=list(records)
    expected=Counter((c.case,c.kind) for c in result.cases)
    actual=Counter((r['case'],r['kind']) for r in records)
    if expected!=actual or not expected or any(n!=1 for n in actual.values()) or any(not accepted(c) for c in result.cases):
        raise ValueError('Inventário do relatório vinculado incompleto ou duplicado.')
    for r in records:
        src=r['source'];ident=src['original_identity']
        if r['file']!=ident+'.json.gz' or (src['case'],src['kind'])!=(r['case'],r['kind']):
            raise ValueError('Identidade do relatório vinculado divergente.')
        for digest in (ident,src['original_sha256'],src['complement_sha256'],r['sha256'],r['payload_sha256']):
            if not isinstance(digest,str) or len(digest)!=64 or any(c not in '0123456789abcdef' for c in digest):
                raise ValueError('Hash do relatório vinculado inválido.')
    return records


def export_xlsx(r,path,config=None,*,archive_index=None):
    """Stream sheets without per-cell rescans. Overflow JSON split losslessly.

    Optional private linked archive mode: all ordinary resistant sheets remain;
    raw MEF fields and the redundant JSON audit blobs stay in their verified
    source archives. Never label this workbook as containing raw fields.
    """
    archive=_archive_report_index(r,archive_index) if archive_index is not None else None
    from openpyxl import Workbook
    from openpyxl.cell import WriteOnlyCell
    from openpyxl.styles import Font, PatternFill, Alignment
    from openpyxl.utils import get_column_letter
    wb=Workbook(write_only=True)
    # Text explicitly typed as text to prevent Excel formula injection.
    font=Font(name='Courier New',size=10); head_font=Font(name='Courier New',size=10,bold=True,color='19354B')
    fill=PatternFill('solid',fgColor='E1E9EF')
    overflow=[]
    styles={}  # Workbook-local immutable style arrays; no repeated font hashing.
    def cell(ws,v,head=False):
        if isinstance(v,(dict,list,tuple)):v=json.dumps(v,ensure_ascii=False,default=str,separators=(',',':'))
        if isinstance(v,str) and len(v)>30000:
            key=f'DETALHE-{len(overflow)+1}';overflow.append((key,v));v=key+' (ver Conteudo_longo)'
        if isinstance(v,float) and not isfinite(v):v=str(v)
        c=WriteOnlyCell(ws,value=v)
        key=(head,isinstance(v,float))
        if key not in styles:
            c.font=head_font if head else font
            if head:c.fill=fill;c.alignment=Alignment(wrap_text=True)
            if key[1]:c.number_format='0.000'
            styles[key]=c._style
        else:c._style=styles[key]
        if isinstance(v,str):c.data_type='s'
        return c
    def sheet(title,headers,rows):
        ws=None; index=0; rownum=0
        def start():
            nonlocal ws,index,rownum
            index+=1;ws=wb.create_sheet(title if index==1 else f'{title[:25]}_{index}');rownum=1
            ws.freeze_panes='A2'
            for i,h in enumerate(headers,1):ws.column_dimensions[get_column_letter(i)].width=min(52,max(15,len(str(h))+3))
            ws.append([cell(ws,h,True) for h in headers])
        start()
        for row in rows:
            if rownum>=1048576:
                ws.auto_filter.ref=f'A1:{get_column_letter(len(headers))}{rownum}';start()
            ws.append([cell(ws,v) for v in row]);rownum+=1
        if len(headers)>1:ws.auto_filter.ref=f'A1:{get_column_letter(len(headers))}{rownum}'
    from .report_language import label, value
    n=counts(r)
    sheet('Resumo',['Parâmetro','Valor'],chain([['Conjunto',r.name],['Estado',r.status],['Data do cálculo',r.calculated_at],['Método',r.method],['Limitação',LIMITATION]],((label(k),v) for k,v in n.items() if k!='raw_solved' or v or r.mesh_audit.get('continuous_pressure_evidence')),[['Aviso',w] for w in r.warnings]))
    if archive is not None:
        sheet('Ambito_arquivo',['Parâmetro','Valor'],[
            ['Âmbito','Memória resistente com arquivos privados vinculados; não contém os campos MEF brutos completos.'],
            ['Campos MEF','Contacto integral, cargas, cascas, secções e auditorias brutas nos arquivos originais/complementares.'],
            ['Contactos nesta memória','Só o ponto de deslocamento descendente máximo por placa e variante; não usar para integração de reações.'],
            ['Auditorias resistentes','Tabelas resistentes nativas; registos completos de auditoria por variante no arquivo resistente vinculado.'],
            ['Verificação','A correspondência por variante é validada pelo exportador; integridade dos arquivos validada pelo leitor privado.'],
            ['Estado','Não é aprovação regulamentar nem armadura adotada.']])
        sheet('Arquivos_privados',['Caso','Tipo','Identidade MEF original','SHA-256 original','SHA-256 complemento','Arquivo resistente','SHA-256 arquivo resistente','SHA-256 payload resistente'],
              ([v['case'],v['kind'],v['source']['original_identity'],v['source']['original_sha256'],v['source']['complement_sha256'],v['file'],v['sha256'],v['payload_sha256']] for v in archive))
    from .report_network_presentation import REFERENCE_ROWS,REFERENCE_NOTE,coverage_rows,coverage_headers,reinforcement_rows,REBAR_HEADERS,REBAR_NOTE
    sheet('Referencias',['Âmbito','Documento','Cláusula','Parâmetros / verificação'],chain(REFERENCE_ROWS,[['Nota',REFERENCE_NOTE,'','']]))
    sheet('Armaduras_propostas',REBAR_HEADERS,reinforcement_rows(r,config))
    sheet('Armaduras_nota',['Observação'],[[REBAR_NOTE]])
    sheet('Cobertura_visivel',coverage_headers(r),coverage_rows(r))
    from .variant_coverage import INVENTORY_HEADERS,result_inventory
    sheet('Inventario_variantes',INVENTORY_HEADERS,result_inventory(r)['rows'])
    if r.mesh_audit.get('continuous_pressure_evidence'):
        from .continuous_pressure_evidence import HEADERS as PRESSURE_HEADERS,evidence_rows
        sheet('Pressao_T3_auditoria',PRESSURE_HEADERS,evidence_rows(r))
    if r.mesh_audit.get('continuous_joint_evidence'):
        from .continuous_joint_evidence import HEADERS as JOINT_HEADERS,evidence_rows
        sheet('Ligacoes_T3_auditoria',JOINT_HEADERS,evidence_rows(r))
        if r.mesh_audit['continuous_joint_evidence'].get('conforming_expected'):
            from .continuous_joint_evidence import CONFORMING_HEADERS,conforming_rows
            sheet('Cortes_T3_conformes',CONFORMING_HEADERS,conforming_rows(r))
            from .continuous_stm_reference import HEADERS as STM_HEADERS,PORT_HEADERS as STM_PORT_HEADERS,LOAD_HEADERS as STM_LOAD_HEADERS,summary_rows as stm_rows,port_rows as stm_ports,load_rows as stm_loads
            sheet('T3_STM_referencia',STM_HEADERS,stm_rows(r))
            sheet('T3_STM_terminais',STM_PORT_HEADERS,stm_ports(r))
            sheet('T3_STM_acoes_exteriores',STM_LOAD_HEADERS,stm_loads(r))
    if r.mesh_audit.get('continuous_biaxial_trials'):
        from .continuous_biaxial_evidence import HEADERS as BIA_XLS_HEADERS,CASE_HEADERS as BIA_CASE_HEADERS,summary_rows,case_rows
        sheet('T3_NMM_triagem',BIA_XLS_HEADERS,summary_rows(r))
        sheet('T3_NMM_casos',BIA_CASE_HEADERS,case_rows(r))
    if r.mesh_audit.get('continuous_interaction_trials'):
        from .continuous_interaction_evidence import HEADERS as INT_HEADERS,CASE_HEADERS as INT_CASE_HEADERS,summary_rows,case_rows
        sheet('T3_NMVT_triagem',INT_HEADERS,summary_rows(r))
        sheet('T3_NMVT_casos',INT_CASE_HEADERS,case_rows(r))
    if r.mesh_audit.get('continuous_bond_trials'):
        from .continuous_bond_evidence import HEADERS as BOND_HEADERS,BAR_HEADERS,GAP_HEADERS,summary_rows,bar_rows,gap_rows
        sheet('T3_Amarracao',BOND_HEADERS,summary_rows(r))
        sheet('T3_Amarracao_varoes',BAR_HEADERS,bar_rows(r))
        sheet('T3_Interferencias',GAP_HEADERS,gap_rows(r))
    if r.mesh_audit.get('action_reference'):
        from .action_reference import REFERENCE_HEADERS,reference_rows
        sheet('Alturas_acoes',REFERENCE_HEADERS,reference_rows(r))
    if r.mesh_audit.get('review_overview'):
        from .review_overview import HEADERS as REVIEW_HEADERS
        a=r.mesh_audit['review_overview']
        sheet('Prioridades_dados',['Área','Estado','Ação necessária'],a['inputs'])
        sheet('Prioridades_calculo',REVIEW_HEADERS,a['checks'])
        sheet('Prioridades_nota',['Observação'],[[a['scope']]])
    from .review_overview import CANDIDATE_HEADERS,candidate_search_rows
    search=list(candidate_search_rows(r))
    if search:sheet('Pesquisa_armaduras',CANDIDATE_HEADERS,search)
    if r.mesh_audit.get('plate_field_coverage'):
        from .plate_field_coverage import HEADERS as PLATE_FIELD_HEADERS,report_rows
        sheet('Campos_placas_fisicas',PLATE_FIELD_HEADERS,report_rows(r))
    if r.mesh_audit.get('concrete_overlap'):
        from .model_overlap import overlap_summary,overlap_rows,OVERLAP_HEADERS
        a=r.mesh_audit['concrete_overlap']
        sheet('Sobreposicao_resumo',['Parâmetro','Valor'],overlap_summary(a))
        sheet('Sobreposicao_vigas',OVERLAP_HEADERS,overlap_rows(a))
    if r.mesh_audit.get('overlap_energy'):
        audit=r.mesh_audit['overlap_energy'];fields=('case','kind','status','nominal_energy_kNm','overlap_energy_kNm','overlap_fraction','reason')
        sheet('Energia_sobreposicao',list(fields),([v.get(k) for k in fields] for v in audit['cases']))
        sheet('Energia_ambito',['Observação'],[[audit['scope']]])
    if r.mesh_audit:
        a=r.mesh_audit
        sheet('Malha_efetiva',['Parâmetro','Valor'],[[k,v] for k,v in a.items() if k not in ('attempts','strip_conformity_plan','candidate_cage','cage_search','physical_cut_manifest','normal_patch_audit','concrete_overlap','review_overview','overlap_energy','action_reference','individual_design')])
        sheet('Malha_tentativas',['nx','ny','Estado','Nós','Elementos','Diagnóstico'],
              ([v.get(k) for k in ('nx','ny','status','nodes','elements','reason')] for v in a.get('attempts',[])))
    if r.mesh_audit.get('strip_conformity_plan'):
        fields=('member','physical_element','id','status','reason','target_area_m2')
        sheet('Malha_faixas',list(fields),([v.get(k) for k in fields] for v in r.mesh_audit['strip_conformity_plan']))
    if r.mesh_audit.get('normal_patch_audit'):
        from .local_mesh_evidence import PATCH_HEADERS,patch_rows
        sheet('Refinamento_normal',list(PATCH_HEADERS),patch_rows(r))
    if config:
        sheet('Configuracao',['Campo','Valor'],config.items())
    pads,beams=envelopes(r)
    def rows_dict(title,records,base=()):
        # Scan keys once; rows are not duplicated in memory.
        keys=list(base);seen=set(keys)
        for record in records():
            for key in record:
                if key not in seen:seen.add(key);keys.append(key)
        if keys:sheet(title,keys,([record.get(k) for k in keys] for record in records()))
    rows_dict('Envolvente_sapatas',lambda:iter(pads),('name',))
    rows_dict('Envolvente_vigas',lambda:iter(beams),('name',))
    if any(c.horizontal_audit.get('geo_checks') for c in r.cases):
        rows_dict('GEO_ELS',lambda:({'caso':c.case,**v} for c in r.cases for v in c.horizontal_audit.get('geo_checks',[])),('caso','element','check','status'))
    if any(c.horizontal_audit.get('beam_interaction_reserve') for c in r.cases):
        rows_dict('EC2_interacao_vigas',lambda:({'caso':c.case,**v} for c in r.cases for v in c.horizontal_audit.get('beam_interaction_reserve',[])),('caso','element','section','status'))
    if any(c.horizontal_audit.get('ec2_candidate_checks') for c in r.cases):
        rows_dict('EC2_comparacoes',lambda:({'caso':c.case,**v} for c in r.cases for v in c.horizontal_audit.get('ec2_candidate_checks',[])),('caso','element','check','status'))
    from .punching_beta import BETA_AUDIT_HEADERS,beta_audit_rows
    beta_rows=list(beta_audit_rows(r))
    if beta_rows:sheet('Puncoamento_beta',BETA_AUDIT_HEADERS,beta_rows)
    if any(c.horizontal_audit.get('punching_details') for c in r.cases):
        rows_dict('Puncoamento_perimetros',lambda:({'caso':c.case,'elemento':v['element'],'no':v['node'],'d_mm':v['d_mm'],'rho':v['rho'],'bordo':v['edge'],'interferencia':v['interference'],**p} for c in r.cases for v in c.horizontal_audit.get('punching_details',[]) for p in v['perimeters']),('caso','elemento','no','a_m'))
    if any(c.horizontal_audit.get('ec7_sliding_screen',{}).get('combined_interaction') for c in r.cases):
        rows_dict('Atrito_interacao',lambda:({'caso':c.case,**c.horizontal_audit['ec7_sliding_screen']['combined_interaction']} for c in r.cases if c.horizontal_audit.get('ec7_sliding_screen',{}).get('combined_interaction')),('caso','status'))
    if any(v.get('section','').startswith('Punçoamento —') for v in r.design_screen):
        rows_dict('Puncoamento_armadura',lambda:({k:x for k,x in v.items() if k not in ('rings','perimeter_checks','anchorage_checks')} for v in r.design_screen if v.get('section','').startswith('Punçoamento —')),('element','node','status'))
    if any(c.horizontal_audit.get('punching_d_regions') for c in r.cases):
        rows_dict('Regioes_D_puncoamento',lambda:({'case':c.case,**v} for c in r.cases for v in c.horizontal_audit.get('punching_d_regions',[])),('case','element','node','status'))
    if any(c.horizontal_audit.get('punching_reinforced_checks') for c in r.cases):
        rows_dict('Puncoamento_reforcado',lambda:(v for c in r.cases for v in c.horizontal_audit.get('punching_reinforced_checks',[])),('case','element','node','a_m','status'))
    if any(v.get('anchorage_checks') for v in r.design_screen):
        rows_dict('Puncoamento_amarracao',lambda:({'element':v['element'],'node':v['node'],**g} for v in r.design_screen for g in v.get('anchorage_checks',[])),('element','node','ring','leg1','status'))
    if any(v.get('rings') for v in r.design_screen):
        rows_dict('Puncoamento_fiadas',lambda:({'element':v['element'],'node':v['node'],'diameter_mm':v['diameter_mm'],'sr_mm':v['sr_mm'],'fiada':i+1,**{k:x for k,x in ring.items() if k!='coordinates_local_m'}} for v in r.design_screen for i,ring in enumerate(v.get('rings',[]))),('element','node','fiada'))
        def punching_legs():
            for v in r.design_screen:
                if not v.get('rings'):continue
                angle=radians(v['local_angle_deg']);c,s=cos(angle),sin(angle);ox,oy=v['local_origin_m']
                for i,ring in enumerate(v['rings'],1):
                    for j,(x,y) in enumerate(ring['coordinates_local_m'],1):
                        yield dict(element=v['element'],node=v['node'],fiada=i,ramo=j,x_m=ox+c*x-s*y,y_m=oy+s*x+c*y)
        rows_dict('Puncoamento_ramos',punching_legs,('element','node','fiada','ramo','x_m','y_m'))
    if any(c.horizontal_audit.get('residual_shear_checks') for c in r.cases):
        rows_dict('Corte_residual_EC2',lambda:(v for c in r.cases for v in c.horizontal_audit.get('residual_shear_checks',[])),('case','element','physical_element','support_node','station','VEd_kN','VRdc_min_reference_kN','comparison_ratio','comparison','scope_status','status','reason'))
    if 'physical_cut_manifest' in r.mesh_audit:
        from .cut_evidence import export_coverage
        rows_dict('Cobertura_cortes_fisicos',lambda:export_coverage(r),('caso','tipo','estado_caso','previstos','registados','estacoes_por_definir','diagnostico','quantidade'))
        rows_dict('Cortes_definicao_pendente',lambda:iter(r.mesh_audit['physical_cut_manifest'].get('unresolved',[])),('member','physical_element','cut_reason_title','cut_next_action'))
    if r.mesh_audit.get('physical_cut_manifest',{}).get('stations') or any(c.horizontal_audit.get('physical_plate_cuts') for c in r.cases):
        from .physical_plate_cuts import export_rows
        rows_dict('Cortes_integrais_placa',lambda:export_rows(r),('caso','elemento','placa_fisica','corte','estado'))
        from .physical_plate_cuts import export_discrete_partition_rows
        if any(v.get('element_partition_6d') for c in r.cases for v in c.horizontal_audit.get('physical_plate_cuts',[])):
            rows_dict('Cortes_discretos_NMV',lambda:export_discrete_partition_rows(r),('caso','elemento','placa_fisica','corte','estado'))
    if any(c.horizontal_audit.get('discrete_strip_patches') for c in r.cases):
        from .discrete_strip_patch import export_rows as patch_rows
        rows_dict('Volumes_discretos',lambda:patch_rows(r),('caso','member','physical_element','id','status'))
        rows_dict('Volumes_fluxos_nodais',lambda:({'caso':c.case,'member':v['member'],'id':v['id'],**n} for c in r.cases for v in c.horizontal_audit.get('discrete_strip_patches',[]) for n in v.get('boundary_nodal',[])),('caso','member','id','node'))
    if any(c.horizontal_audit.get('complementary_partitions') for c in r.cases):
        from .partition_audit import export_rows as partition_rows
        rows_dict('Particoes_complementares',lambda:partition_rows(r),('caso','member','physical_element','id','status'))
    if any(p.get('local_trace') for c in r.cases for p in c.horizontal_audit.get('complementary_partitions',[])):
        from .section_trace import export_rows as trace_rows
        rows_dict('Tracos_locais',lambda:trace_rows(r),('caso','member','physical_element','id','status'))
        from .section_nm import export_rows as nm_rows
        rows_dict('Tracos_NM',lambda:nm_rows(r),('caso','member','id','status'))
    if r.mesh_audit.get('strip_conformity_plan'):
        from .discrete_strip_patch import head_rows
        rows_dict('Faixas_cabeca_intervalos',lambda:head_rows(r),('caso','member','physical_element','id','status','component'))
    if any(v.get('local_strip') for c in r.cases for v in c.horizontal_audit.get('physical_plate_cuts',[])):
        from .local_strip_balance import export_rows as strip_rows, export_edges
        rows_dict('Faixas_locais',lambda:strip_rows(r),('caso','elemento','placa_fisica','corte','status'))
        rows_dict('Faixas_fluxos_fronteira',lambda:export_edges(r),('caso','elemento','placa_fisica','corte','fronteira'))
    if any(v.get('console_stm',{}).get('compression') for c in r.cases for v in c.horizontal_audit.get('independent_sections',{}).get('sections',[])):
        from .console_stm import export_compression_rows
        rows_dict('Regioes_D_compressao',lambda:export_compression_rows(r),('caso','elemento','corte','face','status'))
    if any(c.horizontal_audit.get('independent_sections') for c in r.cases):
        for key,title in [('sections','Consolas_cortes_fisicos'),('anchorage','Consolas_amarracao'),('upper_anchorage','Consolas_amarracao_sup')]:
            rows_dict(title,lambda key=key:({'caso':c.case,**v} for c in r.cases for v in c.horizontal_audit.get('independent_sections',{}).get(key,[])),('caso','element','status'))
        if any(v.get('bend90') for c in r.cases for v in c.horizontal_audit.get('independent_sections',{}).get('anchorage',[])):
            rows_dict('Consolas_dobras',lambda:({'caso':c.case,'element':v['element'],'axis':v['axis'],'side':v['side'],**v['bend90']} for c in r.cases for v in c.horizontal_audit.get('independent_sections',{}).get('anchorage',[]) if v.get('bend90')),('caso','element','axis','side'))
        rows_dict('Consolas_equilibrio',lambda:({'caso':c.case,'scope':a.get('scope'),'reason':a.get('reason'),**a.get('balance',{})} for c in r.cases if (a:=c.horizontal_audit.get('independent_sections'))),('caso','scope','reason'))
    if any(v.get('console_stm') for c in r.cases for v in c.horizontal_audit.get('independent_sections',{}).get('sections',[])):
        rows_dict('Regioes_D_consolas',lambda:({'caso':c.case,'elemento':v['element'],'face':v['id'],**v['console_stm']} for c in r.cases for v in c.horizontal_audit.get('independent_sections',{}).get('sections',[]) if v.get('console_stm')),('caso','elemento','face','status'))
    if (cage:=r.mesh_audit.get('candidate_cage')):
        rows_dict('Gaiola_candidata',lambda:(cage_summary(cage),),('status','bars','bent_ends'))
        rows_dict('Gaiola_conflitos',lambda:iter(cage.get('clashes',[])+cage.get('uncertain',[])),('bar_A','bar_B','reason'))
    if (search:=r.mesh_audit.get('cage_search')):
        rows_dict('Gaiola_procura',lambda:(cage_search_rows(search),),('status','trials','best_clashes','best_uncertain'))
        rows_dict('Gaiola_alternativa_eixos',lambda:cage_layout_rows(search.get('best',{})),('axis','face','bar_index'))
        rows_dict('Gaiola_alternativa_dobras',lambda:iter(search.get('details',[])+search.get('individual_details',[])),('axis','side','bar_index','setback_mm'))
        rows_dict('Gaiola_alternativa_conflitos',lambda:iter(search.get('best',{}).get('clashes',[])+search.get('best',{}).get('uncertain',[])),('bar_A','bar_B','reason'))
    if r.mesh_audit.get('independent_bend_envelope'):
        rows_dict('Consolas_dobra_comum',lambda:iter(r.mesh_audit['independent_bend_envelope']),('element','axis','side','complete'))
    from .native_review import report_tables as native_review_tables
    for i,(_,headers,rows) in enumerate(native_review_tables(r),1):
        sheet(f'T3_revisao_{i}',headers,rows)
    from .peak_mechanics import tables as peak_tables
    for (title,headers,rows),sheetname in zip(peak_tables(r),('Picos_localizacao','Picos_transferencia','Picos_cortes','Picos_equilibrio','Picos_limites')):
        sheet(sheetname,headers,rows)
    from .simple_joint_scope import HEADERS as SIMPLE_JOINT_HEADERS,rows as simple_joint_rows
    if r.mesh_audit.get('simple_joint_scope'):sheet('Amarracao_reta_ambito',SIMPLE_JOINT_HEADERS,list(simple_joint_rows(r)))
    from .peak_joint_evidence import tables as joint_tables
    for (title,headers,rows),sheetname in zip(joint_tables(r),('Ligacoes_balanco','Ligacoes_entradas','Ligacoes_amarracao','Ligacoes_dobras','Ligacoes_interferencias','Ligacoes_ambito','Ligacoes_pesquisa_dobras','Ligacoes_hipotese_dobras')):
        sheet(sheetname,headers,rows)
    if r.mesh_audit.get('individual_design'):
        from .individual_reports import tables as individual_tables
        extra_sheets={
            'Zonas comuns — alternativas de gaiola, não adotadas':'Comuns_gaiolas',
            'Zonas comuns — continuidade de grelhas por demonstrar':'Comuns_continuidade',
            'Zonas comuns — comparações RAW e N–M amostral':'Comuns_comparacoes',
            'Zonas comuns — auditoria indisponível':'Comuns_indisponivel',
            'Placas nominais — síntese N–M amostral e ELS RAW':'Placas_NM_sintese',
            'Placas nominais — N–M amostral por variante':'Placas_NM_amostral',
            'Placas nominais — auditoria N–M indisponível':'Placas_NM_indisponivel',
            'Placas — síntese N–M integral e ELS direto':'Placas_NM_ELS_integral',
            'Placas — N–M direto ELU, todos os pontos':'Placas_NM_ELU_campo',
            'Placas — ELS direto N–M, todos os pontos':'Placas_ELS_campo',
            'Placas — cobertura N–M e ELS direto':'Placas_NM_ELS_cobertura',
            'Placas — interação concomitante N–M 6D':'Placas_NM_6D_campo',
            'Placas — cobertura interação 6D':'Placas_NM_6D_cobertura',
            'Placas — auditoria integral N–M/ELS indisponível':'Placas_NM_ELS_indisponivel',
            'Placas — interação concomitante N–M–V 8D':'Placas_NMV_8D_campo',
            'Placas — cobertura interação 8D':'Placas_NMV_8D_cobertura',
            'Pormenorização — trajetórias de base':'Porm_base',
            'Pormenorização — ordem alternativa das camadas':'Porm_ordem_camadas',
            'Pormenorização — reforços':'Porm_reforcos',
            'Pormenorização — interferências':'Porm_interferencias',
            'Pormenorização — interfaces':'Porm_interfaces',
            'Pormenorização — extremos de vigas':'Porm_vigas',
            'Pormenorização — amarração física de vigas':'Porm_amarracao_vigas',
            'Pormenorização — conflitos de amarração':'Porm_conflitos_amarracao',
            'Pormenorização — amarração nos cortes':'Porm_cortes',
            'Pormenorização — indisponível':'Porm_indisponivel',
        }
        base_sheets=('Placas_individuais','Reforcos_RAW','Zonas_comuns','Cobertura_individual','Vigas_quatro_faces','P99_por_caso','Zonas_comuns_RAW')
        for i,(title,headers,rows) in enumerate(individual_tables(r)):
            sheet(base_sheets[i] if i<len(base_sheets) else extra_sheets[title],headers,rows)
    rows_dict('Candidatos_EC2',lambda:({k:x for k,x in v.items() if k not in ('rings','perimeter_checks','anchorage_checks')} for v in r.design_screen),('element','section','status'))
    sheet('Combinacoes',HEADERS,([row[k] for k in HEADERS] for row in case_summary_rows(r)))
    sheet('Totais',['Caso','Tipo','Estado','N aplicado (kN)','R solo (kN)','Residual N (kN)','Residual Mx (kNm)','Residual My (kNm)','Iterações'],([c.case,c.kind,c.status,c.total_down_kN,c.total_up_kN,c.residual_N_kN,c.residual_Mx_kNm,c.residual_My_kNm,c.iterations] for c in r.cases))
    def items(field):
        for c in r.cases:
            for i,row in enumerate(getattr(c,field) or []):
                if not isinstance(row,dict):row=asdict(row)
                yield {'caso':c.case,'tipo':c.kind,'estado_caso':c.status,'indice':i+1,**row}
    def beam_rows():
        for c in r.cases:
            for b in c.beam_actions:
                for end in ('A','B'):
                    yield {'caso':c.case,'tipo':c.kind,'estado_caso':c.status,'extremo':end,
                        **{k:v for k,v in b.items() if k not in ('end_A','end_B')},
                        **dict(zip(('N_kN','Vy_kN','Vz_kN','T_kNm','My_kNm','Mz_kNm'),b.get('end_'+end,[])))}
    rows_dict('Vigas',beam_rows,('caso','tipo','estado_caso','extremo','name'))
    def span_rows():
        for c in r.cases:
            for b in c.beam_actions:
                for section in b.get('span_sections',[]):
                    yield dict(caso=c.case,tipo=c.kind,name=b['name'],x_m=section['x_m'],section=section['section'],uniform_weight_kN_m=b['uniform_weight_kN_m'],**dict(zip(('N_kN','Vy_kN','Vz_kN','T_kNm','My_kNm','Mz_kNm'),section['actions'])))
    rows_dict('Vigas_seccoes',span_rows,('caso','tipo','name','x_m','section'))
    for field,title in [('pads','Sapatas'),('contact_points','Contacto'),('applied_loads','Cargas'),('plate_elements','Placas'),('plate_sections','Seccoes'),('rib_profiles','Nervuras'),('rib_plate_pairs','Placa_nervura'),('subdomain_balance','Subdominios'),('conforming_cuts','Cortes_conformes'),('physical_section_audit','Seccoes_fisicas'),('local_control_volumes','Volumes_locais')]:
        if archive is not None and field in ('applied_loads','plate_elements','plate_sections'):
            continue
        if archive is not None and field=='contact_points':
            def governing_contacts():
                for c in r.cases:
                    maxima={}
                    from .network_summary import maximum_downward_by_pad
                    valid=maximum_downward_by_pad(c)
                    for i,v in enumerate(c.contact_points,1):
                        n=v.get('pad')
                        if n not in valid:continue
                        if n not in maxima or float(v['displacement_Z_mm'])<float(maxima[n][1]['displacement_Z_mm']):maxima[n]=(i,v)
                    for i,v in maxima.values():yield {'caso':c.case,'tipo':c.kind,'estado_caso':c.status,'indice':i,**v}
            rows_dict('Contacto_governante',governing_contacts,('caso','tipo','estado_caso','indice'))
            continue
        if config and config.get('report_condensed'):
            title={'Contacto':'Contacto_governante','Placas':'Placas_governantes'}.get(title,title)
        rows_dict(title,lambda field=field:items(field),('caso','tipo','estado_caso','indice'))
    if archive is None:
        sheet('Auditorias',['Caso','Tipo','Estado','Auditoria','Valor'],([c.case,c.kind,c.status,k,getattr(c,k)] for c in r.cases for k in ('horizontal_audit','nodal_equilibrium','plate_warning') if getattr(c,k)))
    else:
        sheet('Auditorias',['Caso','Tipo','Estado','Auditoria','Arquivo'],([v['case'],v['kind'],'VERIFICAR','Registos resistentes completos — verificar SHA-256',v['file']] for v in archive))
    if r.union_audit:sheet('Uniao_placas',['Registo'],([row] for row in r.union_audit))
    if overflow:sheet('Conteudo_longo',['Referência','Parte','Texto'],([key,i//30000+1,v[i:i+30000]] for key,v in overflow for i in range(0,len(v),30000)))
    dest=Path(path).resolve()
    with TemporaryDirectory(prefix='footings_network_',dir=dest.parent) as tmp:
        out=Path(tmp)/'memoria.xlsx';wb.save(out);os.replace(out,dest)
