"""Editorial network presentation; no new mechanical or regulatory evidence."""
from collections import Counter
from math import cos,sin,radians,isfinite

EC2='NP EN 1992-1-1:2010 + A1:2019; NA PT'
EC7='NP EN 1997-1:2010 + A1:2016 + Errata 1:2019; NA PT'
REFERENCE_ROWS=(
    ('Materiais e valores de cálculo',EC2,'3.1.6; 3.2.7','fcd, fctd, fyd; valores de entrada e coeficientes parciais'),
    ('Resistência das secções',EC2,'6.1–6.4','Flexão, corte, torção, punçoamento'),
    ('Regiões de descontinuidade',EC2,'6.5','Escoras, tirantes e nós'),
    ('Estados limites de serviço',EC2,'7.2; 7.3.4','Tensões e largura de fendas'),
    ('Pormenorização',EC2,'8.3–8.4; 9.8.2','Mandris, amarração, armadura de sapatas'),
    ('Abordagem de Cálculo 1',EC7,'2.4.7.3.4.2; Quadros A.3–A.5','A1+M1+R1 e A2+M2+R1; origem das combinações'),
    ('Resistência geotécnica',EC7,'6.5.2–6.5.3','Capacidade resistente e deslizamento'),
    ('Serviço geotécnico',EC7,'6.6.1–6.6.2','Assentamentos e critérios de serviço do projeto'),
)
REFERENCE_NOTE='Índice de referência, não certificado de conformidade. Consultar o estado e as evidências de cada verificação. Limites de pressão e assentamento são dados do projeto; tolerâncias MEF são critérios internos.'


def coverage_headers(result):
    from .continuous_pressure_evidence import raw_solved
    base=['Tipo','Total','Aceites numericamente','Rejeitadas','Bloqueadas']
    if result.mesh_audit.get('continuous_pressure_evidence') or any(raw_solved(c) for c in result.cases):base.append('T3 em bruto')
    return base+['Sem resposta']


def coverage_rows(result):
    from .network_export import accepted
    from .continuous_pressure_evidence import raw_solved
    groups={}
    for c in result.cases:
        group=groups.setdefault(str(c.kind),Counter())
        group['total']+=1
        group['accepted' if accepted(c) else 'blocked' if c.status=='BLOQUEADO' else 'rejected' if c.status=='NÃO OK' else 'raw_solved' if raw_solved(c) else 'without']+=1
    show_raw='T3 em bruto' in coverage_headers(result)
    return [[kind,v['total'],v['accepted'],v['rejected'],v['blocked']]+([v['raw_solved']] if show_raw else [])+[v['without']] for kind,v in sorted(groups.items())]


def display_name(name):
    """The stable catalogue identifier is not part of the engineering title."""
    import re
    match=re.fullmatch(r'(.*?) \[([0-9a-f]{10})\]',str(name))
    return (match.group(1),match.group(2)) if match else (str(name),'')


def report_config(config,project):
    """Visual-only snapshot from the same registered physical geometry.

    Confirmed supports are drawn at imported global coordinates; segmented
    walls are transformed exactly as in the main cadastral plan. Never infer
    a column from a point reaction or create missing dimensions.
    """
    from copy import deepcopy
    from dataclasses import asdict
    from types import SimpleNamespace
    from .site_plan_geometry import plan_point
    from .wall_geometry import wall_rectangle
    cfg=deepcopy(config); coords=project.node_coordinates
    cfg["report_materials"]=asdict(project.materials)
    cfg["report_soil"]=asdict(project.soil)
    cfg["report_project_name"]=project.project_name
    names={m['name'] for m in cfg.get('members',[])}
    pillars=[];walls=[];warnings=[];seen=set()
    def column(entry,node,b,l,shape,point=None):
        node=str(node)
        if node in seen:return
        try:
            if point is None:
                c=coords[node];point=(float(c['x']),float(c['y']))
            x,y=map(float,point);b=float(b);l=float(l)
            if not all(isfinite(v) for v in (x,y,b,l)) or min(b,l)<=0 or shape not in ('rectangular','circular'):raise ValueError('secção inválida')
        except (ValueError,TypeError,KeyError):
            warnings.append(f'{entry}: pilar {node} sem geometria confirmada.');return
        seen.add(node);pillars.append(dict(foundation=entry,node=node,x=x,y=y,b=b,l=l,shape=shape))
    for e in project.foundation_registry:
        name=e['name'];kind=e['kind']
        if name not in names or kind not in ('isolated','combined','strip','core'):continue
        if kind=='isolated':
            g=e['geometry'];column(name,e['nodes'][0],g['bx'],g['ly'],g.get('column_shape','rectangular'));continue
        ext=e['extended']
        for p in ext.get('supports',[]):
            node=str(p.get('node',''));point=None if node in coords else plan_point(e,coords,p['x'],p['y'])
            column(name,node,p['bx'],p['ly'],p.get('shape','rectangular'),point)
        for p in e.get('confirmed_point_supports',[]):
            if p.get('confirmed_independent') is True:column(name,p['node'],p['bx'],p['ly'],p.get('shape','rectangular'))
        for wall in ext.get('walls',[]):
            try:
                points=[plan_point(e,coords,x,y) for x,y in wall_rectangle(SimpleNamespace(**wall))]
                walls.append(dict(foundation=name,source=wall.get('source_id',''),points=points))
            except (ValueError,TypeError,KeyError):warnings.append(f'{name}: troço de parede não representado por geometria insuficiente.')
        if kind in ('strip','core') and not ext.get('walls'):
            warnings.append(f'{name}: sem troços explícitos de parede para desenho.')
    for p in cfg.get('supplemental_nodal_loads',[]):
        if all(k in p for k in ('node','bx','ly','shape')):column(p.get('foundation',''),p['node'],p['bx'],p['ly'],p['shape'])
        else:warnings.append('Apoio adicional sem secção explícita; não representado como pilar.')
    cfg['report_supports']=dict(pillars=pillars,walls=walls,warnings=warnings)
    return cfg


def reinforcement_rows(result,config=None):
    """Never promote a diagnostic candidate to an adopted cage."""
    rows=[];seen=set()
    for v in result.design_screen:
        n=v.get('element','');sec=v.get('section','');seen.add(n)
        punching=sec.startswith('Punçoamento')
        unit='mm²' if sec.startswith('Viga') else 'mm²/m'
        a=v.get('As_required');b=v.get('As_provided')
        if v.get('base_candidate'):
            a=v['base_candidate']['As_required_mm2_m'];b=v['base_candidate']['As_mm2_m']
        if v.get('beam_face_counts') is not None:b=v.get('As_total_mm2')
        def area(x):return '—' if x is None else f'{float(x):.1f}'.replace('.',',')
        proposal=v.get('bars') or 'Sem proposta calculada'
        trans=v.get('stirrups') or (proposal if punching else '—')
        if v.get('local_zones'):proposal+=f"; {len(v['local_zones'])} zona(s) de reforço por verificar"
        if punching:proposal='—'
        if v.get('Asl_torsion_additional_required_mm2') is not None:
            trans+=f"; Asl,T adicional req. {area(v['Asl_torsion_additional_required_mm2'])} mm²"
        state=str(v.get('status','POR VERIFICAR'))
        from .review_overview import candidate_label
        if v.get('candidate_search_state'):
            state+='; '+candidate_label(v['candidate_search_state'])
            if sec.startswith('Viga') and v['candidate_search_state'] in ('SEM_CANDIDATO_COMUM','ERRO_PESQUISA'):
                proposal='Sem candidato comum (dados separados apenas diagnósticos)'
                trans='—'
        if v.get('complete') is False:state+='; cobertura incompleta'
        u=v.get('screen_utilization')
        if isinstance(u,(int,float)) and isfinite(u):state+=f'; util. {u:.2f}'.replace('.',',')
        steel=f'{area(a)} / {area(b)} {unit}' if not punching else 'Consultar fiadas e perímetros'
        if sec.startswith('Viga') and v.get('candidate_search_state') in ('SEM_CANDIDATO_COMUM','ERRO_PESQUISA'):
            steel='Valores separados: consultar diagnóstico'
        rows.append([n,sec,proposal,trans,steel,state,'Não adotada'])
    for n in [m.get('name') for m in (config or {}).get('members',[])]+[b.get('name') for b in (config or {}).get('beams',[])]:
        if n and n not in seen:rows.append([n,'—','Sem proposta calculada','—','—','Por verificar','Não definida'])
    return rows

REBAR_HEADERS=['Elemento','Zona / direção','Proposta longitudinal','Estribos / punçoamento','As necessária / proposta','Estado da proposta','Adoção']
REBAR_NOTE='As armaduras apresentadas são propostas de triagem ou disposições de ensaio. Não existe uma adoção resistente definitiva neste modelo de rede. Verificar secções físicas, interação, fendilhação, amarração, regiões D e cobertura. EC2 §§6.1–6.5, 7.3.4, 8.3–8.4 e 9.8.2.'


def summary_tables(result,config=None):
    from .network_export import envelopes,counts,LIMITATION
    n=counts(result);pads,beams=envelopes(result)
    name,token=display_name(result.name)
    yield 'Estado e âmbito', ['Parâmetro','Valor'], [['Conjunto',name],['Referência interna do conjunto',token or '—'],['Estado',result.status],['Método',result.method],['Variantes apresentadas',n['total']],['Limitação',LIMITATION]]
    if config and config.get('report_materials'):
        m=config['report_materials']; keys=('fck','fyk','alpha_cc','gamma_c','gamma_s','crack_width_limit_mm')
        from .report_language import label
        yield 'Materiais — parâmetros de entrada', ['Parâmetro','Valor'], [[label(k),m[k]] for k in keys if k in m]
    if config and config.get('report_soil'):
        m=config['report_soil'];keys=(('sigma_adm_kpa','Pressão admissível (kPa)'),('sigma_adm_type','Base de pressão'),('settlement_limit_mm','Assentamento limite (mm)'),('differential_settlement_limit_mm','Assentamento diferencial limite (mm)'),('angular_distortion_limit_ratio','Denominador da inclinação de referência'),('q_rd_kpa','qRd (kPa; zero = não fornecido)'))
        soil_rows=[[label,m[k]] for k,label in keys if k in m]
        from .data import Soil
        from .soil_limit import is_estimated_elu,estimated_elu_note
        soil=Soil(**m)
        if is_estimated_elu(soil):
            try: note=estimated_elu_note(soil)
            except ValueError as exc: note=str(exc)
            soil_rows.append(['Resistência ELU estimada — hipótese',note])
        yield 'Terreno — parâmetros introduzidos', ['Parâmetro','Valor'], soil_rows
    if result.mesh_audit.get('action_reference'):
        from .action_reference import REFERENCE_HEADERS,reference_rows
        yield 'Alturas das ações — cotas inferidas, não confirmadas',REFERENCE_HEADERS,list(reference_rows(result))
    yield 'Cobertura das variantes apresentadas', coverage_headers(result),coverage_rows(result)
    from .variant_coverage import INVENTORY_HEADERS,result_inventory
    yield 'Inventário de variantes — cobertura numérica',INVENTORY_HEADERS,result_inventory(result)['rows']
    if result.mesh_audit.get('continuous_pressure_evidence'):
        from .continuous_pressure_evidence import HEADERS,evidence_rows
        yield 'Rede T3 — pressões de contacto em auditoria',HEADERS,list(evidence_rows(result))
    if result.mesh_audit.get('continuous_joint_evidence'):
        from .continuous_joint_evidence import HEADERS,evidence_rows
        yield 'Rede T3 — ligações físicas em auditoria',HEADERS,list(evidence_rows(result))
        if result.mesh_audit['continuous_joint_evidence'].get('conforming_expected'):
            from .continuous_joint_evidence import CONFORMING_HEADERS,conforming_rows
            yield 'Rede T3 — resultantes de cortes conformes (sem aprovação resistente)',CONFORMING_HEADERS,list(conforming_rows(result))
            from .continuous_stm_reference import HEADERS,PORT_HEADERS,LOAD_HEADERS,summary_rows,port_rows,load_rows
            yield 'Rede T3 — referência para escoras e tirantes (não qualificada)',HEADERS,list(summary_rows(result))
            yield 'Rede T3 — torsor individual dos terminais STM',PORT_HEADERS,list(port_rows(result))
            yield 'Rede T3 — ações aplicadas e contacto separados',LOAD_HEADERS,list(load_rows(result))
    if result.mesh_audit.get('continuous_biaxial_trials'):
        from .continuous_biaxial_evidence import HEADERS,CASE_HEADERS,summary_rows,case_rows
        yield 'Rede T3 — triagem N–My–Mz por viga (não adotada)',HEADERS,list(summary_rows(result))
        yield 'Rede T3 — ações concomitantes dos terminais',CASE_HEADERS,list(case_rows(result))
    if result.mesh_audit.get('continuous_interaction_trials'):
        from .continuous_interaction_evidence import HEADERS,CASE_HEADERS,summary_rows,case_rows
        yield 'Rede T3 — triagem conjunta N–M–V–T (não adotada)',HEADERS,list(summary_rows(result))
        yield 'Rede T3 — comparações conjuntas por terminal',CASE_HEADERS,list(case_rows(result))
    if result.mesh_audit.get('continuous_bond_trials'):
        from .continuous_bond_evidence import HEADERS,BAR_HEADERS,GAP_HEADERS,summary_rows,bar_rows,gap_rows
        yield 'Rede T3 — amarração reta desde a secção (não adotada)',HEADERS,list(summary_rows(result))
        yield 'Rede T3 — amarração por varão',BAR_HEADERS,list(bar_rows(result))
        yield 'Rede T3 — interferências de trajetos retos',GAP_HEADERS,list(gap_rows(result))
    if result.mesh_audit.get('coverage'):
        yield 'Cobertura do cadastro', ['Parâmetro','Valor'], list(result.mesh_audit['coverage'].items())
    review=result.mesh_audit.get('review_overview')
    if review:
        from .review_overview import HEADERS
        yield 'Prioridades — dados de projeto',['Área','Estado','Ação necessária'],review['inputs']
        yield 'Prioridades — comparações efetuadas',HEADERS,review['checks']
        from .review_overview import CANDIDATE_HEADERS
        if review.get('candidate_search'):yield 'Pesquisa de armaduras — estado por secção',CANDIDATE_HEADERS,review['candidate_search']
        yield 'Âmbito da síntese',['Observação'],[[review['scope']]]
    gate=result.mesh_audit.get('qualification_gate')
    if gate:
        yield 'Qualificação do modelo', ['Parâmetro','Valor'], list(gate.items())
    yield 'Sapatas — envolvente ELS aceite', ['Sapata','q máx. (kPa)','Caso q','w máx. (mm)','Caso w','Contacto (%)'], [[p['name'],p['q'],p['q_case'],p['w_max'],p['w_max_case'],100*p['contact'] if p['contact'] is not None else None] for p in pads]
    yield 'Vigas — envolvente ELU aceite, não concomitante', ['Viga','My (kNm)','Caso My','Vz (kN)','Caso Vz','T (kNm)','Caso T'], [[b['name'],b.get('My'),b.get('My_case'),b.get('Vz'),b.get('Vz_case'),b.get('T'),b.get('T_case')] for b in beams]
    yield 'Armaduras — mapa de propostas e adoção',REBAR_HEADERS,reinforcement_rows(result,config)
    if result.mesh_audit.get('individual_design'):
        from .individual_reports import summary_tables as individual_summary
        yield from individual_summary(result)
    from .native_review import report_tables as native_review_tables
    for title,headers,rows in native_review_tables(result):
        if title.endswith('âmbito'):yield title,headers,rows
    yield 'Nota sobre a adoção das armaduras',['Observação'],[[REBAR_NOTE]]
    yield 'Pressões ELS — comparação σadm', ['Caso','Fundação','Base','q (kPa)','Limite (kPa)','Utilização','Estado'], [[c.case,n,v['basis'],v['q_kPa'],v['limit_kPa'],v['ratio'],v['status']] for c in result.cases for n,v in c.horizontal_audit.get('els_pressure',{}).items()]
    yield 'Verificações GEO/ELS registadas — condicionantes', ['Caso','Fundação','Verificação','Atuante','Limite','Unidade','Estado','Referência'], [[c.case,v.get('element'),v.get('check'),v.get('effect'),v.get('limit'),v.get('unit'),v.get('status'),v.get('reference')] for c in result.cases for v in c.horizontal_audit.get('geo_checks',[]) if v.get('status')!='OK']
    yield 'Combinações — estado e diagnóstico', ['Caso','Tipo','Estado','Motivo'], [[c.case,c.kind,c.status,c.reason] for c in result.cases]
    yield 'Advertências',['Observação'],[[w] for w in result.warnings]
    yield 'Referências normativas — índice', ['Âmbito','Documento','Cláusula','Parâmetros / verificação'],list(REFERENCE_ROWS)
    yield 'Nota normativa',['Observação'],[[REFERENCE_NOTE]]


def condensed_pdf_tables(tables,result,config,profile):
    """Large project report: retain governing real rows, never synthesize actions.
    Machine-readable/HTML detail stays unfiltered. No change to calculation.
    """
    from collections import defaultdict
    def select_records(records,key,score):
        selected={}
        for r in records:
            k=key(r);v=score(r)
            if k not in selected or v>selected[k][0]:selected[k]=(v,r)
        return [v[1] for v in selected.values()]
    def comp_rows(field):
        return [(c.case,c.kind,v) for c in result.cases for v in c.horizontal_audit.get(field,[])]
    def rank(r):
        v=r[2].get('ratio');return float(v) if isinstance(v,(int,float)) and isfinite(v) else -1.
    for title,headers,rows in tables:
        if title.startswith('Cobertura do cadastro') or title.startswith('Cobertura do cálculo'):
            rows=[r for r in rows if r[0] not in ('expected_variant_ids','requested_variant_ids','missing_variant_ids','unexpected_variant_ids')]
        if title=='Estado e âmbito':
            rows=list(rows)+[['Âmbito do PDF',config.get('report_scope','Tabelas extensas condensadas; consultar dados integrais.')]]
        if title.startswith('Verificações GEO/ELS registadas') or title.startswith('GEO/ELS — comparações'):
            rr=comp_rows('geo_checks')
            # Keep each adverse/pending status; use original recorded ratio, including inverse contact limits.
            if profile=='sintese':
                rr=[r for r in rr if r[2]['status'] in ('NÃO OK','POR VERIFICAR')]
                key=lambda r:(r[2]['check'],r[2]['status'])
            else:key=lambda r:(r[2]['element'],r[2]['check'],r[2]['status'])
            rr=select_records(rr,key,rank)
            rows=[[c,v['element'],v['check'],v['effect'],v['limit'],v['unit'],v['status'],v['note']+' '+v['reference'] if title.startswith('GEO/ELS —') else v['reference']] for c,_,v in rr]
            title+=' — condicionantes'
        elif title=='Pressões ELS — comparação σadm':
            rows=select_records(rows,lambda r:r[1],lambda r:r[5]);title+=' — condicionantes'
        elif title=='EC2 — comparações dos candidatos':
            rr=select_records(comp_rows('ec2_candidate_checks'),lambda r:(r[2]['element'],r[2]['check'].split(', secção')[0],r[2]['status']),rank)
            rows=[[c,v['element'],v['check'],v['effect'],v['limit'],v['unit'],v['status'],v['note']+' '+v['reference']] for c,_,v in rr];title+=' — condicionantes'
        elif title=='Picos MEF (diagnóstico)':
            rows=select_records(rows,lambda r:(r[1],r[2]),lambda r:abs(r[7]) if isinstance(r[7],(int,float)) else -1.);title+=' — condicionantes'
        elif title=='Equilíbrio extremos de vigas':
            rows=select_records(rows,lambda r:r[1],lambda r:max(abs(v) for v in r[2:4] if isinstance(v,(int,float))) if any(isinstance(v,(int,float)) for v in r[2:4]) else -1.);title+=' — condicionantes'
        yield title,headers,rows


def plan_drawing(config,result=None,*,highlight=None):
    """Cadastral bases and beam footprints with explicitly recovered endpoints only."""
    if not config or not config.get('members'):return None
    from reportlab.graphics.shapes import Drawing, Polygon, String, Rect, Circle
    from reportlab.lib.colors import HexColor
    from .network_footprint import footprint_vertices
    polys=[]
    for member in config['members']:
        try:
            x,y,b,l=(float(member[k]) for k in ('x','y','B','L'))
            angle=radians(float(member.get('angle_deg',0)))
            if not all(isfinite(v) for v in (x,y,b,l,angle)) or min(b,l)<=0:return None
            points=footprint_vertices(member.get('footprint_local'),b,l) or [(-b/2,-l/2),(b/2,-l/2),(b/2,l/2),(-b/2,l/2)]
            pts=[(x+u*cos(angle)-v*sin(angle),y+u*sin(angle)+v*cos(angle)) for u,v in points]
            polys.append((str(member['name']),pts,x,y))
        except (ValueError,TypeError,KeyError):return None
    # Endpoint coordinates are recovered from the solver output, never guessed
    # from cadastral centres. A conflict between cases suppresses the glyph.
    from .network_plan import footprint_of_beam
    endpoints={};conflicts=set()
    if result is not None:
        for case in result.cases:
            if case.status!='VERIFICAR':continue
            for beam in case.beam_actions:
                name=beam.get('name')
                if not name or not beam.get('global_A') or not beam.get('global_B'):continue
                try:pair=tuple(tuple(map(float,beam[k]))[:2] for k in ('global_A','global_B'))
                except (ValueError,TypeError):continue
                if any(len(v)!=2 or not all(isfinite(x) for x in v) for v in pair):continue
                if name in endpoints and endpoints[name]!=pair:conflicts.add(name)
                endpoints[name]=pair
    beams=[];declared=config.get('beams',[])
    for beam in declared:
        name=beam.get('name')
        if name in conflicts or name not in endpoints:continue
        try:beams.append((name,footprint_of_beam(*endpoints[name],float(beam['b']))))
        except (ValueError,TypeError,KeyError):continue
    support_data=config.get('report_supports',{})
    walls=support_data.get('walls',[]);pillars=support_data.get('pillars',[])
    points=[pt for _,p,_,_ in polys for pt in p]+[pt for _,p in beams for pt in p]+[pt for w in walls for pt in w['points']]
    for c in pillars:points.extend([(c['x']-c['b']/2,c['y']-c['l']/2),(c['x']+c['b']/2,c['y']+c['l']/2)])
    xmin=min(x for x,y in points);xmax=max(x for x,y in points)
    ymin=min(y for x,y in points);ymax=max(y for x,y in points)
    scale=min(450/(xmax-xmin),180/(ymax-ymin)); ox=24;oy=46
    def xy(x,y):return ox+(x-xmin)*scale,oy+(y-ymin)*scale
    ink=HexColor('#233b50');d=Drawing(500,260)
    selected={highlight} if highlight else set()
    if result is not None and highlight:
        for union in result.union_audit:
            if union.get('name')==highlight:selected.update(union.get('members',[]))
    accent=HexColor('#285e93')
    for name,p in beams:d.add(Polygon([v for pt in p for v in xy(*pt)],strokeColor=accent if name in selected else ink,strokeWidth=1.5 if name in selected else .45,fillColor=HexColor('#90b7e0' if name in selected else '#9eb1c1')))
    for name,p,x,y in polys:
        d.add(Polygon([v for pt in p for v in xy(*pt)],strokeColor=accent if name in selected else ink,strokeWidth=1.5 if name in selected else .5,fillColor=HexColor('#c7ddf1' if name in selected else '#e5edf2')))
    # Same explicit stacking as the application: beams, bases, walls, pillars, labels.
    for w in walls:
        d.add(Polygon([v for pt in w['points'] for v in xy(*pt)],strokeColor=HexColor('#16736f'),strokeWidth=.45,fillColor=HexColor('#b5d9d7')))
    for c in pillars:
        a,b=xy(c['x'],c['y']);color=HexColor('#507b98')
        if c['shape']=='circular':d.add(Circle(a,b,c['b']*scale/2,fillColor=color,strokeColor=ink,strokeWidth=.55))
        else:d.add(Rect(a-c['b']*scale/2,b-c['l']*scale/2,c['b']*scale,c['l']*scale,fillColor=color,strokeColor=ink,strokeWidth=.55))
    for name,p,x,y in polys:
        a,b=xy(x,y);d.add(String(a,b+9,name[:24],fontName='Courier-Bold',fontSize=7,textAnchor='middle',fillColor=ink))
    d.add(String(12,246,('PLANTA ESQUEMÁTICA — elemento destacado: '+str(highlight)[:35]) if highlight else 'PLANTA ESQUEMÁTICA — sem armaduras',fontName='Courier-Bold',fontSize=9,fillColor=ink))
    for i,(label,color) in enumerate([('Sapatas','#e5edf2'),('Vigas','#9eb1c1'),('Paredes','#b5d9d7'),('Pilares','#507b98')]):
        xx=12+i*115;d.add(Rect(xx,30,10,7,fillColor=HexColor(color),strokeColor=ink,strokeWidth=.4));d.add(String(xx+15,30,label,fontName='Courier',fontSize=7,fillColor=ink))
    d.add(String(12,17,f'Bases: {len(polys)}; vigas: {len(beams)}/{len(declared)}; pilares: {len(pillars)}; troços de parede: {len(walls)}.',fontName='Courier',fontSize=7,fillColor=ink))
    if not support_data:d.add(String(12,6,'Geometria de apoios não disponível neste relatório.',fontName='Courier',fontSize=7,fillColor=ink))
    elif support_data.get('warnings'):d.add(String(12,6,'Existem apoios omitidos; consultar advertências do cadastro.',fontName='Courier',fontSize=7,fillColor=ink))
    return d


def plan_svg(config,result=None):
    drawing=plan_drawing(config,result)
    if drawing is None:return ''
    from reportlab.graphics import renderSVG
    raw=renderSVG.drawToString(drawing)
    return '<figure class="plan">'+raw[raw.index('<svg'):]+'</figure>'
