"""Study memorandum from actual R03C analysis arrays. Not an approved design.
Maps show a per-triangle maximum of nodal values on one explicitly named mesh
set, not a simultaneous load case or an interpolation across independent pads.
"""
from html import escape
import numpy as np
import shapely as s
from shapely.geometry import Polygon
from .r03c_quantities import pad_shape,beam_shape
from .r03c_report_details import cage_rows,face_checks,shear_checks
STATUS={'screening_only':'Triagem longitudinal satisfeita','not_demonstrated':'Triagem não demonstrada','not_assessed_missing_cage':'Sem candidato de armadura','not_assessed_missing_physical_load_patches':'Áreas de carga não definidas'}

PUBLIC='https://github.com/lutondatomalela/FootingsEC7'
MAPS=(('pressure_CAR_kPa','Pressão de contacto - ELS CAR','kPa','ELS_C'),('pressure_ELU_kPa','Pressão de contacto - ELU','kPa','ELU'),('settlement_QP_mm','Assentamento - ELS QP','mm','ELS_QP'))


def validate_maps(visuals):
    """Reject inconsistent triangle fields before rendering any map."""
    try:
        parts=visuals['parts']
        if not isinstance(parts,list) or not parts:
            raise ValueError
        for part in parts:
            xy=np.asarray(part['xy'])
            faces=np.asarray(part['faces'])
            if (xy.ndim!=2 or xy.shape[1]!=2 or xy.dtype.kind not in 'iuf'
                    or not np.isfinite(xy).all() or faces.ndim!=2 or not len(faces)
                    or faces.shape[1]!=3 or faces.dtype.kind not in 'iu'
                    or faces.min()<0 or faces.max()>=len(xy)
                    or (np.diff(np.sort(faces,axis=1),axis=1)==0).any()):
                raise ValueError
            for key,*_ in MAPS:
                v=np.asarray(part['fields'][key])
                if (v.shape!=(len(faces),) or v.dtype.kind not in 'iuf'
                        or not np.isfinite(v).all() or (v<0).any()):
                    raise ValueError
    except (TypeError,KeyError,ValueError,OverflowError) as exc:
        raise ValueError('Mapa R03C inválido. Confirme os nós, triângulos e valores por elemento.') from exc


def governing_rows(summary):
    for name,pad in summary['pads'].items():
        for (key,_,unit,_),label in zip(MAPS,('CAR','ELU','QP')):
            value=pad[key]
            yield [name,label,unit,value['value'],value.get('limit'),value.get('utilization'),
                   value.get('case'),value.get('variant'),value.get('mesh')]


def prepare_visuals(plan,analyses,regions,patches,*,mesh_label=None):
    if not analyses:raise ValueError('Missing analysis for memorandum')
    label=mesh_label if mesh_label is not None else max(analyses,key=lambda n:sum(len(c['analysis']['mesh'].faces) for c in analyses[n]['components']))
    a=analyses[label];parts=[];seen=set()
    for comp in a['components']:
        r=comp['analysis'];m=r['mesh'];xy=np.asarray(m.xy)+np.asarray(m.origin);fs=np.asarray(m.faces);u=np.asarray(r['u']).reshape(len(r['variants']),len(xy),6)
        names=set(comp['names'])
        if names&seen:raise ValueError('Duplicate physical component')
        seen.update(names);v={};kz=float(r['contact_parameters']['kz'])
        for key,title,unit,kind in MAPS:
            ix=[i for i,row in enumerate(r['variants']) if row['kind']==kind]
            if not ix:raise ValueError('Missing map load class')
            nodal=np.maximum(0,-u[ix,:,2]).max(0)*(1000 if key=='settlement_QP_mm' else kz)
            if not np.isfinite(nodal).all():raise ValueError('Nonfinite map field')
            v[key]=nodal[fs].max(1).tolist()
        parts.append(dict(xy=xy.tolist(),faces=fs.tolist(),fields=v))
    if seen!=set(plan.pads):raise ValueError('Incomplete map coverage')
    return dict(mesh_label=label,parts=parts,pads={n:dict(B=float(p['B']),L=float(p['L']),h=float(p['h']),angle_deg=float(p['angle_deg']),ks_kN_m3=float(p['ks_kN_m3']),polygon_wkt=pad_shape(p).wkt) for n,p in plan.pads.items()},beams={b['name']:dict(b=b['b'],h=b['h'],polygon_wkt=beam_shape(b).wkt) for b in plan.beams},regions={n:r.polygon.wkt for n,r in regions.items()},patches={n:[g.wkt for g in gs] for n,gs in patches.items()})


def _drawing(visuals,key=None,region=None,width=500,height=375):
    from reportlab.graphics.shapes import Drawing,Polygon as RP,Rect,String,Line
    from reportlab.lib import colors
    pads={n:s.from_wkt(v['polygon_wkt']) for n,v in visuals['pads'].items()};beams={n:s.from_wkt(v['polygon_wkt']) for n,v in visuals['beams'].items()};regs={n:s.from_wkt(w) for n,w in visuals['regions'].items()};patches=[s.from_wkt(w) for gs in visuals['patches'].values() for w in gs]
    domain=regs[region] if region is not None else s.union_all([*pads.values(),*beams.values()]);x0,y0,x1,y1=domain.bounds
    scale=min((width-46)/max(x1-x0,1e-8),(height-65)/max(y1-y0,1e-8));ox=(width-(x1-x0)*scale)/2;oy=38+(height-65-(y1-y0)*scale)/2
    def pt(x,y):return ox+(x-x0)*scale,oy+(y-y0)*scale
    dr=Drawing(width,height);ink=colors.HexColor('#253B4A');muted=colors.HexColor('#8498A3')
    def poly(g,fill,stroke,sw=.6):
        if g.is_empty:return
        if g.geom_type!='Polygon':
            for z in s.get_parts(g):
                if z.geom_type=='Polygon':poly(z,fill,stroke,sw)
            return
        dr.add(RP([p for x,y in g.exterior.coords[:-1] for p in pt(x,y)],fillColor=fill,strokeColor=stroke,strokeWidth=sw))
    def visible(g):return g if region is None else g.intersection(domain)
    if key is not None:
        vmax=max(max(v['fields'][key],default=0) for v in visuals['parts']);vmax=max(vmax,1e-12)
        palette=['#EAF1F5','#B4D3D7','#68ACB0','#367C96','#263B75','#8D3242'];cols=[colors.HexColor(x) for x in palette]
        for p in visuals['parts']:
            xy=np.asarray(p['xy'],dtype=float);fs=np.asarray(p['faces'])
            # Full maps require no polygon intersection. Transform shared nodes once.
            if region is None:
                page=np.column_stack(pt(xy[:,0],xy[:,1]))
                points=page[fs].reshape(len(fs),6).tolist()
            for i,(f,v) in enumerate(zip(fs,p['fields'][key])):
                c=cols[min(len(cols)-1,int(max(0,v)/vmax*len(cols)))]
                if region is None:
                    dr.add(RP(points[i],fillColor=c,strokeColor=c,strokeWidth=.12))
                else:
                    poly(visible(Polygon(xy[f])),c,c,.12)
        for i,col in enumerate(cols):
            x=40+i*(width-80)/len(cols);dr.add(Rect(x,10,(width-80)/len(cols),8,fillColor=col,strokeColor=None));dr.add(String(x,0,f'{i*vmax/len(cols):.1f}',fontName='Courier',fontSize=7))
        dr.add(String(width-40,0,f'{vmax:.1f}',fontName='Courier',fontSize=7,textAnchor='end'))
    else:
        for g in pads.values():poly(visible(g),colors.HexColor('#E6EDF1'),ink)
    for g in beams.values():poly(visible(g),None,muted,1)
    for g in pads.values():poly(visible(g),None,ink,1)
    for g in patches:poly(visible(g),colors.HexColor('#6F7780') if key is None else None,ink,.5)
    used=[]
    for n,g in (regs if region is None else {region:domain}).items():
        c=g.representative_point();x,y=pt(c.x,c.y)
        if any(abs(x-i)<max(30,len(n)*5) and abs(y-j)<10 for i,j in used):continue
        used.append((x,y));dr.add(Rect(x-len(n)*2.65-2,y-2,len(n)*5.3+4,10,fillColor=colors.HexColor('#F4F7F9'),strokeColor=None));dr.add(String(x,y,n,fontName='Courier-Bold',fontSize=8,fillColor=ink,textAnchor='middle'))
    if region is None:
        d=10**np.floor(np.log10((width-60)/scale/4));x,y=pt(x0,y0);y=25;dr.add(Line(x,y,x+d*scale,y,strokeColor=ink,strokeWidth=2));dr.add(String(x+d*scale/2,y+5,f'{d:g} m',fontName='Courier',fontSize=8,textAnchor='middle'))
    return dr


def _section_sketch(region,width=500,height=110):
    from reportlab.graphics.shapes import Drawing,Rect,Line,Circle,String
    from reportlab.lib import colors
    dr=Drawing(width,height);ink=colors.HexColor('#253B4A');x0,x1,y0,y1=60,width-60,18,height-12
    H=1000*region['h_m'];sy=(y1-y0)/H
    dr.add(Rect(x0,y0,x1-x0,y1-y0,fillColor=colors.HexColor('#EDF0F2'),strokeColor=ink,strokeWidth=.7))
    for face,_,phi,spacing,z,area in cage_rows(region):
        y=y0+sy*(z if face.endswith('inf') else H-z)
        if face.startswith('X'):
            dr.add(Line(x0+7,y,x1-7,y,strokeColor=ink,strokeWidth=max(1.,phi*sy)))
        else:
            for x in np.linspace(x0+14,x1-14,11):
                dr.add(Circle(x,y,max(.9,phi*sy/2),fillColor=ink,strokeColor=ink))
    dr.add(Line(x1+16,y0,x1+16,y1,strokeColor=ink))
    for y in (y0,y1):dr.add(Line(x1+10,y,x1+22,y,strokeColor=ink))
    dr.add(String(x1+24,(y0+y1)/2,f'{H:g} mm',fontName='Courier',fontSize=8))
    dr.add(String(x0,4,'Corte esquemático X: barras X em linha, barras Y em secção.',fontName='Courier',fontSize=7))
    return dr


def write_memo(data,path):
    from reportlab.lib import colors
    from reportlab.lib.pagesizes import A4,landscape
    from reportlab.lib.styles import ParagraphStyle
    from reportlab.platypus import BaseDocTemplate,PageTemplate,Frame,NextPageTemplate,Paragraph,Spacer,Table,TableStyle,PageBreak
    validate_maps(data['visuals'])
    vis=data['visuals'];summary=data['summary'];reg=data['regions'];ink=colors.HexColor('#253B4A');grey=colors.HexColor('#E9EEF0')
    doc=BaseDocTemplate(str(path),pagesize=A4,leftMargin=42,rightMargin=42,topMargin=46,bottomMargin=48,title='FootingsEC7 | Memória de estudo R03C',author=data.get('author',''))
    body=ParagraphStyle('body',fontName='Courier',fontSize=10,leading=15,textColor=ink,spaceAfter=7)
    h1=ParagraphStyle('h1',parent=body,fontName='Courier-Bold',fontSize=17,leading=21,spaceAfter=14)
    h2=ParagraphStyle('h2',parent=body,fontName='Courier-Bold',fontSize=12,leading=15,spaceBefore=10,spaceAfter=8)
    cell=ParagraphStyle('cell',parent=body,fontSize=8,leading=11,spaceAfter=0)
    story=[]
    def p(t,style=body):return Paragraph(escape(str(t)),style)
    def title(t):story.append(p(t,h1))
    def table(rows,widths=None,compact=False):
        vals=[[p('' if x is None else f'{x:.3f}' if isinstance(x,float) else x,cell) for x in row] for row in rows];t=Table(vals,colWidths=widths,repeatRows=1,hAlign='LEFT');t.setStyle(TableStyle([('BACKGROUND',(0,0),(-1,0),grey),('VALIGN',(0,0),(-1,-1),'TOP'),('LINEBELOW',(0,0),(-1,-1),.25,colors.HexColor('#D1D8DB')),('LEFTPADDING',(0,0),(-1,-1),5),('RIGHTPADDING',(0,0),(-1,-1),5),('TOPPADDING',(0,0),(-1,-1),3 if compact else 5),('BOTTOMPADDING',(0,0),(-1,-1),3 if compact else 5)]));story.extend([t,Spacer(1,10)])
    def page(t,template=None):
        if template is not None:story.append(NextPageTemplate(template))
        story.append(PageBreak());title(t)
    def count(items,singular,plural):
        return f"{len(items)} {singular if len(items)==1 else plural}"
    sizes=', '.join([count(vis['pads'],'fundação física','fundações físicas'),
                     count(reg,'região de dimensionamento','regiões de dimensionamento')])
    sizes+=' e '+count(vis['beams'],'viga de equilíbrio','vigas de equilíbrio')
    title('MEMÓRIA DE CÁLCULO');story.extend([p('Relatório de estudo | Fundações superficiais e vigas de equilíbrio',h2),p(data.get('project_name') or 'Projeto sem designação'),p('Autor: '+data.get('author','')),p('EUROCODE 2 · EUROCODE 7 | ÂMBITO R03C',h2),_drawing(vis,height=310),p(f"Sistema de fundações: {sizes}. A análise considera continuidade monolítica, redistribuição e contacto unilateral com o terreno."),p(data['scope'])]);page('01 | Bases de cálculo e síntese')
    names={'fck (MPa)':'Resistência característica do betão fck (MPa)','fyk (MPa)':'Tensão característica de cedência do aço fyk (MPa)','fcd (MPa)':'Resistência de cálculo do betão fcd (MPa)','fyd (MPa)':'Tensão de cálculo do aço fyd (MPa)','E concreto - secção (MPa)':'Módulo de elasticidade do betão (MPa)','Es (MPa)':'Módulo de elasticidade do aço (MPa)','fct (MPa)':'Resistência média à tração do betão (MPa)','sigma_c_C':'Limite tensão betão ELS-CAR (MPa)','sigma_c_QP':'Limite tensão betão ELS-QP (MPa)','sigma_s_C':'Limite tensão aço ELS-CAR (MPa)','wk_QP':'Limite largura de fendas ELS-QP (mm)'}
    table([['Parâmetro adotado','Valor']]+[[names.get(k,k),v] for k,v in data.get('parameters',{}).items()],[325,180],compact=True)
    rows=[['Grandeza','Máximo','Limite adotado','Caso / malha']]
    for k,t,unit,cl in MAPS:
        g=max((v[k] for v in summary['pads'].values()),key=lambda x:x['value']);rows.append([t,f"{g['value']:.3f} {unit}",g.get('limit'),f"{g.get('case','')} / {g.get('mesh','')}"])
    table(rows,[200,90,90,125]);story.append(p('Limites assumidos de estudo; não demonstram resistência geotécnica ou proveniência DA1.'))
    basis=data.get('action_basis',{})
    if basis.get('declared_generation_reference'):story.append(p('Origem declarada das combinações importadas: '+basis['declared_generation_reference']+' (não validada independentemente).'))
    page('02 | Implantação geral','landscape');story.append(_drawing(vis,width=740,height=365));story.append(p('Contornos cinzentos: vigas; preenchimento escuro: áreas de carga explicitamente fornecidas. Etiquetas próximas podem ser omitidas para evitar sobreposição.'))
    for i,(k,t,unit,cl) in enumerate(MAPS,3):
        page(f'{i:02} | {t}');story.extend([p(f"Malha representada: {vis['mesh_label']} | Unidade: {unit}"),_drawing(vis,key=k,width=740,height=365),p('Envolvente de máximos nodais por triângulo. As cores indicam a escala relativa da malha. A última cor pode ocorrer abaixo do limite. O quadro global abrange todas as malhas.')])
    page('06 | Quadro global de fundações','portrait');table([['Sapata','B (m)','L (m)','h (m)','Lim. CAR (kPa)','CAR (kPa)','ELU (kPa)','QP (mm)']]+[[n,*[vis['pads'][n][k] for k in ('B','L','h')],r['pressure_CAR_kPa']['limit'],*[r[k]['value'] for k,*_ in MAPS]] for n,r in summary['pads'].items()],[89,46,46,46,74,68,68,68])
    story.append(p('Valores condicionantes por fundação. A utilização compara o máximo com o limite introduzido.'))
    table([['Fundação','Classe','Unid.','Máx.','Limite','Utiliz.','Caso','Variante','Malha'],
           *governing_rows(summary)],[64,39,36,55,52,48,48,83,80],compact=True)
    for n,r in reg.items():
        page('Ficha | '+n);story.extend([p(f"Fundação física: {r['parent']} | h = {r['h_m']:.3f} m | área = {r['area_m2']:.3f} m2 | B/L físicas = {vis['pads'][r['parent']]['B']:.3f}/{vis['pads'][r['parent']]['L']:.3f} m"),_drawing(vis,region=n,height=205),p('Estado de triagem: '+STATUS.get(r['status'],r['status'])),p('Armadura selecionada para triagem: '+str(r.get('selected') or 'Nenhuma'))])
        if r.get('cage'):
            story.append(_section_sketch(r))
            rows=[['Face','Camada','Diâmetro (mm)','Esp. (mm)','z (mm)','As (mm2/m)']]+[list(v) for v in cage_rows(r)]
            table(rows,[79,56,94,83,83,110]);story.append(p('z: distância do eixo do varão à face. Disposição candidata; não constitui pormenorização executiva.'))
            checks=face_checks(data,n)
            if checks:
                page('Ficha | '+n+' - verificações longitudinais')
                story.append(p('Valores governantes por face e verificação, nas malhas analisadas. Cada linha conserva a combinação concomitante; os limites são hipóteses explícitas de estudo.'))
                table([['Face','Verificação','Valor','Limite','Util. (%)','Caso / malha']]+[[a['face'],a['check']+' ('+a['unit']+')',a['value'],a['limit'],100*a['utilization'],str(a['case'])+' / '+str(a['mesh'])] for a in checks],[50,150,62,62,71,110],compact=True)
                story.append(p('N e M concomitantes, variantes, secções e lados dos traços governantes: consultar a folha Verificações no XLSX.'))
        if r.get('governing_by_mesh'):
            table([['Malha','Utilização longitudinal máxima']]+[[m,g.get('utilization')] for m,g in r['governing_by_mesh'].items()],[250,255])
        sh=shear_checks(data,n)
        if sh:
            story.append(p('Esforço transverso — regiões B (triagem)',h2));table([['Dir.','Grandeza','Valor','Caso / malha']]+[[a['direction'],a['check']+' ('+a['unit']+')',a['value'],str(a['case'])+' / '+str(a['mesh'])] for a in sh],[45,245,80,135],compact=True)
    all_layers=[[n,*row] for n,r in reg.items() for row in cage_rows(r)]
    if all_layers:
        page('07 | Quadro geral de armaduras');table([['Região','Face','Camada','Ø (mm)','Esp. (mm)','z (mm)','As (mm2/m)']]+all_layers,[75,65,58,66,79,73,89],compact=True)
    if summary['beams']:
        from .r03c_beam_summary import overview
        page('08 | Vigas de equilíbrio')
        story.append(p('Envolventes de esforços e triagem preliminar das vigas configuradas. A seleção requer verificação da pormenorização e das amarrações.'))
        coverage=overview(summary)
        table([row[:3] for row in coverage],[110,185,210],compact=True)
        detail={row[0]:row for row in coverage[1:]}
    for n,groups in summary['beams'].items():
        page('Viga | '+n);story.append(p('Forças em kN; momentos em kNm. A secção é medida entre as faces físicas das fundações.'));rows=[['Classe','Componente','Mínimo','Máximo','Caso mín. / máx.']]
        for cl,g in groups.items():
            for k in ('N','Vy','Vz','T','My','Mz'):
                lo,hi=g[k+'_min'],g[k+'_max'];rows.append([cl,k,lo['value'],hi['value'],f"{lo['case']} / {hi['case']}"])
        table(rows,[95,80,100,100,130],compact=True)
        line=detail[n]
        story.append(p(line[1],h2))
        if line[2]:story.append(p(line[2]))
        table([coverage[0][3:6],line[3:6]],[170,160,175],compact=True)
        if line[6]:story.append(p(line[6]))
    page('09 | Medições e âmbito');q=data['quantities'];table([['Categoria','Escavação m3','Regularização m3','Betão m3','Cofragem m2']]+[[n,*[q[k][j] for j in ('excavation_m3','blinding_m3','concrete_m3','formwork_m2')]] for k,n in [('pad','Sapatas'),('beam','Vigas'),('total','Total')]], [105,100,100,100,100]);story.append(p(f"Medições geométricas líquidas, topo comum. Cota inicial acima do topo: {q['assumptions'].get('grade_above_top_m','—')} m; regularização: {q['assumptions'].get('blinding_m','—')} m. Sem folgas de trabalho, taludes ou saliências."));story.append(p(data['scope']));story.extend(p(x) for x in data['pending'])
    def footer(canvas,doc):
        canvas.saveState();canvas.setStrokeColor(colors.HexColor('#D1D8DB'));canvas.line(42,36,canvas._pagesize[0]-42,36);canvas.setFont('Courier',8);canvas.setFillColor(ink);canvas.drawString(42,23,'FootingsEC7');canvas.linkURL(PUBLIC,(42,20,110,33),relative=0,thickness=0);canvas.drawRightString(canvas._pagesize[0]-42,23,f"{data.get('generated_at','Estudo R03C')} | {doc.page}");canvas.restoreState()
    doc.addPageTemplates([PageTemplate(id=n,frames=[Frame(42,48,w-84,h-94,id=n)],pagesize=(w,h),onPage=footer) for n,(w,h) in [('portrait',A4),('landscape',landscape(A4))]])
    doc.build(story)
