"""Mechanical evidence for failed plate moment screens (no design reduction).

Only uses the concomitant accepted case and declared support/beam geometry.
A neighbourhood of one plate thickness is a diagnostic scale, NOT a normative
D-region boundary or an effective width. Full-plate cuts are separate evidence.
"""
from math import cos, sin, radians, isfinite, fsum, hypot
from collections import defaultdict
from shapely.geometry import Point, Polygon, LineString, box
from shapely.affinity import rotate, translate
from shapely.ops import unary_union
from .network_design_screen import _plate_moments
from .network_punching import _supports
from .extended import ExtendedProject, WallSegment
from .physical_plate_cuts import _global
from .cut_evidence import checked_rows, valid_resultant

SCOPE='Diagnóstico geométrico e resultantes integrais concomitantes. Zona a h não é limite EC2 de região D. Sem redução de MEd, sem largura eficaz, sem aprovação resistente.'


def declared_sources(p, entry, config, case):
    out=[]
    def add(label,kind,g,cut_prefix=None,wrench=None):
        if g.is_empty or not g.is_valid:raise ValueError('Geometria de fonte inválida.')
        out.append(dict(label=label,kind=kind,geometry=g,cut_prefix=cut_prefix,wrench=wrench))
    for node,(x,y,b,l,shape) in _supports(p,entry,config):
        if not all(isfinite(float(v)) for v in (x,y,b,l)) or min(b,l)<=0 or shape not in ('rectangular','circular'):raise ValueError('Geometria de pilar inválida.')
        g=Point(0,0).buffer(b/2,quad_segs=32) if shape=='circular' else box(-b/2,-l/2,b/2,l/2)
        X,Y=_global(p,x,y);g=translate(rotate(g,p.angle_deg,origin=(0,0)),X,Y)
        add('pilar '+node,'PILAR',g,'pilar '+node+'/')
    if entry['kind']!='isolated':
        ext=ExtendedProject.from_dict(entry['extended']);walls=ext.walls
        if not walls and ext.kind=='strip' and ext.line_cases:
            walls=[WallSegment(ext.wall_x,ext.wall_y-ext.effective_wall_length/2,ext.wall_x,ext.wall_y+ext.effective_wall_length/2,ext.wall_thickness,ext.line_source_id)]
        for i,w in enumerate(walls):
            a,b=_global(p,w.x1,w.y1),_global(p,w.x2,w.y2)
            if not isfinite(w.thickness) or w.thickness<=0 or a==b:raise ValueError('Geometria de parede inválida.')
            label=f'parede {i+1} ({w.source_id})';add(label,'PAREDE',LineString([a,b]).buffer(w.thickness/2,cap_style='flat'),label+'/')
    for b in case.beam_actions:
        if b.get('internal_rib'):continue # incremental rib is not a point transfer
        for end,key in [('A','start'),('B','end')]:
            if b.get(key)!=p.name:continue
            xy=b.get('global_'+end);f=b.get('global_force_'+end)
            if xy is None or len(xy)!=2 or not all(isfinite(v) for v in xy) or f is None or len(f)!=6 or not all(isfinite(v) for v in f):raise ValueError('Extremo de viga sem ação global válida.')
            # Same action on the plate and sign as PlateField. No fictitious bearing area.
            add(f"VIGA:{b['name']}:{end}",'EXTREMO_VIGA',Point(xy),wrench=[-float(v) for v in f])
    if len({s['label'] for s in out})!=len(out):raise ValueError('Fontes físicas duplicadas.')
    return out


def geometry_diagnostic(elements,peak_id,direction,angle,limit,h,sources,expected):
    if not sources:raise ValueError('Sem geometria de transferência declarada.')
    if direction not in (0,1) or not all(isfinite(z) for z in (h,limit,angle,expected)) or h<=0 or limit<=0:raise ValueError('Escala ou limite de triagem inválido.')
    a=radians(angle);u,v=cos(a),sin(a);zone=unary_union([s['geometry'].buffer(h) for s in sources]);rows=[];seen=set()
    for e in elements:
        tag=e['element'];area=float(e['area_m2']);g=Polygon(e['corners']);demand=float(_plate_moments(e,u,v)[direction])
        if tag in seen or not g.is_valid or g.is_empty or not isfinite(area) or area<=0 or abs(g.area-area)>max(1e-8,1e-7*area) or not isfinite(demand):raise ValueError('Identidade, área ou campo shell inválido.')
        seen.add(tag);rows.append((tag,area,g,demand))
    if not rows:raise ValueError('Campo shell em falta.')
    peak=next((r for r in rows if r[0]==peak_id),None)
    if peak is None or abs(peak[3]-expected)>max(1e-8,1e-9*abs(expected)) or abs(peak[3]-max(r[3] for r in rows))>max(1e-8,1e-9*abs(expected)):raise ValueError('Elemento condicionante não corresponde à envolvente.')
    # Partition each element's piecewise-constant screen area, no stress averaging or clipping.
    above=[r for r in rows if r[3]>limit+1e-8];near=fsum(r[2].intersection(zone).area for r in above);total=fsum(r[1] for r in above);outside=max(0.,total-near)
    outside_vals=[r[3] for r in rows if r[2].difference(zone).area>max(1e-10,1e-9*r[1])]
    distances=sorted([(float(peak[2].distance(s['geometry'])),s['label'],s['kind'],s.get('wrench')) for s in sources],key=lambda t:(t[0],t[1]))
    nearby=[dict(source=name,kind=kind,distance_m=d,wrench_on_plate=w) for d,name,kind,w in distances if d<=h+1e-9]
    return dict(status='DIAGNÓSTICO — POR VERIFICAR',peak_element=peak_id,peak_demand_kNm_m=peak[3],peak_area_m2=peak[1],nearest_source=distances[0][1],nearest_kind=distances[0][2],nearest_distance_m=distances[0][0],nearby_sources=nearby,diagnostic_h_m=h,area_above_screen_m2=total,area_above_near_m2=near,area_above_outside_m2=outside,max_outside_kNm_m=max(outside_vals,default=None),scope=SCOPE)


def compare_full_cut(cut, elements, member):
    """Independent same-station shell-vs-exterior balance, three components.

    Use a trace on the selected half's side (normal into the half). Qn
    then has the same sign as the exterior vertical resultant; Nnn is
    positive in tension, and bottom-tension bending is -Mnn. Neither
    a small residual nor a complete chord qualifies a local/D-region design.
    """
    from .network_plate_sections import integrate_plate_cut
    result=dict(status='NÃO AVALIÁVEL',components=['N','V','M'],sides=[],tolerance=.05)
    if cut.get('status')!='RESULTANTE — POR VERIFICAR' or cut.get('segments')!=1 or not valid_resultant(cut):
        result['reason']='Sem corte integral contínuo com duas partições válidas.';return result
    try:
        nx,ny=cut['normal_global'];norm=hypot(nx,ny)
        if norm<=1e-10:raise ValueError('Normal inválida.')
        nx,ny=nx/norm,ny/norm;x,y=cut['origin_global'];width=cut['width_m']
        for side in cut['sides']:
            sign=side['side'];a,b=nx*sign,ny*sign;w=side['wrench_global']
            c=integrate_plate_cut(elements,member,section_id=cut['id'],x=x,y=y,nx=a,ny=b,source='auditoria física',offset_m=0.)
            if c['status']!='TRIAGEM' or abs(c['width_intersected_m']-width)>max(1e-6,1e-5*width):raise ValueError('Traço Shell sem cobertura integral do corte físico.')
            static=[None if w[0] is None or w[1] is None else a*w[0]+b*w[1],side['V_signed_kN'],side['M_bottom_signed_kNm']]
            shell=[c['Nnn_kN'],c['Vn_kN'],-c['Mnn_kNm']]
            if not all(isfinite(v) for v in shell):raise ValueError('Resultante Shell não finita.')
            relative=[None if v is None else abs(v-z)/max(1.,abs(v),abs(z)) for v,z in zip(static,shell)]
            result['sides'].append(dict(side=sign,static=static,shell=shell,relative=relative,width_m=c['width_intersected_m']))
        errors=[v for s in result['sides'] for v in s['relative']]
        if any(v is None for v in errors):result['status']='COMPONENTES EM FALTA — POR VERIFICAR'
        elif max(errors)>.05:result['status']='DIVERGÊNCIA DE RESULTANTES — POR VERIFICAR'
        else:result['status']='COMPARAÇÃO CONSISTENTE — POR VERIFICAR'
        result['max_relative']=max((v for v in errors if v is not None),default=None)
    except (ValueError,TypeError,KeyError,ArithmeticError) as exc:result['reason']=str(exc)
    return result


def related_cuts(case,manifest,member,direction,sources):
    """Independent full-width equilibrium, not the peak element's local stress."""
    prefixes=[s['cut_prefix'] for s in sources if s.get('cut_prefix')]
    # Pillar X/Y identifiers refer to physical member axes. Wall planes can be oblique.
    axis=('X','Y')[direction];out=[]
    if manifest is None:return out
    elements=[e for e in case.plate_elements if e.get('pad')==member]
    for r in checked_rows(case.horizontal_audit.get('physical_plate_cuts',[]),manifest):
        if r.get('member')!=member or r.get('physical_element')!=member:continue
        ident=r.get('id','')
        if not any(ident.startswith(prefix+axis+'/') if prefix.startswith('pilar ') else ident.startswith(prefix) for prefix in prefixes):continue
        v=dict(id=ident,location=r.get('location'),status=r.get('status'),reason=r.get('reason'),width_m=r.get('width_m'),side=r.get('side'),normal_global=r.get('normal_global'),segments=r.get('segments'))
        if r.get('status')=='RESULTANTE — POR VERIFICAR' and r.get('segments')==1:
            selected=[s for s in r.get('sides',[]) if s.get('side')==r.get('side')]
            if len(selected)==1:
                s=selected[0];w=v['width_m'];m=s.get('M_bottom_signed_kNm');shear=s.get('V_signed_kN')
                if all(isinstance(z,(int,float)) and isfinite(z) for z in (w,m,shear)) and w>0:
                    v.update(M_integral_kNm=m,V_integral_kN=shear,M_mean_signed_kNm_m=m/w,source_labels=s.get('source_labels',[]))
        # No averaged demand from a disconnected or incomplete cut.
        v['independent_comparison']=compare_full_cut(r,elements,member)
        out.append(v)
    return out


def attach_peak_mechanics(result,config,entries,pads):
    byname={e['name']:e for e in entries};byp={p.name:p for p in pads};cases=defaultdict(list)
    for c in result.cases:
        if c.kind=='ELU' and c.status=='VERIFICAR':cases[c.case].append(c)
    from .variant_coverage import result_inventory
    invalid=result_inventory(result)['invalid']
    manifest=result.mesh_audit.get('physical_cut_manifest');owners={n for u in result.union_audit for n in u.get('members',[])}
    for row in result.design_screen:
        if row.get('rebar_screen_direction_exceeded') is not True:continue
        name=row['element'];direction=0 if row['section'].startswith('x —') else 1
        try:
            if invalid:raise ValueError('Identidade das variantes inválida.')
            if name in owners:raise ValueError('Placa monolítica: não atribuir o campo resistente à sapata de origem.')
            cs=cases[row['MEd_case']]
            if len(cs)!=1:raise ValueError('Caso ELU condicionante ausente ou ambíguo.')
            c=cs[0];p=byp[name];sources=declared_sources(p,byname[name],config,c)
            v=geometry_diagnostic([e for e in c.plate_elements if e['pad']==name],row['MEd_element'],direction,p.angle_deg,row['rebar_screen_MRd_max_kNm_m'],p.h,sources,row['MEd'])
            near={s['source'] for s in v['nearby_sources']}
            v['cuts']=related_cuts(c,manifest,name,direction,[s for s in sources if s['label'] in near]);v['cut_coverage']='AMOSTRA' if config.get('audit_cut_selection') is not None else 'CORTES REGISTADOS; NÃO QUALIFICADOS'
            row['peak_mechanics']=v
        except (ValueError,TypeError,KeyError,ArithmeticError) as exc:
            row['peak_mechanics']=dict(status='NÃO AVALIÁVEL',reason=str(exc),scope=SCOPE)


def tables(result,name=None):
    rows=[r for r in result.design_screen if r.get('peak_mechanics') and (name is None or name==r['element'])]
    if not rows:return
    yield 'Localização mecânica dos picos — sem redução de MEd',['Elemento','Direção','Caso','Elemento MEF','Fonte mais próxima','Distância (m)','h diagnóstico (m)','Área acima limite (m²)','Área acima fora zona h (m²)','Máximo fora zona h (kNm/m)','Estado / motivo'],[[r['element'],r['section'],r.get('MEd_case'),v.get('peak_element'),v.get('nearest_source'),v.get('nearest_distance_m'),v.get('diagnostic_h_m'),v.get('area_above_screen_m2'),v.get('area_above_outside_m2'),v.get('max_outside_kNm_m'),v['status']+' '+v.get('reason','')] for r in rows for v in [r['peak_mechanics']]]
    yield 'Transferência junto ao pico — ações de extremo na placa',['Elemento','Direção','Caso','Fonte','Tipo','Distância (m)','Fx (kN)','Fy (kN)','Fz (kN)','Mx (kNm)','My (kNm)','Mz (kNm)'],[[r['element'],r['section'],r.get('MEd_case'),s['source'],s['kind'],s['distance_m'],*(s['wrench_on_plate'] or [None]*6)] for r in rows for s in r['peak_mechanics'].get('nearby_sources',[])]
    yield 'Cortes integrais concomitantes junto ao pico — não são faixas locais',['Elemento','Direção','Caso','Corte','Largura (m)','M inferior assinado (kNm)','V assinado (kN)','M médio assinado (kNm/m)','Estado / motivo','Cobertura'],[[r['element'],r['section'],r.get('MEd_case'),s['id'],s.get('width_m'),s.get('M_integral_kNm'),s.get('V_integral_kN'),s.get('M_mean_signed_kNm_m'),str(s.get('status'))+' '+str(s.get('reason') or ''),r['peak_mechanics']['cut_coverage']] for r in rows for s in r['peak_mechanics'].get('cuts',[])]
    yield 'Equilíbrio exterior versus traço Shell — mesma secção, por verificar',['Elemento','Direção','Caso','Corte','Partição','N ext. (kN)','N Shell (kN)','V ext. (kN)','V Shell (kN)','M ext. (kNm)','M Shell (kNm)','Maior diferença relativa','Estado'],[[r['element'],r['section'],r.get('MEd_case'),c['id'],p['side'],p['static'][0],p['shell'][0],p['static'][1],p['shell'][1],p['static'][2],p['shell'][2],max((x for x in p['relative'] if x is not None),default=None),c['independent_comparison']['status']] for r in rows for c in r['peak_mechanics'].get('cuts',[]) for p in c.get('independent_comparison',{}).get('sides',[])]
    yield 'Limitação da localização mecânica',['Observação'],[[SCOPE]]
