"""Automatic numerical refinement for registered 3D foundation networks.

Compare signed physical observables, not element IDs or envelopes of unrelated
cases. Missing data, changed reinforcement/section geometry and repeated actual
meshes cannot prove convergence. No EC2/EC7 approval or automatic design edit.
"""
from dataclasses import dataclass, asdict, replace
from math import isfinite
from collections import defaultdict, Counter
from hashlib import sha256
import json
from .foundation_network import NetworkError, NetworkResult
from .network_mesh_audit import _physical_load_signature, _quantities
from .network_summary import maximum_downward_by_pad
from .calculation_progress import report, checkpoint
from .network_polygon_mesh import PolygonMeshQualityError, PolygonMeshResourceError, validate_polygon_floor_divisions
from .cut_evidence import checked_rows, valid_resultant

GROUPS = ('pressões','assentamentos','resultantes','vigas','secções físicas',
          'punçoamento','armaduras necessárias')
DEFAULT_MESHES = ((4,4),(8,6),(10,10),(12,12),(14,14),(16,16),(20,20),(24,24))

@dataclass(frozen=True)
class ConvergenceLimits:
    pressure: float = .02
    settlement: float = .02
    resultant: float = .01
    beam: float = .05
    section: float = .05
    punching: float = .05
    steel: float = .05
    def validate(self):
        if any(not isfinite(v) or not 0 < v <= .2 for v in asdict(self).values()):
            raise NetworkError('Tolerâncias relativas devem ser positivas e até 20%.')
    def by_group(self):
        return dict(zip(GROUPS,asdict(self).values()))

# Absolute changes, not denominator floors. Units are physical, not percent.
FLOORS = {'kPa':.02,'mm':.005,'kN':.01,'kNm':.01,'rad':.000005,
          'fraction':.01,'MPa':.001,'ratio':.001,'mm2':1.,'mm2/m':1.,
          'mm2/mm':.001,'m':.000005,'m2':.000005,'kNm/m':.01,'kN/m':.01}


def mesh_fingerprint(pads,nodes,quads):
    """Actual connectivity/coordinates, with per-plate element sizes."""
    data={}; by_pad=defaultdict(list)
    for q in quads:
        coords=[(nodes[t-1].x,nodes[t-1].y) for t in q[1:]]
        area=abs(sum(x*coords[(i+1)%len(coords)][1]-y*coords[(i+1)%len(coords)][0]
                     for i,(x,y) in enumerate(coords)))/2
        # Canonical vertex order independent of the numbering of elements.
        by_pad[q[0]].append((tuple(sorted((round(float(x),10),round(float(y),10)) for x,y in coords)),area))
    for k,p in enumerate(pads):
        cells=by_pad[k]
        if not cells or min(a for _,a in cells)<=0:raise NetworkError('Malha física sem elementos positivos.')
        signature=sha256(repr(sorted(c for c,_ in cells)).encode()).hexdigest()
        data[p.name]=dict(elements=len(cells),area_m2=sum(a for _,a in cells),
            max_area_m2=max(a for _,a in cells),fingerprint=signature)
    return data


def _freeze(value):
    return json.dumps(value,ensure_ascii=False,sort_keys=True,allow_nan=False)


def snapshot(result):
    """Keep only audit observables; discard huge solver results between levels."""
    groups={g:{} for g in GROUPS};missing={g:[] for g in GROUPS};diagnostic={};local_trace_resolution={}
    def block(g,text):missing[g].append(str(text))
    def put(g,key,value,unit,basis=None):
        try:
            v=float(value)
            if not isfinite(v) or unit not in FLOORS:raise ValueError('valor/unidade inválido')
            if key in groups[g]:raise ValueError('identificador repetido')
            groups[g][key]=(v,unit,_freeze(basis))
        except (ValueError,TypeError,OverflowError) as exc:block(g,f'{key}: {exc}')
    ids=[];loads={};statuses={};contacts={};phys=result.mesh_audit.get('physical_plates',{})
    from .variant_coverage import result_inventory
    if result_inventory(result)['invalid']:
        for g in GROUPS:block(g,'Identidade das variantes inválida.')
    manifest=result.mesh_audit.get('physical_cut_manifest')
    if manifest is not None:
        for r in manifest.get('unresolved',[]):block('secções físicas',str(r.get('member'))+': '+r.get('cut_reason_code','RECUPERACAO'))
    for c in result.cases:
        checkpoint()
        prefix=f'{c.kind}/{c.case}';ids.append(prefix);statuses[prefix]=c.status
        contacts[prefix]=[c.horizontal_audit.get(k) for k in ('contact_method','increments')]
        if c.status!='VERIFICAR':
            for g in GROUPS:block(g,f'{prefix}: resposta não aceite')
            continue
        try:
            loads[prefix]=_physical_load_signature(c)
            if not loads[prefix]:
                del loads[prefix];raise NetworkError('Sem proveniência física das ações.')
        except NetworkError as exc:block('resultantes',f'{prefix}: {exc}')
        down=maximum_downward_by_pad(c);rows=defaultdict(list)
        for r in c.contact_points:rows[r.get('pad')].append(r)
        for p in c.pads:
            k=prefix+'/'+p.name
            put('pressões',k+'/qmax',p.q_max_kPa,'kPa')
            put('pressões',k+'/contacto',p.contact_fraction,'fraction')
            put('assentamentos',k+'/wmax',down.get(p.name),'mm')
            put('assentamentos',k+'/wref',p.settlement_mm,'mm')
            put('resultantes',k+'/Rz',p.R_soil_kN,'kN')
            if not rows[p.name]:block('resultantes',k+': sem contacto recuperado')
        if not c.pads:
            for g in GROUPS:block(g,prefix+': sem fundações com resposta')
        # Signed six-component ground resultants about a fixed global origin.
        try:
            acc=[0.]*6
            for r in c.contact_points:
                x,y,fx,fy,fz=(float(r[k]) for k in ('x_m','y_m','soil_Rx_kN','soil_Ry_kN','soil_R_kN'))
                for i,v in enumerate((fx,fy,fz,y*fz,-x*fz,x*fy-y*fx)):acc[i]+=v
            if not c.contact_points:raise ValueError('Sem reações nodais')
            for label,v,unit in zip(('Fx','Fy','Fz','Mx','My','Mz'),acc,('kN',)*3+('kNm',)*3):
                put('resultantes',prefix+'/solo/'+label,v,unit)
        except (ValueError,KeyError,TypeError) as exc:block('resultantes',f'{prefix}: {exc}')
        # Settlements at pairs of physical foundation centroids (same keys).
        for r in c.horizontal_audit.get('geo_checks',[]):
            if c.kind.startswith('ELS') and r.get('unit') in ('mm','rad'):
                put('assentamentos',prefix+'/'+r['element']+'/'+r['check'],r['effect'],r['unit'],r.get('limit'))
        for b in c.beam_actions:
            k=prefix+'/'+str(b.get('name') or (b['start'],b['end']))
            basis=[b.get('global_A'),b.get('global_B'),b.get('node_A'),b.get('node_B'),b.get('internal_rib')]
            for side in ('end_A','end_B'):
                if len(b.get(side,()))!=6:block('vigas',k+'/'+side+': esforços em falta');continue
                for label,v,unit in zip(('N','Vy','Vz','T','My','Mz'),b[side],('kN','kN','kN','kNm','kNm','kNm')):
                    put('vigas',k+'/'+side+'/'+label,v,unit,basis)
        # Preserve the existing rib/physical-boundary audit, without letting
        # one unavailable shell section hide pressures or beam results.
        if c.rib_profiles or c.rib_plate_pairs or c.subdomain_balance or c.conforming_cuts:
            try:
                extra=_quantities(replace(c,pads=[],beam_actions=[],plate_sections=[]))
                for k,(v,u) in extra.items():put('secções físicas',prefix+'/'+k,v,u)
                for s in c.subdomain_balance:
                    f=s.get('fixed_physical_control')
                    if f and (f.get('boundary_status')!='FAIXA_FISICA_COMPLETA' or not f.get('physical_source_interference') or f['physical_source_interference'].get('interferences')):
                        block('secções físicas',prefix+'/'+str(f.get('rib'))+': fronteira não qualificada')
            except (NetworkError,ValueError,KeyError,TypeError) as exc:block('secções físicas',f'{prefix}: {exc}')
        # Full-plate resultants are tracked separately from local shell cuts.
        # Never compare moved d-sections or unknown force components as zero.
        raw_cuts=c.horizontal_audit.get('physical_plate_cuts',[])
        cuts=checked_rows(raw_cuts,manifest)
        if raw_cuts and manifest is None:block('secções físicas',prefix+': cadastro de cortes não rastreado')
        for r in cuts:
            k=prefix+'/'+r['physical_element']+'/'+r['member']+'/corte_integral/'+r['id']
            if r.get('status')!='RESULTANTE — POR VERIFICAR':
                block('secções físicas',k+': '+r.get('cut_reason_code',r.get('status','indisponível')));continue
            if not valid_resultant(r):block('secções físicas',k+': PARTICOES');continue
            basis=[[round(float(x),9) for x in r['origin_global']],[round(float(x),9) for x in r['normal_global']],round(float(r['width_m']),9),r.get('d_reference_m') if r.get('location')=='a_d' else None,r.get('physical_element')]
            for v in r.get('sides',[]):
                label=k+'/partição/'+str(v['side'])
                for name,val,unit in zip(('Fx','Fy','Fz','Mx','My','Mz'),v['wrench_global'],('kN',)*3+('kNm',)*3):
                    if val is None:block('secções físicas',label+'/'+name+': componente não recuperada');continue
                    put('secções físicas',label+'/'+name,val,unit,basis)
                put('secções físicas',label+'/M_inferior',v['M_bottom_signed_kNm'],'kNm',basis)
        for r in cuts:
            v=r.get('local_strip')
            k=prefix+'/'+r['physical_element']+'/'+r['member']+'/faixa/'+r['id']
            if v is None:
                if manifest is not None and manifest.get('local_strip_required'):block('secções físicas',k+': FAIXA_AUSENTE')
                continue
            if v.get('status')!='FECHO NUMÉRICO — POR VERIFICAR':
                block('secções físicas',k+': '+v.get('status','indisponível'));continue
            basis=[r.get('origin_global'),r.get('normal_global'),r.get('side'),r.get('strip_width_m'),r.get('strip_length_m'),r.get('d_reference_m') if r.get('location')=='a_d' else None]
            for prop,unit in [('head_width_m','m'),('head_Mnn_kNm','kNm'),('head_Qn_kN','kN'),('head_Nnn_kN','kN'),('head_Mnt_kNm','kNm')]:
                if prop=='head_Nnn_kN' and 0 not in v.get('components_available',[]):block('secções físicas',k+': membrana sem equilíbrio externo');continue
                put('secções físicas',k+'/'+prop,v.get(prop),unit,basis)
        for r in c.horizontal_audit.get('discrete_strip_patches',[]):
            k=prefix+'/'+r['physical_element']+'/'+r['member']+'/volume_discreto/'+r['id']
            if r.get('status')!='EQUILÍBRIO DISCRETO — POR VERIFICAR' or not r.get('target_geometry_match',False) or r.get('geometry_difference_m2',1.)>1e-7 or r.get('geometry_hausdorff_m',1.)>1e-7:
                block('secções físicas',k+': subdomínio não coincide com faixa fixa ou não equilibrado');continue
            basis=[r.get('origin_global'),r.get('normal_global'),r.get('side'),r.get('strip_width_m'),r.get('strip_length_m')]
            for i,(name,unit) in enumerate(zip(('Fx','Fy','Fz','Mx','My','Mz'),('kN',)*3+('kNm',)*3)):
                put('secções físicas',k+'/'+name,r['boundary_wrench'][i],unit,basis)
            if result.mesh_audit.get('strip_conformity_plan'):
                h=r.get('head_flux')
                if not h or h.get('status')!='INTERVALO NODAL — POR VERIFICAR':
                    block('secções físicas',k+': cabeça da faixa não recuperada com fontes físicas');continue
                hb=[*basis,round(h['head_length_m'],8)]
                for i,name in enumerate(h['components']):
                    for field in ('head_lower_6d','head_upper_6d'):
                        put('secções físicas',k+'/cabeca/'+name+'/'+field,h[field][i],'kN' if i<3 else 'kNm',hb)
        for r in c.horizontal_audit.get('complementary_partitions',[]):
            k=prefix+'/'+r['physical_element']+'/'+r['member']+'/particao_complementar/'+r['id']
            if r.get('status')!='EQUILÍBRIO COMPLEMENTAR — POR VERIFICAR':
                block('secções físicas',k+': '+r.get('reason',r.get('status','indisponível')));continue
            basis=[r['origin_global'],r['normal_global'],r['length_m']]
            for i,name in enumerate(('Fn','Ft','Fz','Mn','Mt','Mz')):
                put('secções físicas',k+'/'+name,r['head_positive_6d'][i],'kN' if i<3 else 'kNm',basis)
            if 'local_trace' in r:
                v=r['local_trace']; label=k+'/traco_local'
                if v.get('status')!='TRAÇO CONSISTENTE — POR VERIFICAR' or not v.get('width_complete'):
                    block('secções físicas',label+': traço indisponível ou largura incompleta')
                else:
                    tb=[*basis,v['side'],v['width_requested_m']]
                    local_trace_resolution[label]=v.get('max_local_edge_m')
                    for i,name in enumerate(('Fn','Ft','Fz','Mn','Mt','Mz')):
                        unit='kN' if i<3 else 'kNm'
                        put('secções físicas',label+'/'+name,v['local_6d'][i],unit,tb)
                        dual=v.get('dual_local_6d')
                        if dual is None or len(dual)!=6:
                            block('secções físicas',label+': recuperação dual em falta');continue
                        put('secções físicas',label+'/dual/'+name,dual[i],unit,tb)
        if c.kind!='ELU':continue
        if (exterior:=c.horizontal_audit.get('independent_sections')) is not None:
            if not exterior.get('sections'):block('secções físicas',prefix+': consolas exteriores indisponíveis — '+exterior.get('reason',''))
            for v in exterior.get('sections',[]):
                k=prefix+'/'+v['element']+'/consola/'+v['id']
                # Absence of an exterior cantilever is geometric, not a zero
                # resistance check. Convergence of such a D-region is pending.
                if 'M_kNm' not in v:
                    block('secções físicas',k+': '+v['status']);continue
                basis=[v['axis'],v['side'],v['location'],v['station_m'],v['width_m']]
                for prop,unit in [('M_kNm','kNm'),('V_kN','kN')]:put('secções físicas',k+'/'+prop,v[prop],unit,basis)
        covered=set()
        for s in c.plate_sections:
            k=prefix+'/'+str(s.get('id'));covered.add(s.get('pad'))
            if s.get('status')!='TRIAGEM':block('secções físicas',k+': corte indisponível');continue
            basis=[s.get(q) for q in ('pad','source','center_x_m','center_y_m','normal_x','normal_y','offset_m','strip_width_requested_m','strip_coverage_status')]
            for prop,unit in (('Mnn_kNm','kNm'),('Mnt_kNm','kNm'),('Vn_kN','kN'),('Nnn_kN','kN'),('width_intersected_m','m')):
                put('secções físicas',k+'/'+prop,s.get(prop),unit,basis)
        for p in c.pads:
            if p.name not in covered:block('secções físicas',prefix+'/'+p.name+': sem cortes de placa recuperados')
        for s in c.physical_section_audit:
            k=prefix+'/plano/'+str(s.get('id'))
            if s.get('status')=='NÃO AVALIÁVEL':block('secções físicas',k+': plano indisponível');continue
            basis=[s.get('axis'),s.get('station_m'),s.get('region')]
            for prop,unit in (('global_plane_Fz_kN','kN'),('global_plane_Mx_kNm','kNm'),('global_plane_My_kNm','kNm')):
                put('secções físicas',k+'/'+prop,s.get(prop),unit,basis)
        # Pointwise Gauss peaks are diagnostic only. No stability requirement
        # can turn an unbounded singularity into a sectional design force.
        for e in c.plate_elements:
            for prop in ('Mxx_kNm_m','Myy_kNm_m','Mxy_kNm_m','Vx_kN_m','Vy_kN_m'):
                key=prefix+'/'+e['pad']+'/'+prop;v=abs(float(e[prop]))
                if isfinite(v):diagnostic[key]=max(diagnostic.get(key,0.),v)
        details=c.horizontal_audit.get('punching_details',[])
        if not details:block('punçoamento',prefix+': sem perímetros recuperados')
        for d in details:
            k=prefix+'/'+d['element']+'/'+str(d['node'])
            # Perimeters are comparable only for identical physical d, steel,
            # support geometry and method; a different candidate is not a mesh study.
            basis=[d.get('physical_element'),d.get('d_mm'),d.get('rho'),[[r.get(k) for k in ('bars','d_mm','As_provided')] for r in d.get('steel_trial',[])],d.get('local_angle_deg'),d.get('local_origin_m'),d.get('support_local_m')]
            for role in ('face','governing'):
                r=d[role]
                if r is None or r.get('mechanism_pending'):
                    block('punçoamento',k+'/'+role+': sem perímetro de punçoamento demonstrado');continue
                # Governing ratio is an envelope over the same family. Other
                # quantities require the same governing physical contour.
                for prop,u in (('ratio','ratio'),('vEd_MPa','MPa'),('Vred_kN','kN')):
                    fixed=basis if prop=='ratio' else [basis,r.get('a_m'),r.get('contour_kind')]
                    put('punçoamento',k+'/'+role+'/'+prop,r.get(prop),u,fixed)
            for r in d.get('perimeters',[]):
                if not r.get('eligible') or r.get('mechanism_pending'):continue
                key=k+f'/a={r["a_m"]:.9f}/'+str(r.get('contour_kind'))
                put('punçoamento',key+'/ratio',r.get('ratio'),'ratio',[basis,r.get('method'),r.get('clipped')])
                put('punçoamento',key+'/u',r.get('u_m'),'m',basis)
            if d.get('beta_applicability_pending') or d.get('interference') or d.get('reverse') or d.get('unqualified_contour') is not None:
                block('punçoamento',k+': mecanismo/contorno não demonstrado')
        for r in c.horizontal_audit.get('ec2_candidate_checks',[]):
            if 'Punçoamento' in r.get('check','') and r.get('ratio') is None:
                block('punçoamento',prefix+'/'+r['element']+'/'+r['check']+': comparação indisponível')
    # Compare required quantities, never substitute provided reinforcement.
    for r in result.design_screen:
        k=r['element']+'/'+r.get('section','')
        if r.get('section','').startswith('Punçoamento'):
            # Reinforcement layouts and their sampled checks are not invariant
            # across meshes unless all physical details match.
            if r.get('Asw_sr_required_mm2_per_mm') is not None:
                put('armaduras necessárias',k+'/Asw/sr',r['Asw_sr_required_mm2_per_mm'],'mm2/mm',[r.get('u1_m'),r.get('fywd_ef_MPa'),r.get('vRd_c_u1_MPa')])
            elif r.get('status')=='SEM NECESSIDADE INDICADA':
                put('armaduras necessárias',k+'/Asw/sr',0.,'mm2/mm','Sem necessidade indicada no domínio amostrado')
            else:block('armaduras necessárias',k+': necessidade de Asw não demonstrada')
            if not r.get('complete'):block('armaduras necessárias',k+': cobertura ELU incompleta')
            if r.get('rings'):
                if not r.get('resistance_comparisons_satisfied'):
                    block('armaduras necessárias',k+': resistência dos contornos não demonstrada')
                basis=[r.get('diameter_mm'),r.get('sr_mm'),[(v.get('a_m'),v.get('legs'),v.get('coordinates_local_m')) for v in r['rings']]]
                for v in r.get('perimeter_checks',[]):
                    label='ELU/'+str(v.get('case'))+'/'+k+f'/reforçado/a={v["a_m"]:.9f}/'+v['contour_kind']
                    put('punçoamento',label,v.get('ratio'),'ratio',[basis,v.get('reference'),v.get('u_m')])
                    if v.get('status')=='POR VERIFICAR':block('punçoamento',label+': resistência do contorno pendente')
            continue
        if not r.get('complete'):block('armaduras necessárias',k+': envolvente incompleta')
        if r.get('candidate_search_state') in ('SEM_CANDIDATO_COMUM','ERRO_PESQUISA','SEM_RESPOSTA','INAPLICAVEL'):
            block('armaduras necessárias',k+': disposição candidata comum não demonstrada')
            continue
        if r.get('As_required') is None or 'superior ao domínio' in r.get('reason',''):block('armaduras necessárias',k+': As necessária indisponível no domínio de secção simplesmente armada')
        else:put('armaduras necessárias',k+'/As',r['As_required'],'mm2' if r.get('section','').startswith('Viga') else 'mm2/m',r.get('d_mm'))
        for prop,u in (('Asw_s_required_mm2_mm','mm2/mm'),('Asl_torsion_additional_required_mm2','mm2')):
            if r.get(prop) is not None:put('armaduras necessárias',k+'/'+prop,r[prop],u,[r.get('d_mm'),r.get('beam_bar_diameter_mm'),r.get('beam_stirrup_diameter_mm')])
    if len(set(ids))!=len(ids) or not ids:raise NetworkError('Identificadores de combinações vazios ou duplicados.')
    na=["vigas"] if result.mesh_audit.get("independent_mef") is True and not any(c.beam_actions for c in result.cases) else []
    for g in GROUPS:
        if not groups[g] and g not in na:block(g,'Sem grandezas comparáveis neste domínio.')
    return dict(ids=sorted(ids),statuses=statuses,loads=loads,contact_methods=contacts,physical_plates=phys,groups=groups,missing=missing,diagnostic=diagnostic,not_applicable=na,local_trace_resolution=local_trace_resolution)


def _physical_refinement(a,b):
    notes=[]
    if not a or set(a)!=set(b):return ['Sem identificação física comparável das placas.']
    for n,p in a.items():
        q=b[n]
        if abs(p['area_m2']-q['area_m2'])>max(1e-7,1e-6*p['area_m2']):notes.append(n+': área alterada')
        if p['fingerprint']==q['fingerprint'] or q['elements']<=p['elements']:
            notes.append(n+': não ocorreu refinamento físico')
        if q['max_area_m2']>p['max_area_m2']*(1+1e-6):notes.append(n+': maior elemento aumentou')
    return notes


def _blocked_category(message):
    """Fixed labels, no source IDs or geometry. Count all blockers, even
    when the detailed local list is truncated for report size."""
    suffix=str(message).rsplit(': ',1)[-1]
    categories={
        'SEM CORTE INTERIOR':'sem corte interior',
        'SEM_INTERIOR':'sem corte interior',
        'CARGA_COINCIDENTE':'ação coincidente',
        'INTERFACE':'interface sem recuperação',
        'GEOMETRIA':'geometria indisponível',
        'ALTURA_UTIL':'altura útil inválida',
        'SEM_ESTACOES':'estações não definidas',
        'FAIXA_AUSENTE':'faixa local ausente',
        'RECUPERACAO':'recuperação indisponível',
        'AUSENTE':'corte previsto ausente',
        'DUPLICADO':'corte duplicado',
        'INESPERADO':'corte inesperado',
        'BASE_ALTERADA':'estação física alterada',
        'PARTICOES':'partições inválidas',
        'NÃO AVALIÁVEL':'não avaliável',
        'base física/armadura alterada':'base física/armadura alterada',
        'componente não recuperada':'componente não recuperada',
        'refinamento local efetivo não demonstrado':'refinamento local não demonstrado',
        'sensibilidade à recuperação P1/dual excedida':'sensibilidade P1/dual excedida',
        'corte indisponível':'corte indisponível',
        'plano indisponível':'plano indisponível',
    }
    if str(message).startswith('Cobertura alterada:'):return 'cobertura alterada'
    return categories.get(suffix,'outros bloqueios')


def compare_pair(a,b,limits=ConvergenceLimits()):
    limits.validate();notes=_physical_refinement(a['physical_plates'],b['physical_plates'])
    if a['ids']!=b['ids']:notes.append('Conjuntos de combinações diferentes.')
    if any(v!='VERIFICAR' for s in (a,b) for v in s['statuses'].values()):notes.append('Combinações rejeitadas.')
    # Contact formulation and number of load increments must be invariant.
    for cid in a['ids']:
        ca=a.get('contact_methods',{}).get(cid);cb=b.get('contact_methods',{}).get(cid)
        if not ca or not cb or ca[0] not in ('ENT','Contact3D','ASDimplex') or type(ca[1]) is not int or ca[1]<=0 or ca!=cb:
            notes.append(cid+': formulação/incrementos de contacto diferentes ou não rastreados.')
    # Exact same physical source resultants within integration roundoff.
    if set(a['loads'])!=set(a['ids']) or set(b['loads'])!=set(b['ids']):notes.append('Proveniência incompleta das ações.')
    for cid,sa in a['loads'].items():
        sb=b['loads'].get(cid,{})
        if set(sa)!=set(sb):notes.append(cid+': fontes diferentes');continue
        if any(abs(x-y)>max(1e-5,1e-6*max(abs(x),abs(y),1.)) for k,vs in sa.items() for x,y in zip(vs,sb[k])):notes.append(cid+': resultantes de origem diferentes')
    output={};tol=limits.by_group()
    for g in GROUPS:
        A,B=a['groups'][g],b['groups'][g];blocked=list(dict.fromkeys(a['missing'][g]+b['missing'][g]));comparisons=[]
        if g in a.get("not_applicable",[]) and g in b.get("not_applicable",[]) and not A and not B and not blocked:
            output[g]=dict(status="NÃO APLICÁVEL",compared=0,failed=0,blocked_count=0,blocked=[],blocked_categories={},per_case={},per_effect={},worst=[]);continue
        if set(A)!=set(B):blocked.append(f'Cobertura alterada: {len(set(A)-set(B))} apenas anterior, {len(set(B)-set(A))} apenas nova.')
        if g=='secções físicas':
            ar=a.get('local_trace_resolution',{});br=b.get('local_trace_resolution',{})
            for label in sorted(set(ar)|set(br)):
                x,y=ar.get(label),br.get(label)
                if (not isinstance(x,(int,float)) or not isinstance(y,(int,float)) or not isfinite(x) or not isfinite(y)
                    or x<=0 or y<=0 or y>=x*(1-1e-6)):
                    blocked.append(label+': refinamento local efetivo não demonstrado')
                for data in (A,B):
                    for name in ('Fn','Ft','Fz','Mn','Mt','Mz'):
                        primary=data.get(label+'/'+name);dual=data.get(label+'/dual/'+name)
                        if primary is None or dual is None:continue
                        x,u,_=primary;y,v,_=dual
                        if u!=v or abs(y-x)>max(FLOORS[u],tol[g]*max(abs(x),abs(y))):
                            blocked.append(label+'/'+name+': sensibilidade à recuperação P1/dual excedida')

        for k in sorted(set(A)&set(B)):
            x,u,base=A[k];y,v,other=B[k]
            if u!=v or base!=other:blocked.append(k+': base física/armadura alterada');continue
            allowed=FLOORS[u] if u=='fraction' else max(FLOORS[u],tol[g]*max(abs(x),abs(y)))
            diff=abs(y-x)
            comparisons.append(dict(quantity=k,previous=x,current=y,unit=u,absolute_change=diff,allowance=allowed,relative_change=diff/max(abs(x),abs(y)) if max(abs(x),abs(y)) else 0.,stable=diff<=allowed))
        failed=sum(not r['stable'] for r in comparisons)
        per_case={};per_effect={}
        for row in comparisons:
            cid=row['quantity'].split('/',2)[:2] if g!='armaduras necessárias' else ['envolvente']
            st=per_case.setdefault('/'.join(cid),dict(compared=0,failed=0,max_relative_change=0.))
            st['compared']+=1;st['failed']+=not row['stable'];st['max_relative_change']=max(st['max_relative_change'],row['relative_change'])
            # Fixed effect names only; aggregate summary contains no geometry or element IDs.
            effect=row['quantity'].rsplit('/',1)[-1]
            if effect not in ('qmax','contacto','wmax','wref','Rz','Fx','Fy','Fz','Mx','My','Mz','N','Vy','Vz','T','M_inferior','Fn','Ft','Mn','Mt','Mnn_kNm','Mnt_kNm','Vn_kN','Nnn_kN','width_intersected_m','ratio','u','As','Asw/sr'):effect='outros'
            e=per_effect.setdefault(effect,dict(compared=0,failed=0,max_abs_change=0.,units=set()))
            e['compared']+=1;e['failed']+=not row['stable'];e['max_abs_change']=max(e['max_abs_change'],row['absolute_change']);e['units'].add(row['unit'])
        for e in per_effect.values():
            e['units']=sorted(e['units'])
            if len(e['units'])!=1:e['max_abs_change']=None
        output[g]=dict(status='INCOMPLETO' if blocked or not comparisons else 'NÃO ESTABILIZADO' if failed else 'ESTÁVEL',
            compared=len(comparisons),failed=failed,blocked_count=len(blocked),blocked=blocked[:100],blocked_categories=dict(Counter(_blocked_category(v) for v in blocked)),per_case=per_case,per_effect=per_effect,
            worst=sorted(comparisons,key=lambda r:r['absolute_change']/max(r['allowance'],1e-20),reverse=True)[:5])
    return dict(valid_refinement=not notes,notes=notes,groups=output,
                stable=not notes and all(v['status'] in ('ESTÁVEL','NÃO APLICÁVEL') for v in output.values()))


def run_convergence(solve, meshes=DEFAULT_MESHES, limits=ConvergenceLimits()):
    """Run explicit levels, skip only documented geometric rejection, stop
    after two fully stable consecutive valid comparisons. Never edit inputs."""
    limits.validate();meshes=tuple(tuple(m) for m in meshes)
    if len(meshes)<3 or any(len(m)!=2 or any(type(v)!=int or v<2 or v>24 or v%2 for v in m) for m in meshes) or any(a==b or any(x>y for x,y in zip(a,b)) for a,b in zip(meshes,meshes[1:])):
        raise NetworkError('Exigir pelo menos 3 malhas pares, refinamento monotónico, intervalo 2–24.')
    out=dict(schema='convergence-2.1.11',status='NÃO QUALIFICADO',method='Auditoria numérica por grandeza; não EC2/EC7',limits=asdict(limits),absolute_limits=FLOORS,meshes=[],attempts=[],transitions=[],cases=[],recommended_mesh=None)
    previous=None;streak=0
    for idx,mesh in enumerate(meshes):
        report('Auditoria de convergência',idx,len(meshes),f'Malha {mesh[0]} × {mesh[1]}')
        try:r=solve(*mesh)
        except PolygonMeshQualityError as exc:
            out['attempts'].append(dict(mesh=mesh,status='REJEITADA GEOMETRICAMENTE',reason=str(exc)));continue
        except PolygonMeshResourceError as exc:
            out['attempts'].append(dict(mesh=mesh,status='LIMITE DE RECURSOS',reason=str(exc)));break
        except NetworkError as exc:
            # resource limit is a documented bound; other modelling errors abort
            if '8000 nós' not in str(exc):raise
            out['attempts'].append(dict(mesh=mesh,status='LIMITE DE RECURSOS',reason=str(exc)));break
        if not isinstance(r,NetworkResult) or tuple(r.mesh_audit.get('used',()))!=mesh:
            raise NetworkError('Auditoria: malha efetiva diferente da solicitada ou não rastreada.')
        mesh_info=r.mesh_audit;s=snapshot(r);del r
        out['meshes'].append(list(mesh));out['attempts'].append(dict(mesh=mesh,status='CALCULADA',physical_plates=s['physical_plates'],mesh_info=mesh_info,cases=s['statuses'],contact_methods=s['contact_methods'],diagnostic_peaks=s['diagnostic']))
        if previous is not None:
            p,old=previous;t=compare_pair(old,s,limits);t.update(mesh_from=p,mesh_to=mesh);out['transitions'].append(t)
            streak=streak+1 if t['stable'] else 0
        previous=(mesh,s)
        if streak>=2:
            out['status']='ESTABILIDADE NUMÉRICA PRELIMINAR';out['recommended_mesh']=list(mesh);break
    if out['recommended_mesh'] is None and len(out['transitions'])>=2:
        out['status']='NÃO ESTABILIZADO OU INCOMPLETO'
    last=out['transitions'][-2:]
    out['summary']={g:('NÃO APLICÁVEL' if len(last)==2 and all(t['groups'][g]['status']=='NÃO APLICÁVEL' for t in last) else 'ESTÁVEL NAS DUAS TRANSIÇÕES' if len(last)==2 and all(t['valid_refinement'] and t['groups'][g]['status']=='ESTÁVEL' for t in last) else 'NÃO DEMONSTRADO') for g in GROUPS}
    out['disclaimer']='Critérios internos, não limites normativos. Estabilidade não demonstra segurança, convergência matemática ou adequação de regiões D. Nenhuma malha é adotada automaticamente.'
    return out


def format_convergence(a):
    lines=['AUDITORIA AUTOMÁTICA DE CONVERGÊNCIA — '+a['status'],a['disclaimer'], 'Âmbito: '+a.get('scope','Série de ensaio'), 'Malha recomendada: '+str(a['recommended_mesh'] or 'nenhuma')]
    for x in a['attempts']:
        lines.append(f"Malha {x['mesh']}: {x['status']} {x.get('reason','')}")
        for name,seed in x.get('mesh_info',{}).get('polygon_seed_spacing',{}).items():
            lines.append(f"  {name}: semente poligonal {seed['seed_m']:.4g} m; nominal {seed['nominal_m']:.4g} m; mínimo {seed['floor_m']:.4g} m (divisor {seed.get('floor_divisions',32)}). "
                         +(' Limite ativo: aumentar a malha nominal pode não refinar a placa.' if seed['floor_active'] else '')
                         +(f" Semente aceite {seed['accepted_seed_m']:.4g} m ({seed['generator']}); {seed['elements']} quadriláteros." if 'accepted_seed_m' in seed else ''))
    for g,v in a['summary'].items():lines.append(f'{g}: {v}')
    for t in a['transitions']:
        lines.append(f"\n{t['mesh_from']} → {t['mesh_to']}: "+('refinamento físico válido' if t['valid_refinement'] else '; '.join(t['notes'])))
        for g,v in t['groups'].items():
            lines.append(f"  {g}: {v['status']} ({v['compared']} comparações; {v['failed']} excedências; {v['blocked_count']} bloqueios)")
            for row in v['worst'][:2]:lines.append(f"    {row['quantity']}: {row['previous']:.5g} → {row['current']:.5g} {row['unit']}; Δ={row['absolute_change']:.5g}; limite={row['allowance']:.5g}")
            if v.get('blocked_categories'):lines.append('    Bloqueios: '+ '; '.join(f'{k}: {n}' for k,n in sorted(v['blocked_categories'].items())))
            for msg in v['blocked'][:2]:lines.append('    '+msg)
    return '\n'.join(lines)


def run_registered_convergence(config,registry,project,*,meshes=DEFAULT_MESHES,
                               limits=ConvergenceLimits(),audit_cases=None,polygon_floor_schedule=None):
    """Use identical frozen input, explicitly disable nominal mesh substitution."""
    from copy import deepcopy
    from .network_catalog import solve_registered_network
    cfg=deepcopy(config);reg=deepcopy(registry);p=deepcopy(project)
    if cfg.get('analysis_engine')!='opensees3d':raise NetworkError('Auditoria exige o motor OpenSeesPy 3D.')
    meshes=tuple(tuple(m) for m in meshes)
    schedule=None
    if polygon_floor_schedule is not None:
        if not audit_cases:raise NetworkError('Série poligonal explícita exige seleção de casos de auditoria.')
        divisions=tuple(validate_polygon_floor_divisions(v) for v in polygon_floor_schedule)
        if len(divisions)!=len(meshes) or any(b<a for a,b in zip(divisions,divisions[1:])):
            raise NetworkError('Série poligonal: um divisor por malha, sem diminuição.')
        schedule=dict(zip(meshes,divisions))
    def solve(nx,ny):
        variant=deepcopy(cfg);variant.update(mesh_nx=nx,mesh_ny=ny,auto_mesh_recovery=False,recover_plate_sections=True)
        if schedule is not None:variant['polygon_floor_divisions']=schedule[nx,ny]
        return solve_registered_network(variant,reg,p,audit_cases=audit_cases)
    audit=run_convergence(solve,meshes,limits)
    if schedule is not None:
        audit['polygon_floor_schedule']=[dict(mesh=list(m),divisions=d) for m,d in schedule.items()]
        audit['polygon_floor_schedule_sha256']=sha256(_freeze(audit['polygon_floor_schedule']).encode()).hexdigest()
    audit['model']=cfg.get('name','Conjunto')
    audit['config_sha256']=sha256(_freeze(cfg).encode()).hexdigest()
    audit['scope']='TODAS AS COMBINAÇÕES' if audit_cases is None else 'AMOSTRA EXPLÍCITA — NÃO É ENVOLVENTE INTEGRAL'
    audit['selected_cases']=None if audit_cases is None else sorted(map(str,audit_cases))
    audit['selected_cuts']=cfg.get('audit_cut_selection')
    if cfg.get('audit_cut_selection') is not None:audit['scope']='AMOSTRA EXPLÍCITA DE SECÇÕES — NÃO É QUALIFICAÇÃO INTEGRAL'
    if audit_cases is not None or cfg.get('audit_cut_selection') is not None:
        audit['recommended_mesh']=None
        audit['status']='AMOSTRA — '+audit['status']
    return audit
