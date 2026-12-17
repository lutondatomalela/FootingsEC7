"""Ponte auditável entre cadastro e redes de vigas (sem inventar ações)."""
from __future__ import annotations
from dataclasses import asdict
from math import hypot, isfinite, radians, cos, sin, isclose
from .foundation_network import NetworkPad,NetworkBeam,NetworkLoad,NetworkError,solve_network
from .extended import (ExtendedProject,_core_line_resultants,_strip_resultant,
                       _combined_resultant,_core_resultant,_reactions_by_case)
from .inputs import reaction_to_action
from .data import Geometry,ActionSet
from .action_reference import base_moments, audit_reference_levels
from .foundation import foundation_distributed_load
from . import calc as engine


def proposed_pad_geometry(entry, coords, ks=15000.):
    """Apenas proposta de implantação: corrigir manualmente antes da análise."""
    node_ids=entry.get('nodes',[])
    available=[coords[n] for n in node_ids if n in coords]
    if not available:
        raise NetworkError(f"{entry['name']}: sem coordenadas; importe e confirme a implantação em XY.")
    center_x=(min(float(t['x']) for t in available)+max(float(t['x']) for t in available))/2
    center_y=(min(float(t['y']) for t in available)+max(float(t['y']) for t in available))/2
    if entry['kind']=='isolated':
        geo=Geometry(**entry['geometry'])
        center_x-=geo.column_offset_x;center_y-=geo.column_offset_y
        B,L,h=geo.B,geo.L,geo.h
    elif entry['kind'] in ('strip','core','combined'):
        ext=ExtendedProject.from_dict(entry['extended'])
        B,L,h=ext.B,ext.L,ext.h
        if ext.frame:
            return NetworkPad(entry['name'],float(ext.frame['origin_x']),float(ext.frame['origin_y']),B,L,float(ks),h,angle_deg=float(ext.frame['angle_deg']))
        if entry.get('linear_paths'):
            # Origem do contorno a partir dos nós associados às linhas, não da
            # média dos pontos (não fiável em malha irregular).
            pathids={n for path in entry['linear_paths'] for n in path['nodes']}
            points=[coords[n] for n in pathids if n in coords]
            if len(points)!=len(pathids):
                raise NetworkError(f"{entry['name']}: há nós da polilinha sem coordenadas.")
            center_x=(min(float(t['x']) for t in points)+max(float(t['x']) for t in points))/2
            center_y=(min(float(t['y']) for t in points)+max(float(t['y']) for t in points))/2
        elif entry.get('placement'):
            # Esta proposta pode não corresponder à geometria de toda a placa;
            # confirmação das posições é obrigatória no editor de redes.
            center_x=float(entry['placement']['origin_x']);center_y=float(entry['placement']['origin_y'])
    else:
        raise NetworkError('Uma rede só pode conter sapatas (isoladas, duplas, corridas e núcleos).')
    return NetworkPad(entry['name'],center_x,center_y,B,L,float(ks),h)


class _ReactionIndex:
    """Immutable during a solve; preserve duplicate/active-row checks and order."""
    def __init__(self,cfg):
        self.by_node={};self.by_case={}
        self.groups=[(kind,engine.parse_case_spec(getattr(cfg,key))) for kind,key in (
            ('ELS_QP','sls_quasi_permanent_cases'),('ELS_F','sls_frequent_cases'),('ELS_C','sls_cases'))]
        for row in cfg.rows:
            if row.active:
                self.by_node.setdefault(str(row.node),[]).append(row)
                self.by_case.setdefault((str(row.node),row.case),[]).append(row)
    def kind(self,case):return next((k for k,ids in self.groups if case in ids),'ELU')


def _entry_reactions(entry, project, *, reaction_index=None):
    """Sem envelopes e sem combinatórias implícitas: ações concomitantes."""
    if entry['kind']=='isolated':
        g=Geometry(**entry['geometry']);node=entry['nodes'][0]
        idx=reaction_index if reaction_index is not None else _ReactionIndex(project.reaction_table)
        rows=idx.by_node.get(str(node),[])
        if not rows:raise NetworkError(f"{entry['name']}: sem reações nodais activas.")
        cases=set()
        for r in rows:
            if r.case in cases:raise NetworkError(f'{entry["name"]}: caso nodal repetido {r.case}.')
            cases.add(r.case)
            a=reaction_to_action(r,project.reaction_table)
            kind=idx.kind(r.case)
            mx,my=base_moments(a.Mx,a.My,a.Hx,a.Hy,g.h if getattr(project,'action_reference_policy','registered')=='footing_top' else g.action_height_above_base)
            yield NetworkLoad(entry['name'],r.case,kind,a.N,
                              mx+a.N*g.column_offset_y,
                              my+a.N*g.column_offset_x,
                              a.Hx,a.Hy,a.Mz+g.column_offset_x*a.Hy-g.column_offset_y*a.Hx)
    elif entry['kind'] in ('strip','core','combined'):
        ext=ExtendedProject.from_dict(entry['extended'])
        if getattr(project,'action_reference_policy','registered')=='footing_top':ext.reference_height=ext.h
        if ext.core_line_cases:
            raw=_core_line_resultants(ext)
        elif ext.kind=='strip' and ext.line_cases:
            raw=[(r.case,r.kind,_strip_resultant(ext,r),None) for r in ext.line_cases]
        else:
            try:
                raw=[]
                for case,kind,acts in _reactions_by_case(ext,project,engine):
                    result=_combined_resultant(ext,acts) if ext.kind=='combined' or ext.supports else _core_resultant(ext,acts)
                    raw.append((case,kind,result,acts))
            except (ValueError,KeyError) as exc:
                raise NetworkError(f'{entry["name"]}: reacções nodais incompletas: {exc}') from exc
        if not raw:raise NetworkError(f"{entry['name']}: sem ações guardadas.")
        for case,kind,act,_ in raw:
            # Segmented line resultants are returned in the local frame by
            # _core_line_resultants. The network equilibrium uses global XY.
            if ext.core_line_cases and ext.frame:
                theta=radians(float(ext.frame['angle_deg']));c,s=cos(theta),sin(theta)
                act=dict(act,Hx=c*act['Hx']-s*act['Hy'],Hy=s*act['Hx']+c*act['Hy'],
                         My=c*act['My']-s*act['Mx'],Mx=s*act['My']+c*act['Mx'])
            yield NetworkLoad(entry['name'],case,kind,act['N'],act['Mx'],act['My'],act['Hx'],act['Hy'],act['Mz'])
    else:
        raise NetworkError('Referência inválida a elemento que não é fundação.')



def _check_rotated_member(entry,pad):
    ext=entry.get('extended',{});frame=ext.get('frame',{})
    angle=float(frame.get('angle_deg',0.))
    if max(abs(angle),abs(pad.angle_deg))<=1e-8:return
    if entry.get('kind')!='strip' or not ext.get('core_line_cases') or not ext.get('walls') or ext.get('supports'):
        raise NetworkError(f'{pad.name}: rotação só suportada para sapata corrida com cargas lineares por troço.')
    if not all(isclose(float(a),float(b),rel_tol=0,abs_tol=1e-8) for a,b in (
        (angle,pad.angle_deg),(frame['origin_x'],pad.x),(frame['origin_y'],pad.y),
        (ext['B'],pad.B),(ext['L'],pad.L))):
        raise NetworkError(f'{pad.name}: geometria rodada do conjunto difere do cadastro. Sincronize a implantação das ligações.')


def _registered_spatial_sources(entry,project,pad,case,kind,*,reaction_index=None):
    """Transform source positions to global XY; intrinsic imported actions stay global.

    Rotation is qualified here only for segmented wall loads with matching
    registered origin and orientation. Other source types remain guarded.
    """
    _check_rotated_member(entry,pad)
    t=radians(pad.angle_deg);ct,st=cos(t),sin(t)
    result=[]
    def push(shape,source,n,mx,my,x1=0.,y1=0.,x2=0.,y2=0.,hx=0.,hy=0.,mz=0.):
        vals=(n,mx,my,x1,y1,x2,y2,hx,hy,mz)
        if not all(isfinite(float(t)) for t in vals):
            raise NetworkError(f'{pad.name} / {source}: carregamento não finito.')
        result.append(dict(shape=shape,source=source,N_kN=float(n),Mx_kNm=float(mx),My_kNm=float(my),
                 Hx_kN=float(hx),Hy_kN=float(hy),Mz_kNm=float(mz),
                 x1=pad.x+ct*float(x1)-st*float(y1),y1=pad.y+st*float(x1)+ct*float(y1),
                 x2=pad.x+ct*float(x2)-st*float(y2),y2=pad.y+st*float(x2)+ct*float(y2)))
    cfg=project.reaction_table
    idx=reaction_index if reaction_index is not None else _ReactionIndex(cfg)
    if entry['kind']=='isolated':
        geo=Geometry(**entry['geometry']);node=str(entry['nodes'][0])
        rows=idx.by_case.get((node,case),[])
        if len(rows)!=1:raise NetworkError(f'{pad.name}: reação do nó {node} não é única no caso {case}.')
        a=reaction_to_action(rows[0],cfg)
        mx,my=base_moments(a.Mx,a.My,a.Hx,a.Hy,geo.h if getattr(project,'action_reference_policy','registered')=='footing_top' else geo.action_height_above_base)
        push('point',f'REACAO_NODAL:{node}',a.N,mx,my,
             geo.column_offset_x,geo.column_offset_y,hx=a.Hx,hy=a.Hy,mz=a.Mz)
        return result
    ext=ExtendedProject.from_dict(entry['extended'])
    if getattr(project,'action_reference_policy','registered')=='footing_top':ext.reference_height=ext.h
    if entry.get('wall_axis_eccentricity') and ext.walls:
        from .site_plan_geometry import physical_wall_eccentricity
        audit=physical_wall_eccentricity(entry,
            getattr(project,'node_coordinates',{}),ext.walls)
        if audit and audit['status']=='stale':
            raise NetworkError(f"{pad.name}: a confirmação da excentricidade física da parede "
                               'não corresponde à geometria actual. Reveja e confirme no cadastro.')
        if entry['wall_axis_eccentricity'].get('actions_reference')=='imported_node':
            raise NetworkError(f'{pad.name}: momentos referidos ao nó fonte requerem transformação ' 
                               'de esforços validada; não redistribuir automaticamente no eixo da parede.')
    if ext.core_line_cases:
        # O ID fonte identifica uma série de forças por metro; a geometria
        # física de aplicação é o troço de parede guardado. Não transladar
        # novamente o momento N*e: _core_line_resultants já incorpora o
        # braço do carregamento físico. O referencial dos momentos intrínsecos
        # importados requer confirmação documental separada.
        for idx,w in enumerate(ext.walls):
            if not w.source_id or w.source_id not in ext.core_line_cases:
                raise NetworkError(f'{pad.name}: troço {idx+1} sem ID de reacção linear.')
            rows=[r for r in ext.core_line_cases[w.source_id] if r.case==case]
            if len(rows)!=1:raise NetworkError(f'{pad.name}: reacção linear ID {w.source_id}'
                                              f' não única no caso {case}.')
            r=rows[0]
            seg_len=hypot(w.x2-w.x1,w.y2-w.y1)
            if seg_len<=1e-9:raise NetworkError(f'{pad.name}: troço {idx+1} sem comprimento.')
            mx,my=base_moments(r.Mx_per_m,r.My_per_m,r.Hx_per_m,r.Hy_per_m,ext.reference_height)
            push('line',f'REACAO_LINEAR:{w.source_id}:SEG{idx+1}',
                 r.N_per_m*seg_len,mx*seg_len,my*seg_len,
                 w.x1,w.y1,w.x2,w.y2,
                 hx=r.Hx_per_m*seg_len,hy=r.Hy_per_m*seg_len,mz=r.Mz_per_m*seg_len)
        return result
    if ext.kind=='strip' and ext.line_cases:
        rows=[r for r in ext.line_cases if r.case==case]
        if len(rows)!=1:raise NetworkError(f'{pad.name}: caso linear uniforme {case} não único.')
        r=rows[0];length=ext.effective_wall_length
        mx,my=base_moments(r.Mx_per_m,r.My_per_m,r.Hx_per_m,r.Hy_per_m,ext.reference_height)
        push('line',f'REACAO_LINEAR_UNIFORME:{ext.line_source_id or ext.name}',
             r.N_per_m*length,mx*length,my*length,
             ext.wall_x,ext.wall_y-length/2,ext.wall_x,ext.wall_y+length/2,
             hx=r.Hx_per_m*length,hy=r.Hy_per_m*length,mz=r.Mz_per_m*length)
        return result
    if ext.supports:
        supported=[str(v.node) for v in ext.supports]
        for sp in ext.supports:
            rows=idx.by_case.get((str(sp.node),case),[])
            if len(rows)!=1:raise NetworkError(f'{pad.name}: nó {sp.node} sem caso único {case}.')
            a=reaction_to_action(rows[0],cfg)
            mx,my=base_moments(a.Mx,a.My,a.Hx,a.Hy,ext.reference_height)
            push('point',f'REACAO_NODAL:{sp.node}',a.N,mx,my,sp.x,sp.y,
                 hx=a.Hx,hy=a.Hy,mz=a.Mz)
        return result
    raise NetworkError(f'{pad.name}: sem distribuição de origem reconstruível. '
                       'É necessário importar troços lineares ou os nós estruturais individuais. '
                       'Não substituir a resultante global por uma distribuição inventada.')



def _supplemental_points(config, entries, project, pads):
    """Cargas nodais ADICIONAIS a reações lineares, com confirmação explícita.

    Não infere cargas apenas por um pilar cair em planta. As origens devem ser
    independentes das reações lineares (verificação documental do projectista).
    Requer todas as combinações, posições no contorno e classes ELU/ELS iguais.
    Devolve (mapa [fundação,caso,classe] -> NetworkLoad, fontes por chave).
    Referências: NP EN 1997-1 §6.5 (cargas e equilíbrio); NP EN 1992-1-1
    §§6.5, 9.8 (transferência e pormenorização continuam por verificar).
    """
    import math
    from .network_footprint import in_footprint, footprint_vertices
    rows=config.get('supplemental_nodal_loads', [])
    if not rows:
        return {}, {}
    if config.get('spatial_load_mode') != 'physical' or config.get('analysis_engine') != 'opensees3d':
        raise NetworkError('Cargas nodais complementares exigem OpenSeesPy 3D e aplicação physical.')
    if not isinstance(rows,list):
        raise NetworkError('Associação de pilares: lista inválida.')
    registry={e['name']:e for e in entries}
    pad_index={p.name:p for p in pads}
    coordinates={str(k):v for k,v in getattr(project,'node_coordinates',{}).items()}
    nodal_by_id={}
    for r in project.reaction_table.rows:
        if not r.active:continue
        nodal_by_id.setdefault(str(r.node), []).append(r)
    grouped={}
    seen_nodes={}
    for item in rows:
        if not isinstance(item,dict):raise NetworkError('Pilar adicional: registo inválido.')
        foundation=str(item.get('foundation','')).strip()
        node=str(item.get('node','')).strip()
        raw_ref=item.get('independence_reference');ref=raw_ref.strip() if isinstance(raw_ref,str) else ''
        if item.get('confirmed_independent') is not True or not ref:
            raise NetworkError(f'{foundation}/{node}: confirmar documentalmente que a reacção nodal '
                'NÃO está incluída nas reacções lineares; indique justificação/fonte não vazia.')
        if foundation not in pad_index or foundation not in registry:
            raise NetworkError(f'Pilar {node}: fundação {foundation} não pertence à rede.')
        entry=registry[foundation]
        ext=ExtendedProject.from_dict(entry['extended']) if entry.get('extended') else None
        if not ext or not (ext.core_line_cases or ext.line_cases):
            raise NetworkError(f'{foundation}: cargas nodais adicionais requerem cargas lineares cadastradas.')
        used=set(map(str,entry.get('nodes', [])))
        if ext.global_node:used.add(str(ext.global_node))
        used.update(str(s.node) for s in ext.supports)
        used.update(str(w.source_id) for w in ext.walls if w.source_id)
        if node in used:
            raise NetworkError(f'{foundation}: nó {node} já pertence às origens existentes (risco de duplicação).')
        if node in seen_nodes:
            raise NetworkError(f'Nó pontual {node} associado mais de uma vez: {seen_nodes[node]} / {foundation}.')
        seen_nodes[node]=foundation
        if node not in coordinates:
            raise NetworkError(f'Pilar {node}: faltam coordenadas XYZ importadas.')
        c=coordinates[node]
        try:x,y=float(c['x']),float(c['y'])
        except (KeyError,ValueError,TypeError) as exc:
            raise NetworkError(f'Pilar {node}: coordenadas XY inválidas.') from exc
        if not all(math.isfinite(v) for v in (x,y)):
            raise NetworkError(f'Pilar {node}: coordenadas não finitas.')
        pad=pad_index[foundation]
        # Reactions are global; only the geometric containment test is local.
        theta=radians(pad.angle_deg);ct,st=cos(theta),sin(theta)
        dx,dy=x-pad.x,y-pad.y
        lx,ly=ct*dx+st*dy,-st*dx+ct*dy
        vertices=footprint_vertices(pad.footprint_local,pad.B,pad.L) or (
            (-pad.B/2,-pad.L/2),(pad.B/2,-pad.L/2),
            (pad.B/2,pad.L/2),(-pad.B/2,pad.L/2))
        if not in_footprint(vertices,lx,ly):
            raise NetworkError(f'Pilar {node}: posição ({x:.3f},{y:.3f}) fora da base física {foundation}.')
        matching=nodal_by_id.get(node,[])
        if not matching:
            raise NetworkError(f'Pilar {node}: não existem reacções nodais activas.')
        cases={}
        for row in matching:
            if row.case in cases:
                raise NetworkError(f'Pilar {node}: reação duplicada na combinação {row.case}.')
            cases[row.case]=row
        grouped.setdefault(foundation, []).append((node,x,y,ext,ref,cases))
    totals={};sources={}
    cfg=project.reaction_table
    groups={'ELS_C':engine.parse_case_spec(cfg.sls_cases),
            'ELS_F':engine.parse_case_spec(cfg.sls_frequent_cases),
            'ELS_QP':engine.parse_case_spec(cfg.sls_quasi_permanent_cases)}
    for foundation,points in grouped.items():
        entry=registry[foundation]
        ext=points[0][3]
        if ext.core_line_cases:
            linear={r.case:r.kind for rs in ext.core_line_cases.values() for r in rs}
        else:
            linear={r.case:r.kind for r in ext.line_cases}
        for node,x,y,ext,ref,cases in points:
            if set(cases)!=set(linear):
                raise NetworkError(f'{foundation}/{node}: combinações nodais e lineares diferentes; '
                                   f'nodais sem linha {sorted(set(cases)-set(linear))[:6]}, '
                                   f'linha sem nodais {sorted(set(linear)-set(cases))[:6]}.')
            for case,row in cases.items():
                kind=linear[case]
                classified=next((k for k,nums in groups.items() if case in nums),'ELU')
                if kind!=classified:
                    raise NetworkError(f'{foundation}/{node}: caso {case} {kind} nas paredes '
                                       f'e {classified} nas reacções nodais. Reveja a classificação ELU/ELS.')
                a=reaction_to_action(row,cfg)
                # braço de força vertical no referencial da base; momentos já
                # transferidos verticalmente pela altura de referência.
                dx,dy=x-pad_index[foundation].x,y-pad_index[foundation].y
                mx0,my0=base_moments(a.Mx,a.My,a.Hx,a.Hy,ext.h if getattr(project,'action_reference_policy','registered')=='footing_top' else ext.reference_height)
                mx=mx0+a.N*dy
                my=my0+a.N*dx
                mz=a.Mz+dx*a.Hy-dy*a.Hx
                key=(foundation,case,kind)
                old=totals.get(key)
                if old is None:old=NetworkLoad(foundation,case,kind,0.,0.,0.,0.,0.,0.)
                totals[key]=NetworkLoad(foundation,case,kind,
                    old.N_kN+a.N,old.Mx_kNm+mx,old.My_kNm+my,
                    old.Hx_kN+a.Hx,old.Hy_kN+a.Hy,old.Mz_kNm+mz)
                sources.setdefault(key,[]).append(dict(shape='point',
                    source=f'REACAO_NODAL_ADICIONAL:{node}:REF:{ref}',N_kN=a.N,
                    Mx_kNm=mx0,My_kNm=my0,
                    Hx_kN=a.Hx,Hy_kN=a.Hy,Mz_kNm=a.Mz,
                    x1=x,y1=y,x2=x,y2=y))
    return totals,sources

def foundation_node_matches(node, entries, coordinates, *, candidate_names=None):
    """Identify physical-joint parent without mistaking wall-source IDs for all joints.

    Explicit cadastral membership takes priority. Otherwise unique geometric
    containment is proposed, NOT certified as physical connection. A rectangular
    bounding footprint for a curved core is only a geometric approximation.
    """
    from .network_footprint import footprint_vertices, in_footprint
    node=str(node).strip()
    coords={str(k):v for k,v in (coordinates or {}).items()}
    if node not in coords:
        raise NetworkError(f'Nó {node}: coordenadas XYZ não importadas.')
    v=coords[node]
    if not all(k in v for k in ('x','y','z')):
        raise NetworkError(f'Nó {node}: coordenadas XYZ incompletas.')
    allowed=set(candidate_names) if candidate_names is not None else None
    candidates=[e for e in entries if e.get('kind') in ('isolated','combined','strip','core')
                or ('kind' not in e and 'nodes' in e)]
    if allowed is not None:
        candidates=[e for e in candidates if e['name'] in allowed]
    direct=[(e,'cadastral') for e in candidates if node in [str(n) for n in e.get('nodes',[])]]
    if direct: return direct
    found=[]
    for e in candidates:
        try: p=proposed_pad_geometry(e,coords)
        except (NetworkError,KeyError,ValueError,TypeError):continue
        dx=float(v['x'])-p.x;dy=float(v['y'])-p.y
        # The catalogue footprint has no automatic guarantee for curved cores.
        from math import radians,cos,sin
        a=radians(p.angle_deg)
        lx=cos(a)*dx+sin(a)*dy;ly=-sin(a)*dx+cos(a)*dy
        eps=0.00001
        if abs(lx)>p.B/2+eps or abs(ly)>p.L/2+eps:continue
        fp=(e.get('network_footprint_local') or e.get('footprint_local'))
        if fp is not None:
            outline=footprint_vertices(fp,p.B,p.L)
            if not in_footprint(outline,lx,ly):continue
            source='contorno_fisico'
        else:
            source='caixa_envolvente'
        found.append((e,source))
    return found


def concrete_ecm_mpa(fck_mpa):
    """EN 1992-1-1:2004 §3.1.3(2), Table 3.1: Ecm=22(fcm/10)^0.3 GPa.

    Secant modulus at 28d for quartzite reference aggregate, with fcm=fck+8.
    Aggregate correction and long-term effective stiffness remain separate.
    """
    f=float(fck_mpa)
    if not isfinite(f) or not 12<=f<=90:
        raise NetworkError('Ecm automático: fck fora do intervalo C12/15–C90/105; confirmar dados.')
    return 22000.*((f+8.)/10.)**.3


def _physical_endpoint(spec, parent, *, entries, coordinates, members=None):
    """Resolve the physical beam attachment with no invented nodal actions.

    Accepted identifiers: imported ID, CENTRO, XY(x,y) in global metres.
    Coordinates are checked against the *current network geometry*, not a
    potentially stale foundation rectangle in the original registry.
    """
    from math import cos, sin, radians
    from .network_footprint import footprint_vertices, in_footprint
    import re
    raw=str(spec or '').strip()
    item=next((e for e in entries if e['name']==parent),None)
    if item is None:
        raise NetworkError(f'{parent}: fundação não existente no cadastro.')
    configured=next((m for m in (members or []) if m['name']==parent),None)
    if configured is not None:
        p=NetworkPad(**{k:v for k,v in configured.items() if k in NetworkPad.__dataclass_fields__})
    else:
        try:p=proposed_pad_geometry(item,coordinates)
        except (KeyError,NetworkError,ValueError,TypeError):p=None

    # The imported node Z is NOT the foundation/beam interface elevation.
    # CENTRO/XY specify only a plan location. Never invent Z=0 for them:
    # the false default would be mistaken for a real level, rejecting otherwise
    # valid planar joints whenever a second endpoint is an imported node.
    source_z=None
    if raw.upper() in ('CENTRO','CENTER'):
        if p is None:raise NetworkError(f'{parent}: sem geometria para determinar o CENTRO.')
        kind='CENTRO';x,y=float(p.x),float(p.y)
    elif re.fullmatch(r'XY\s*\(\s*[+-]?\d+(?:\.\d+)?\s*,\s*[+-]?\d+(?:\.\d+)?\s*\)',raw,re.I):
        parts=raw[raw.index('(')+1:raw.rindex(')')].split(',')
        x,y=map(float,parts);kind=f'XY({x:.6f},{y:.6f})'
    else:
        coords={str(k):v for k,v in (coordinates or {}).items()}
        if raw not in coords:
            raise NetworkError(f'{parent}: nó {raw} sem coordenadas XYZ importadas. Use CENTRO ou XY(x,y).')
        matched=foundation_node_matches(raw,entries,coords)
        if len(matched)!=1 or matched[0][0]['name']!=parent:
            raise NetworkError(f'{parent}: nó {raw} não pertence inequivocamente à fundação '
                               f'(encontradas: {[e["name"] for e,_ in matched]}).')
        xyz=coords[raw]
        if not all(k in xyz for k in ('x','y','z')):
            raise NetworkError(f'{parent}: nó {raw} sem coordenadas XYZ completas.')
        x,y=float(xyz['x']),float(xyz['y']);kind=raw
        source_z=float(xyz['z'])
        if not isfinite(source_z):
            raise NetworkError(f'{parent}: nó {raw} com cota Z não finita.')
    if p is None:return kind,x,y,source_z
    dx,dy=x-p.x,y-p.y
    t=radians(p.angle_deg)
    lx=cos(t)*dx+sin(t)*dy;ly=-sin(t)*dx+cos(t)*dy
    if abs(lx)>p.B/2+1e-8 or abs(ly)>p.L/2+1e-8:
        raise NetworkError(f'{parent}: ponto {raw} fora da base actual (x_local={lx:.3f}; y_local={ly:.3f} m).')
    polygon=footprint_vertices(p.footprint_local,p.B,p.L)
    if polygon is not None and not in_footprint(polygon,lx,ly):
        raise NetworkError(f'{parent}: ponto {raw} fora do contorno físico da sapata.')
    return kind,x,y,source_z


def resolve_network_joint_beams(rows, entries, coordinates, *, members=None):
    """Resolve node / geometric-centre / user-specified XY attachments.

    When no endpoint is specified on either side, the historic centre-centre
    connection remains readable. Mixed nodes/CENTRO/XY are explicit physical
    endpoints, with the same exact ShellMITC4 mesh-junction treatment.
    """
    byname={e['name']:e for e in entries}
    resolved=[]
    for row in rows:
        data=dict(row)
        node_a=str(data.get('start_node') or '').strip()
        node_b=str(data.get('end_node') or '').strip()
        start,end=str(data['start']),str(data['end'])
        if start not in byname or end not in byname:
            raise NetworkError(f'{start}–{end}: fundação inexistente no cadastro.')
        if node_a or node_b:
            if not (node_a and node_b):
                raise NetworkError(f'{start}–{end}: indique ambos os extremos (ID, CENTRO ou XY(x,y)).')
            kind_a,ax,ay,z_a=_physical_endpoint(node_a,start,entries=entries,
                                                 coordinates=coordinates,members=members)
            kind_b,bx,by,z_b=_physical_endpoint(node_b,end,entries=entries,
                                                 coordinates=coordinates,members=members)
            # This 2-cm tolerance concerns only TWO actual imported structural
            # elevations. A geometric CENTRO/XY is an XY joint in the idealised
            # common ShellMITC4 plane and has NO evidenced Z to compare with.
            # The model cannot certify actual connection level or vertical offsets.
            if z_a is not None and z_b is not None and abs(z_a-z_b)>.02:
                raise NetworkError(f'{start}–{end}: nós importados a cotas distintas '
                                   f'(Z_A={z_a:.3f}, Z_B={z_b:.3f} m); '
                                   'offsets verticais não modelados. Confirme as cotas '
                                   'efectivas de ligação da viga às duas fundações.')
            data.update(start_node=kind_a,end_node=kind_b,
                        start_x=ax,start_y=ay,end_x=bx,end_y=by)
        else:
            for key in ('start_x','start_y','end_x','end_y'):data.pop(key,None)
        resolved.append(data)
    return resolved

def check_case_provenance_for_mixed_network(entries, project):
    """Fail closed when explicit ELS class from line sources contradicts node case setup.

    Case numbers themselves have no normative meaning. The line-case kind must
    remain consistent with the classification configured for nodal reactions.
    """
    if not any(e.get('kind')=='isolated' for e in entries):return
    cfg=project.reaction_table
    categories={'ELS_C':engine.parse_case_spec(cfg.sls_cases),
                'ELS_F':engine.parse_case_spec(cfg.sls_frequent_cases),
                'ELS_QP':engine.parse_case_spec(cfg.sls_quasi_permanent_cases)}
    bad=set()
    for e in entries:
        if e.get('kind') not in ('core','strip','combined'):continue
        ext=ExtendedProject.from_dict(e['extended'])
        groups=list(ext.core_line_cases.values())
        if ext.line_cases:groups.append(ext.line_cases)
        for group in groups:
            for record in group:
                if record.kind in categories and record.case not in categories[record.kind]:
                    bad.add((str(record.case),record.kind))
    if bad:
        badtext=', '.join(f'{case}={kind}' for case,kind in sorted(bad))
        raise NetworkError('Combinações com classe incompatível entre reacções lineares e nodais: '
                           +badtext+'. Configure na aba Ações os casos ELS '
                           '(característicos/frequentes/quase permanentes) antes de calcular a rede. '
                           'É proibido reclassificá-los silenciosamente como ELU.')


def solve_registered_network(config: dict, entries: list, project, *, audit_cases=None, response_checkpoint_dir=None, case_workers=1, native_archive_dir=None):
    """Config = {name, members:[{name,x,y,B,L,h,ks_kN_m3}], beams:[], self_weight_factor}."""
    from .calculation_progress import report
    report('Preparação do modelo',detail='Validação do cadastro, ações e ligações')
    if not isinstance(config,dict):raise NetworkError('Definição de rede inválida.')
    if native_archive_dir is not None and (
        not audit_cases or config.get('analysis_engine')!='opensees3d'
        or config.get('spatial_load_mode')!='physical'
        or config.get('experimental_union_weight') is not True
        or config.get('experimental_continuous_shell_coplanar') is not True
        or config.get('mesh_engine','legacy_reference')!='legacy_reference'
        or type(case_workers) is not int or not 1<=case_workers<=4
        or any(config.get(k) for k in ('embedded_beam_names',
            'experimental_continuous_shell_step','recover_plate_sections','audit_joint_hook_layout',
            'audit_cut_selection','continuity_pairs','conform_local_strips','full_partition_audit'))
    ):
        raise NetworkError('Campanha nativa exige auditoria física OpenSees explícita, topo comum e peso da união, sem opções legadas.')
    mesh_engine=config.get("mesh_engine","legacy_reference")
    if mesh_engine not in ("legacy_reference","native_block2d","native_mixed"):raise NetworkError("Gerador de malha desconhecido.")
    if mesh_engine in ("native_block2d","native_mixed") and (not audit_cases or config.get("analysis_engine")!="opensees3d"):
        raise NetworkError("Motor nativo em Gate 4A: apenas auditoria explícita de casos, sem dimensionamento.")
    if config.get('experimental_continuous_joint_conforming_members') is not None and not config.get('experimental_continuous_joint_conforming'):raise NetworkError('Rede T3: seleção conforme exige auditoria explícita.')
    if config.get('experimental_continuous_joint_conforming') and config.get('experimental_continuous_joint_extension_m') is None:raise NetworkError('Rede T3: secções conformes exigem auditoria de ligações.')
    if config.get('experimental_continuous_joint_extension_m') is not None:
        from .continuous_joint_evidence import validate_extension
        validate_extension(config['experimental_continuous_joint_extension_m'])
        if config.get('experimental_continuous_shell_step') is None or not audit_cases or config.get('analysis_engine')!='opensees3d':
            raise NetworkError('Auditoria das ligações T3 exige modelo contínuo experimental e casos explícitos.')
    if config.get('experimental_union_weight') and (not audit_cases or config.get('analysis_engine')!='opensees3d'):
        raise NetworkError('Peso união experimental: apenas auditoria OpenSees com seleção explícita de casos.')
    if config.get('audit_joint_hook_layout') is True and (not audit_cases or config.get('analysis_engine')!='opensees3d'):
        raise NetworkError('Pesquisa de dobras: apenas auditoria OpenSees com seleção explícita de casos.')
    from .network_polygon_mesh import validate_polygon_floor_divisions
    polygon_floor_divisions=validate_polygon_floor_divisions(config.get('polygon_floor_divisions',32))
    if polygon_floor_divisions!=32 and (not audit_cases or config.get('analysis_engine')!='opensees3d' or config.get('auto_mesh_recovery',True)):
        raise NetworkError('Refinamento poligonal explícito: apenas auditoria OpenSees com seleção de casos e recuperação automática desativada.')
    if config.get('audit_cut_selection') is not None and (not audit_cases or config.get('analysis_engine')!='opensees3d' or config.get('auto_mesh_recovery',True)):
        raise NetworkError('Seleção de estações: apenas auditoria OpenSees com seleção de casos e recuperação automática desativada.')
    # Nonzero local normal refinement is an explicitly scoped audit. Do not
    # silently accept it in a production solve or silently ignore it without
    # complementary partitions and a fixed contact policy.
    try:depth_requested=float(config.get('trace_refinement_depth_m',0.))
    except (TypeError,ValueError,OverflowError) as exc:raise NetworkError('Profundidade de refinamento inválida.') from exc
    if not isfinite(depth_requested) or depth_requested<0:raise NetworkError('Profundidade de refinamento inválida.')
    if depth_requested and (not audit_cases or not config.get('audit_cut_selection') or config.get('analysis_engine')!='opensees3d' or config.get('auto_mesh_recovery',True) or not config.get('full_partition_audit') or not config.get('conform_local_strips') or config.get('contact_policy','auto') not in ('ENT','ASDimplex','Contact3D')):
        raise NetworkError('Refinamento normal explícito: apenas auditoria dirigida de estações e casos, partições complementares e contacto fixo, sem recuperação automática.')
    names=[r['name'] for r in config.get('members',[])]
    independent=config.get("analysis_engine")=="opensees3d" and config.get("independent_mef") is True and len(names)==1 and not config.get("beams")
    if len(set(names))!=len(names) or (len(names)<2 and not independent):raise NetworkError('Indique pelo menos duas sapatas distintas, ou uma fundação no modo MEF independente explícito.')
    byname={e['name']:e for e in entries}
    from .network_dependencies import network_source_issues, network_components
    if config.get('member_source_signatures'):
        changes=network_source_issues(config,entries,getattr(project,'node_coordinates',{}))
        if changes:
            raise NetworkError('Rede com dados de origem alterados: '+'; '.join(changes)
                +'. Reabra e confirme a geometria antes de recalcular.')
    if len(network_components(config))>1:
        raise NetworkError('Rede desconexa: não é permitido calcular fundações sem ligação de viga física.')
    check_case_provenance_for_mixed_network([byname[n] for n in names if n in byname],project)
    pads=[];loads=[];nodes=set()
    reaction_index=_ReactionIndex(project.reaction_table)
    for raw in config['members']:
        n=raw['name']
        if n not in byname:raise NetworkError(f'Fundação {n} já não existe no cadastro.')
        item=byname[n]
        from .vertical_estimate import validate_record
        if n in config.get('ks_estimates',{}):validate_record(config['ks_estimates'][n],raw)
        if item['kind'] not in ('isolated','combined','strip','core'):
            raise NetworkError(f'{n}: não é uma fundação compatível.')
        overlap=nodes.intersection(item['nodes'])
        if overlap:raise NetworkError(f'{n}: nós {sorted(overlap)} partilhados por duas fundações — dupla contagem das reações.')
        nodes.update(item['nodes'])
        pads.append(NetworkPad(n,float(raw['x']),float(raw['y']),float(raw['B']),float(raw['L']),float(raw['ks_kN_m3']),float(raw['h']), angle_deg=float(raw.get('angle_deg',0.)),
                               Ecm_MPa=(concrete_ecm_mpa(project.materials.fck) if raw.get('Ecm_source')=='auto' else float(raw.get('Ecm_MPa',31000.))),nu=float(raw.get('nu',.2)),
                               footprint_local=(tuple(tuple(v) for v in raw['footprint_local'])
                                                if raw.get('footprint_local') is not None else None)))
        _check_rotated_member(item,pads[-1])
        if abs(pads[-1].angle_deg)>1e-8 and (config.get('analysis_engine')!='opensees3d' or config.get('spatial_load_mode')!='physical'):
            raise NetworkError(f'{n}: base rodada exige OpenSeesPy 3D e aplicação física das ações.')
        loads.extend(_entry_reactions(item,project,reaction_index=reaction_index))
    from .point_supports import combined_config
    config=combined_config(config,entries,project)
    action_reference=audit_reference_levels(entries,getattr(project,'node_coordinates',{}),names,config.get('supplemental_nodal_loads',[]),policy=getattr(project,'action_reference_policy','registered'))
    additional_totals, additional_sources=_supplemental_points(config,entries,project,pads)
    if additional_totals:
        supplemental_ids={str(r['node']) for r in config.get('supplemental_nodal_loads', [])}
        overlap=nodes.intersection(supplemental_ids)
        if overlap:
            raise NetworkError('Pilares adicionais partilham nós já usados por outra fundação '
                'na rede (possível dupla contagem): '+', '.join(sorted(overlap)))
        loaded={(a.pad,a.case,a.kind):a for a in loads}
        for key,extra in additional_totals.items():
            if key not in loaded:
                raise NetworkError(f'{key[0]} / {key[1]}: caso linear de origem em falta.')
            a=loaded[key]
            loaded[key]=NetworkLoad(a.pad,a.case,a.kind,
                a.N_kN+extra.N_kN,a.Mx_kNm+extra.Mx_kNm,
                a.My_kNm+extra.My_kNm,a.Hx_kN+extra.Hx_kN,
                a.Hy_kN+extra.Hy_kN,a.Mz_kNm+extra.Mz_kNm)
        loads=list(loaded.values())
    resolved=resolve_network_joint_beams(config.get('beams',[]), entries,
        getattr(project,'node_coordinates',{}), members=config['members'])
    beams=[NetworkBeam(str(r['start']),str(r['end']),float(r['b']),float(r['h']),
             (concrete_ecm_mpa(project.materials.fck) if r.get('Ecm_source')=='auto' else float(r.get('Ecm_MPa',31000.))),float(r.get('nu',.2)),
             name=str(r.get('name','')),
             **{key:r[key] for key in ('start_node','end_node','start_x','start_y','end_x','end_y') if key in r})
           for r in resolved]
    from .network_plate_union import _embedded_beam_extra_height
    embedded_extra=_embedded_beam_extra_height(pads,beams,config.get('merged_plate_groups',[]),
        config.get('embedded_beam_names',[]))
    # A base isolada usa FZ + pesos permanentes - pressão hidrostática.
    # Reproduzir os fatores da análise individual nos casos C1/C2 para
    # permitir estudar EXPRESSAMENTE os casos com V_effective <= 0.
    # A classificação de casos por IDs NÃO prova proveniência DA1; relatório
    # permanece VERIFICAR e exige auditoria A1/A2 nas ações importadas.
    dead_scale=float(config.get('self_weight_factor',1.))
    if not 0<=dead_scale<=10:
        raise NetworkError('Multiplicador do peso próprio fora do intervalo [0,10].')
    nested = config.get('native_nested_union',False)
    if type(nested) is not bool or (nested and (native_archive_dir is None or not config.get('merged_plate_groups'))):
        raise NetworkError('União de espessuras distintas exige auditoria nativa e grupos explícitos.')
    area_data = {}
    base_by_name={p.name:p for p in pads}
    raw_by_id={}
    for a in loads:
        key=(a.pad,a.case,a.kind)
        if key in raw_by_id:raise NetworkError(f'{a.pad}: acções concomitantes duplicadas em {a.case}.')
        raw_by_id[key]=a
    mode=str(config.get('spatial_load_mode','concentrated'))
    if mode not in ('concentrated','physical'):
        raise NetworkError(f'Modo de distribuição de acções desconhecido: {mode}.')
    if mode=='physical' and str(config.get('analysis_engine','reduced'))!='opensees3d':
        raise NetworkError('Distribuição física de cargas exige OpenSeesPy 3D.')
    from .network_opensees3d import NetworkSpatialAction
    spatial_sources=[]
    variant_loads=[]
    if config.get('experimental_continuous_shell_step') is not None:
        if (config.get('experimental_continuous_shell_coplanar') is not True or audit_cases is None or mode!='physical' or not config.get('experimental_union_weight')
                or config.get('recover_plate_sections')):
            raise NetworkError('Rede contínua: confirmar cota comum; opção experimental apenas em auditoria explícita, modo physical, peso união e sem recuperação de secções legadas.')
    beam_dead_factors={}
    names_by_case={(a.case,a.kind) for a in loads}
    from .network_geo_checks import da1_variants,validate_da1_coverage
    validate_da1_coverage(project.reaction_table,names_by_case)
    full_cases=set(names_by_case)
    expected_variants=sum(len(da1_variants(project.reaction_table,case,kind)) for case,kind in full_cases)
    expected_elu=sum(len(da1_variants(project.reaction_table,case,kind)) for case,kind in full_cases if kind=='ELU')
    if audit_cases is not None:
        requested={str(v) for v in audit_cases}
        if not requested or not requested<={str(case) for case,_ in names_by_case}:
            raise NetworkError('Auditoria: casos solicitados ausentes no projeto.')
        names_by_case={v for v in names_by_case if str(v[0]) in requested}
    for case_index,(case,kind) in enumerate(sorted(names_by_case)):
        report('Preparação das ações',case_index,len(names_by_case),f'{case} · {kind}')
        variants=da1_variants(project.reaction_table,case,kind)
        for label,dead_factor in variants:
            # External beams in the 3D engine carry a true uniform element load.
            # Internal ribs and reduced engine retain the legacy lumped approximation.
            beam_dead_factors[(f"{case} {label}",kind)]=dead_factor*dead_scale
            beam_weight={n:0. for n in base_by_name}
            beam_mx={n:0. for n in base_by_name}
            beam_my={n:0. for n in base_by_name}
            beam_sources={n:[] for n in base_by_name}
            for b in beams:
                if str(config.get("analysis_engine","reduced"))=="opensees3d" and b.name not in embedded_extra:continue
                a=base_by_name[b.start];z=base_by_name[b.end]
                lx,ly=(b.start_x,b.start_y) if b.start_node else (a.x,a.y)
                rx,ry=(b.end_x,b.end_y) if b.end_node else (z.x,z.y)
                beam_height=embedded_extra[b.name] if b.name in embedded_extra else b.h
                w=b.b*beam_height*b.gamma_kN_m3*hypot(lx-rx,ly-ry)*.5*dead_factor*dead_scale
                beam_weight[b.start]+=w;beam_weight[b.end]+=w
                if mode=='physical':
                    for nm,x,y in ((b.start,lx,ly),(b.end,rx,ry)):
                        foundation=base_by_name[nm]
                        beam_mx[nm]+=w*(y-foundation.y)
                        beam_my[nm]+=w*(x-foundation.x)
                        beam_sources[nm].append(dict(shape='point',source=f'PESO_PROPRIO_VIGA:{b.name or b.start+"_"+b.end}',
                                            N_kN=w,x1=x,y1=y,x2=x,y2=y))
            for p in pads:
                a=raw_by_id.get((p.name,case,kind))
                if a is None:
                    continue  # Missing case stays blocked by solve_network
                source=byname[p.name]
                if source['kind']=='isolated':
                    geo=Geometry(**source['geometry'])
                else:
                    ext=ExtendedProject.from_dict(source['extended'])
                    geo=Geometry(**{**asdict(project.geometry),'B':p.B,'L':p.L,'h':p.h,'D':ext.D})
                geo.B=p.B;geo.L=p.L;geo.h=p.h
                if source['kind']=='isolated':
                    geo.D=Geometry(**source['geometry']).D
                from .network_footprint import footprint_area,footprint_centroid
                A=footprint_area(p)
                cx,cy=footprint_centroid(p)
                if native_archive_dir is not None and geo.gamma_concrete!=p.gamma_kN_m3:
                    raise NetworkError('Peso volúmico incompatível com a união nativa.')
                _,_,qdead=foundation_distributed_load(geo)
                upl=engine.water_pressure_at_base(geo,project.soil)*A
                if nested:
                    area_data[p.name]=(geo.D,geo.gamma_backfill,upl/A)
                area_weight=qdead*A*dead_factor*dead_scale-upl
                n_eff=a.N_kN + area_weight + beam_weight[p.name]
                variant_name=f'{case} {label}'
                variant_loads.append(NetworkLoad(p.name,variant_name,kind,n_eff,
                    a.Mx_kNm+beam_mx[p.name]+area_weight*(cy-p.y),
                    a.My_kNm+beam_my[p.name]+area_weight*(cx-p.x),
                    a.Hx_kN,a.Hy_kN,a.Mz_kNm))
                if mode=='physical':
                    entry=byname[p.name]
                    sources=_registered_spatial_sources(entry,project,p,case,kind,reaction_index=reaction_index)
                    sources.extend(additional_sources.get((p.name,case,kind),[]))
                    # Gross concrete/backfill weight minus hydrostatic uplift:
                    # uniform across the full contact surface, not at its centre.
                    sources.append(dict(shape='area',source='PESO_SAPATA_ATERRO_MENOS_IMPULSAO',
                        N_kN=area_weight))
                    sources.extend(beam_sources[p.name])
                    for src in sources:
                        spatial_sources.append(NetworkSpatialAction(p.name,variant_name,kind,**src))
    # Reações de contacto do solo são EFECTIVAS (q' = q_bruta - u).
    engine_name=str(config.get('analysis_engine','reduced'))
    if engine_name!='opensees3d' and any(p.footprint_local is not None for p in pads):
        raise NetworkError('Contorno ortogonal real exige análise opensees3d.')
    if any(b.start_node for b in beams) and engine_name!='opensees3d':
        raise NetworkError('Ligações a nós físicos exigem motor opensees3d; não usar o modelo reduzido.')
    if engine_name=='opensees3d':
        from .network_opensees3d import solve_network_opensees, NetworkFriction3D
        friction=None
        fc=config.get('friction_contact')
        if fc is not None:
            if not isinstance(fc,dict): raise NetworkError('Contacto com atrito: configuração inválida.')
            try:friction=NetworkFriction3D(float(fc['mu']),float(fc['kt_kN_m3']),str(fc['reference']),fc.get('by_pad',{}))
            except (KeyError,ValueError,TypeError) as exc:
                raise NetworkError('Contacto com atrito requer mu, kt_kN_m3 e referência.') from exc
            from .interface_estimate import PREFIX, uniform_ks, check_estimated_reference
            for pad in pads:
                local=friction.for_pad(pad.name)
                if local.reference.startswith(PREFIX):
                    try:check_estimated_reference(local.reference,local.mu,local.kt_kN_m3,pad.ks_kN_m3)
                    except ValueError as exc:raise NetworkError(f'{pad.name}: {exc}') from exc
        if native_archive_dir is not None:
            if nested:
                for group in config['merged_plate_groups']:
                    if any(n not in area_data for n in group) or len({area_data[n] for n in group}) != 1:
                        raise NetworkError('Profundidade, aterro ou impulsão incompatível na união.')
            from .native_registered import registered_campaign
            return registered_campaign(config,pads,beams,variant_loads,spatial_sources,
                beam_dead_factors,friction,action_reference,native_archive_dir,
                case_workers=case_workers,resume_from=response_checkpoint_dir)
        discrete_strip_plans=[]
        if mode=='physical' and config.get('recover_plate_sections') and config.get('local_strip_audit'):
            from .physical_plate_cuts import plan_member
            for pad in pads:
                entry=next(e for e in entries if e['name']==pad.name)
                if independent and entry['kind']=='isolated' and not config.get('conform_local_strips'):continue
                nominal=pad.h-float(entry.get('geometry',{}).get('c_nom',project.geometry.c_nom))-1.5*float(entry.get('geometry',{}).get('nominal_bar_diameter_mm',project.geometry.nominal_bar_diameter_mm))/1000
                if 0<nominal<pad.h:discrete_strip_plans.extend(plan_member(pad,entry,config,nominal,'d nominal fixo para auditoria discreta; não d adotado'))
        if config.get('audit_cut_selection') is not None:
            from .partition_audit import select_cut_plans
            discrete_strip_plans=select_cut_plans(discrete_strip_plans,config['audit_cut_selection'])
        if config.get('full_partition_audit'):
            if not config.get('conform_local_strips') or not discrete_strip_plans:
                raise NetworkError('Partições integrais exigem auditoria de faixas e malha conforme.')
            from .partition_audit import complementary_plans
            selected=config.get('partition_members')
            plans=[r for r in discrete_strip_plans if selected is None or r['member'] in selected]
            discrete_strip_plans.extend(complementary_plans(plans,pads))
            divisions=config.get('trace_refinement_divisions',0)
            if type(divisions) is not int or not 0<=divisions<=16:
                raise NetworkError('Refinamento dirigido: divisões inteiras de 0 a 16.')
            depth=float(config.get('trace_refinement_depth_m',0.))
            if not isfinite(depth) or depth<0 or (depth and divisions<2):
                raise NetworkError('Refinamento em zona: profundidade não negativa e pelo menos duas divisões.')
            base_mesh=config.get('trace_base_mesh')
            if base_mesh is not None and (not isinstance(base_mesh,(list,tuple)) or len(base_mesh)!=2 or any(type(v) is not int or v<4 or v>24 or v%2 for v in base_mesh) or not divisions):
                raise NetworkError('Malha base local: dois inteiros pares de 4 a 24; exige refinamento dirigido.')
            if divisions:
                for plan in discrete_strip_plans:
                    if plan.get('full_partition'):
                        plan['trace_refinement_divisions']=divisions
                        if depth:plan['trace_refinement_depth_m']=depth
                        if base_mesh is not None:plan['trace_base_mesh']=list(base_mesh)
        result=solve_network_opensees(str(config.get('name','Conjunto')),pads,beams,variant_loads,
                   self_weight_factor=0.,beam_dead_factors=beam_dead_factors,nx=int(config.get('mesh_nx',8)),ny=int(config.get('mesh_ny',4)),
                   spatial_actions=spatial_sources if mode=='physical' else None,
                   friction_contact=friction,
                   recover_plate_sections=bool(config.get('recover_plate_sections',False)),
                   continuity_pairs=config.get('continuity_pairs',[]),
                   merged_plate_groups=config.get('merged_plate_groups',[]),
                   embedded_beam_names=config.get('embedded_beam_names',[]),
                   auto_mesh_recovery=config.get('auto_mesh_recovery',True),allow_independent=independent,discrete_strip_plans=discrete_strip_plans,conform_local_strips=bool(config.get("conform_local_strips",False)),contact_policy=config.get("contact_policy","auto"),response_checkpoint_dir=response_checkpoint_dir,experimental_union_weight=bool(config.get("experimental_union_weight",False)),experimental_continuous_shell_step=config.get("experimental_continuous_shell_step"),experimental_continuous_shell_coplanar=config.get("experimental_continuous_shell_coplanar",False),experimental_continuous_workers=config.get("experimental_continuous_workers",1),asd_ground_dofs=config.get("asd_ground_dofs",3),case_workers=case_workers,polygon_floor_divisions=polygon_floor_divisions,experimental_continuous_joint_extension_m=config.get("experimental_continuous_joint_extension_m"),experimental_continuous_joint_conforming=config.get("experimental_continuous_joint_conforming",False),experimental_continuous_joint_conforming_members=config.get("experimental_continuous_joint_conforming_members"),mesh_engine=mesh_engine,native_max_nodes=config.get("native_max_nodes",15000),native_triangle_step_m=config.get("native_triangle_step_m",.4))
    elif engine_name=='reduced':
        result=solve_network(str(config.get('name','Conjunto')),pads,beams,variant_loads,
                             self_weight_factor=0.)
    else:
        raise NetworkError('Motor de cálculo desconhecido: '+engine_name)
    if mesh_engine in ('native_block2d','native_mixed'):
        result.status='BLOQUEADO'
        return result  # no resistance/candidate credit until physical gate 4A
    if config.get('experimental_union_weight'):
        if engine_name!='opensees3d' or audit_cases is None:raise NetworkError('Peso união experimental: apenas auditoria de casos explícitos.')
        result.status='BLOQUEADO'
        result.warnings.append('Apenas resultados brutos; dimensionamento e aprovação bloqueados nesta variante.')
        if config.get('experimental_continuous_shell_step') is not None:
            from .continuous_stabilization import experimental_gate
            expected_ids=[(f'{case} {label}',kind) for case,kind in sorted(full_cases) for label,_ in da1_variants(project.reaction_table,case,kind)]
            result.mesh_audit['qualification_gate']=experimental_gate(expected_ids,[(c.case,c.kind) for c in result.cases if c.status=='VERIFICAR'])
            result.mesh_audit['qualification_gate']['coverage_scope']='Cadastro integral de combinações físicas, não apenas a seleção de auditoria.'
            if config.get('experimental_continuous_joint_conforming'):
                from .continuous_biaxial_evidence import attach_terminal_trials
                requested_ids=sorted({(a.case,a.kind) for a in variant_loads})
                attach_terminal_trials(result,project.materials,project.geometry.c_nom,requested_ids,expected_ids)
                from .continuous_interaction_evidence import attach_terminal_interaction
                attach_terminal_interaction(result,project.materials,project.geometry.c_nom)
                from .continuous_bond_evidence import attach_terminal_bond
                attach_terminal_bond(result,project.materials,project.geometry.c_nom)
        return result
    if engine_name=='opensees3d':
        from .network_contact_audit import sliding_design_screen
        from .soil_limit import is_sls_limit
        for index,c in enumerate(result.cases):
            report('Verificações GEO/ELS',index,len(result.cases),c.case)
            if not c.contact_points or c.status!='VERIFICAR':continue
            if friction is not None and c.kind=='ELU':
                gamma=1.25 if ' C2 ' in c.case else 1.
                audit=sliding_design_screen(c.contact_points,gamma_phi=gamma,provenance=False,combined=True)
                c.horizontal_audit['ec7_sliding_screen']=audit
                if audit['status']=='LIMITE NECESSÁRIO EXCEDIDO':
                    c.reason+=' Limite necessário de deslizamento/torção EC7 (triagem) excedido; verificar proveniência DA1.'
                for pad in c.pads:
                    rows=[r for r in c.contact_points if r['pad']==pad.name]
                    c.horizontal_audit['por_sapata'][pad.name]['ec7_sliding_screen']=sliding_design_screen(rows,gamma_phi=gamma,provenance=False)
                    c.horizontal_audit['por_sapata'][pad.name]['ec7_sliding_screen']['scope']='Reações locais já redistribuídas; não verifica um mecanismo isolado da sapata.'
            if str(c.kind).startswith('ELS') and is_sls_limit(project.soil):
                # Recover gross pressure using the original effective-to-gross conversion;
                # do not silently compare effective with gross/net reference.
                for pad in c.pads:
                    original=([pad.name] if pad.name in byname else next((u['members'] for u in result.union_audit if u['name']==pad.name),[]))
                    if not original:continue
                    depths={float(byname[n].get('geometry',byname[n].get('extended',{})).get('D',0.)) for n in original}
                    if len(depths)!=1:
                        c.reason+=' Pressão ELS da união por verificar: profundidades divergentes.';continue
                    geo=Geometry(**{**asdict(project.geometry),'D':next(iter(depths))})
                    q=pad.q_max_kPa+engine.water_pressure_at_base(geo,project.soil)
                    if project.soil.sigma_adm_type=='net':
                        ref=project.soil.sigma0_reference_kpa
                        if ref<0:continue
                        q-=ref
                    limit=project.soil.sigma_adm_kpa
                    if limit>0:
                        c.horizontal_audit.setdefault('els_pressure',{})[pad.name]=dict(q_kPa=q,limit_kPa=limit,ratio=q/limit,basis=project.soil.sigma_adm_type,status='NÃO OK' if q>limit else 'OK',source=project.soil.sigma_adm_source or 'Valor introduzido pelo projetista; origem não indicada')
                        if q>limit:c.reason+=f' {pad.name}: σadm excedida ({q:.2f} > {limit:.2f} kPa).'
    if engine_name=='opensees3d':
        from .network_geo_checks import bearing_checks,service_checks
        depths={n:(Geometry(**byname[n]['geometry']).D if byname[n]['kind']=='isolated'
            else ExtendedProject.from_dict(byname[n]['extended']).D) for n in names}
        for index,c in enumerate(result.cases):
            report('Capacidade resistente e movimentos',index,len(result.cases),c.case)
            if c.status!='VERIFICAR':continue
            records=service_checks(c,project.soil)+bearing_checks(c,pads,depths,project.soil,
                explicit_da1=project.reaction_table.ec7_mode=='explicit_da1')
            c.horizontal_audit['geo_checks']=records
        # Keep numerical case acceptance separate from design comparisons.
        failures=[(c.case,r) for c in result.cases for r in c.horizontal_audit.get('geo_checks',[]) if r['status']=='NÃO OK']
        if failures:
            result.warnings.append(f'{len(failures)} comparações GEO/ELS desfavoráveis; consultar verificações por caso. Não confundir com rejeição numérica.')
        result.warnings.append('GEO/ELS da rede: comparações de capacidade e movimentos no domínio indicado; estabilidade global, UPL/HYD, assentamentos diferidos e proveniência continuam por validar.')
    exceed=[(c.case,n,v) for c in result.cases for n,v in c.horizontal_audit.get('els_pressure',{}).items() if v['status']=='NÃO OK']
    if exceed:
        case,n,v=max(exceed,key=lambda x:x[2]['ratio']);result.warnings.append(f"ELS: {len(exceed)} excedências de σadm; maior utilização {100*v['ratio']:.3f}% ({n}, {case}). Estado numérico não é verificação regulamentar.")
    # Uma confirmação GEOMÉTRICA não prova o referencial dos momentos da
    # estrutura. As forças de linha são aplicadas no eixo de parede GUARDADO;
    # nenhum segundo braço é somado à resultante. A escolha do referencial
    # das acções deve ser corroborada na origem.
    if mode=='physical':
        from .site_plan_geometry import physical_wall_eccentricity
        for source_entry in entries:
            if source_entry.get('name') not in base_by_name or not source_entry.get('extended',{}).get('walls'):
                continue
            ext=ExtendedProject.from_dict(source_entry['extended'])
            audit=physical_wall_eccentricity(source_entry,
                getattr(project,'node_coordinates',{}),ext.walls)
            if audit and audit.get('distance_m'):
                reference=(source_entry.get('wall_axis_eccentricity') or {}).get(
                    'actions_reference','unverified')
                status=('confirmada' if audit.get('confirmed') else 'não confirmada')
                result.warnings.append(
                    f"{source_entry['name']}: excentricidade física {audit['distance_m']:.3f} m "
                    f"({status}); carregamento aplicado nos troços físicos guardados. "
                    +('Referencial dos momentos de origem NÃO confirmado: rever antes da adopção GEO/STR/ELS.'
                       if reference!='physical_wall_axis' else
                       'Referencial dos momentos declarado no eixo físico da parede; verificar proveniência.'))
    from .point_supports import pending_candidates
    for n,ids in pending_candidates(project,set(names)).items():
        result.warnings.append(f'{n}: possíveis apoios pontuais sem confirmação ({", ".join(ids)}); ações não incluídas. Confirmar identidade, origem e secção antes de adotar resultados.')
    if config.get('merged_plate_groups'):
        result.warnings.append('União monolítica expressa: resultados de solo por PLACA FÍSICA única; '
                               'as fundações originais não têm reacções GEO individualmente separáveis. '
                               'Confirmar geometria real, monolitismo, pormenorização e regiões D.')
    from .vertical_estimate import describe,reference_limit_warning
    for n,rec in config.get('ks_estimates',{}).items():
        result.warnings.append(f'{n}: ks={rec["ks_kN_m3"]:.4g} kN/m³; '+describe(rec))
        warning=reference_limit_warning(rec,project.soil)
        if warning:result.warnings.append(f'{n}: {warning}')
    if any(abs(p.angle_deg)>1e-8 for p in pads):
        result.warnings.append('Sapatas corridas rodadas: coordenadas dos troços transformadas em XY global; esforços de origem globais preservados; cortes de triagem, sem dimensionamento EC2 definitivo.')
    result.warnings.extend([
        *(['Continuidade declarada entre placas: elementos ShellMITC4 ligados por '
           'graus de liberdade compatíveis; NÃO valida monolitismo, transferência '
           'EC2, regiões D, amarrações nem diferenças de cota.' ]
          if config.get('continuity_pairs') else []),
        *(['Rede antiga sem assinatura de geometria: confirme no editor antes de adoptar os resultados.']
          if not config.get('member_source_signatures') else []),
        'Ações líquidas: Nef = N_estrutura + G_sapata+aterro (fator G) + G_viga (aprox.) - U_hidrostática.',
        'A classificação C1/C2 respeita o modo de ações selecionado; os rótulos NÃO comprovam que as ações de origem foram geradas com A1/A2.',
        'Comparar apenas q efetiva de contacto com critérios compatíveis; q bruta inclui a pressão intersticial.',
        *(['Cargas lineares + pilares: origens pontuais independentes DECLARADAS pelo projectista; '
           'confirmar documentalmente que nenhuma reacção já está incluída nas cargas lineares. '
           'Verificação EC2 das regiões D, ancoragens e transferência de forças PENDENTE.']
          if additional_sources else []),
        ('MEF 3D: peso das vigas exteriores distribuído no elemento; '         'nervuras internas e motor reduzido conservam aproximação concentrada.'),
    ])
    if engine_name=='opensees3d':
        from .network_individual_design import design_screen_individual
        expected_design=[(f'{case} {label}',kind) for case,kind in names_by_case for label,_ in da1_variants(project.reaction_table,case,kind)]
        result.design_screen=design_screen_individual(result,config,entries,project,expected_design)
        from .common_envelope import apply_element_coverage
        coverage_rows,invalid_beams=apply_element_coverage(result,config)
        result.mesh_audit['element_candidate_coverage']=coverage_rows
        if invalid_beams:result.warnings.append(f'{len(invalid_beams)} respostas de vigas sem recuperação de secção física completa; candidatos por verificar.')
        from .network_design_checks import candidate_checks
        candidate_checks(result,config,project)
        from .beam_longitudinal_reserve import attach_beam_interaction
        if not result.mesh_audit.get("individual_design",{}).get("beam_interaction_inline"):
            attach_beam_interaction(result,config,project)
        from .independent_sections import attach_independent_sections
        attach_independent_sections(result,config,entries,project,pads,spatial_sources,expected_elu=expected_elu)
        if config.get("recover_plate_sections"):
            from .physical_plate_cuts import attach_physical_plate_cuts
            attach_physical_plate_cuts(result,config,entries,project,pads,spatial_sources)
            from .individual_detailing import station_anchorage
            da=result.mesh_audit.get('individual_design',{}).get('detailing')
            if da is not None:
                sample=next((c.horizontal_audit.get('physical_plate_cuts') for c in result.cases if c.horizontal_audit.get('physical_plate_cuts')),None)
                if sample is not None:
                    try:da['station_anchorage']=station_anchorage(da,sample,config)
                    except (ValueError,TypeError,KeyError,ArithmeticError) as exc:da['station_anchorage_error']=str(exc)
        from .network_punching import punching_checks
        punching_checks(result,config,entries,project,pads,spatial_sources)
        from .residual_shear import attach_residual_shear
        attach_residual_shear(result,pads,project)
        # Preserve numeric case statuses and envelopes, but expose a documented
        # unfavorable design comparison in the overall project status.
        geo_bad=any(v.get('status')=='NÃO OK' for c in result.cases for v in c.horizontal_audit.get('geo_checks',[])) or bool(exceed)
        sliding_bad=any(c.horizontal_audit.get('ec7_sliding_screen',{}).get('status')=='LIMITE NECESSÁRIO EXCEDIDO' for c in result.cases)
        if geo_bad or sliding_bad:result.status='NÃO OK'
        candidates_bad=sum(v.get('status')=='CANDIDATO DESFAVORÁVEL' for c in result.cases for v in c.horizontal_audit.get('ec2_candidate_checks',[]))
        if candidates_bad:result.warnings.append(f'{candidates_bad} comparações indicativas EC2 desfavoráveis para os candidatos; rever armaduras e secções físicas.')
        result.warnings.append('Candidatos EC2: flexão simples e corte separados; não constituem dimensionamento integral. Punçoamento: comparações por perímetro, alternativas de bordo e propostas de fiadas; confirmar domínio de beta, armaduras, amarração e convergência local. Interação N-M-T-V e regiões D por verificar.')
    if config.get('full_partition_audit'):
        from .partition_audit import review_partitions
        for c in result.cases:
            c.horizontal_audit['complementary_partitions']=review_partitions(c.horizontal_audit.get('discrete_strip_patches',[]))
        from .section_nm import attach_nm
        attach_nm(result,config,project.materials)
    # Counts alone cannot prove coverage: a repeated variant may hide a missing one.
    expected_ids=sorted((f'{case} {label}',kind) for case,kind in full_cases for label,_ in da1_variants(project.reaction_table,case,kind))
    requested_ids=sorted((f'{case} {label}',kind) for case,kind in names_by_case for label,_ in da1_variants(project.reaction_table,case,kind))
    actual_ids=sorted((c.case,c.kind) for c in result.cases)
    from .variant_coverage import compare_variant_ids
    identity=compare_variant_ids(requested_ids,actual_ids)
    result.mesh_audit['coverage']={'expected_variants':expected_variants,'attempted_variants':len(result.cases),'accepted_variants':sum(c.status=='VERIFICAR' for c in result.cases),'expected_elu':expected_elu,'subset':names_by_case!=full_cases,**identity,'expected_variant_ids':expected_ids,'requested_variant_ids':requested_ids}
    if not identity['variant_identity_ok']:
        result.status='BLOQUEADO'
        result.warnings.append('Cobertura inválida: variantes em falta, repetidas ou inesperadas; não utilizar envolventes.')
        for row in result.design_screen:row['complete']=False
    if config.get('audit_cut_selection') is not None:
        result.mesh_audit['audit_cut_selection']=config['audit_cut_selection']
        result.warnings.append('AMOSTRA EXPLÍCITA DE SECÇÕES: apenas os cortes selecionados foram auditados; não equivale a cobertura integral das secções.')
    result.mesh_audit['independent_mef']=independent
    result.mesh_audit['action_reference']=action_reference
    result.warnings.append('Alturas das ações: cotas de base e plano de redução por confirmar; ver auditoria de referências.')
    if names_by_case!=full_cases:
        result.warnings.append(f'AMOSTRA: {len(result.cases)}/{expected_variants} variantes; não adotar como envolvente integral.')
        for row in result.design_screen:
            row['complete']=False
            if 'elu_total' in row:row['elu_total']=expected_elu
            row['reason']=row.get('reason','')+' Amostra de combinações; envolvente não demonstrada.'
    if names_by_case!=full_cases or not identity['variant_identity_ok'] or result.mesh_audit['coverage']['accepted_variants']!=expected_variants:
        for c in result.cases:
            for row in c.horizontal_audit.get('complementary_partitions',[]):
                if 'candidate_complete' in row.get('local_nm',{}):
                    nm=row['local_nm'];nm['candidate_complete']=False
                    if nm.get('comparison_performed'):nm['blocker']='COVERAGE'
    if engine_name=='opensees3d':
        from .mef_peak_audit import shell_peaks,beam_end_balance
        for c in result.cases:
            if c.status!='VERIFICAR':continue
            c.horizontal_audit['shell_peak_diagnostics']=shell_peaks(c.plate_elements)
            c.horizontal_audit['beam_end_balance']=beam_end_balance(c.beam_actions)
        from .peak_mechanics import attach_peak_mechanics
        attach_peak_mechanics(result,config,entries,pads)
        from .peak_joint_evidence import attach_joint_evidence
        attach_joint_evidence(result,config,entries,project.materials,project.geometry.c_nom,search_hooks=config.get('audit_joint_hook_layout') is True)
        from .simple_joint_scope import attach_simple_joint_scope
        attach_simple_joint_scope(result,config,entries,project.materials,project.geometry.c_nom)
    if engine_name=='opensees3d':
        from .review_overview import attach_review
        attach_review(result,project.soil,project.reaction_table)
    report('Conclusão do modelo',1,1,'Resultados e verificações reunidos')
    return result
