"""Planeamento auditável de cortes físicos para redes ShellMITC4.

Não é o dimensionamento de parede/viga EC2: os cortes conservativos da rede
são PLANOS GLOBAIS, não esforços numa faixa local ou numa secção composta.
A geometria oblíqua é explicitamente recusada até existir recuperação
conservativa arbitrária. A classificação de regiões D é cautelar.
"""
from __future__ import annotations
from dataclasses import dataclass, field
from math import hypot, isfinite
from typing import Mapping
from .foundation_network import NetworkError


@dataclass(frozen=True)
class PhysicalSectionOptions:
    wall_thickness_by_source_m: Mapping[str, float] = field(default_factory=dict)
    cover_m: float = 0.035
    phi_mm: float = 12.0
    include_beams: bool = True


def _in_plate(pads, axis: str, station: float, tolerance: float = .015) -> bool:
    k = 0 if axis == 'x' else 1
    for p in pads:
        if abs(p.angle_deg) > 1e-8:
            continue
        centre = p.x if k == 0 else p.y
        width = p.B if k == 0 else p.L
        if centre - width / 2 + tolerance < station < centre + width / 2 - tolerance:
            return True
    return False


def _source_interference(sources, axis, value, tol=1e-8):
    def coord(src, n):
        return getattr(src, f'{axis}{n}')
    conflicting=[]
    for src in sources or ():
        if src.shape == 'point' and abs(coord(src,1) - value) <= tol:
            conflicting.append(src.source)
        elif src.shape == 'line' and min(coord(src,1),coord(src,2))-tol <= value <= max(coord(src,1),coord(src,2))+tol:
            conflicting.append(src.source)
    return sorted(set(conflicting))


def plan_physical_sections(pads, beams, sources, options: PhysicalSectionOptions):
    """Define planos geométricos x/y e justifica todas as exclusões.

    As paredes resultam das fontes *line* com espessura DECLARADA, nunca
    deduzida da reação nodal. Exige consistência geométrica entre casos.
    """
    if not isinstance(options, PhysicalSectionOptions):
        raise NetworkError('Secções físicas: opções inválidas.')
    if not all(isfinite(float(v)) for v in (options.cover_m, options.phi_mm)) or options.cover_m <= 0 or options.phi_mm <= 0:
        raise NetworkError('Secções físicas: recobrimento e diâmetro inválidos.')
    for key, t in options.wall_thickness_by_source_m.items():
        if not isinstance(key, str) or not key.strip() or not isfinite(float(t)) or float(t) <= 0:
            raise NetworkError('Secções físicas: espessura de parede inválida ou sem identificação.')
    by_pad={p.name:p for p in pads}
    if any(abs(p.angle_deg)>1e-8 for p in pads):
        raise NetworkError('Secções físicas: bases rodadas não suportadas neste método.')
    rows=[]
    lines={}
    for src in sources or ():
        if src.source not in options.wall_thickness_by_source_m:
            continue
        if src.pad not in by_pad or src.shape!='line':
            raise NetworkError(f'Secção física {src.source}: origem/pad não é parede linear.')
        signature=(src.pad,src.x1,src.y1,src.x2,src.y2)
        if src.source in lines and lines[src.source]!=signature:
            raise NetworkError(f'Secção física {src.source}: geometria alterada entre combinações.')
        lines[src.source]=signature
    for source in options.wall_thickness_by_source_m:
        if source not in lines:
            raise NetworkError(f'Secção física {source}: fonte linear não encontrada nas ações rastreadas.')
    def record(uid,typ,source,axis,value,zone,why,**extra):
        row={'id':uid,'type':typ,'source':source,'axis':axis,'station_m':float(value) if value is not None else None,
             'region':zone,'reason':why,'status':'PLANEADO', 'ec2_design_eligibility':'NÃO', **extra}
        if axis is None:
            row['status']='NÃO AVALIÁVEL';return rows.append(row)
        if not _in_plate(pads,axis,value):
            row['status']='NÃO AVALIÁVEL';row['reason']+=' Plano fora das placas físicas ou demasiado perto de bordo.'
        conflicting=_source_interference(sources,axis,value)
        if conflicting:
            row['status']='NÃO AVALIÁVEL';row['reason']+=f' Ações sobre/atravessando plano: {", ".join(conflicting)}.'
        # A beam lying *on* the plane cannot be apportioned between sides.
        for b in beams:
            if b.start_node:
                c0,c1=(b.start_x,b.start_y),(b.end_x,b.end_y)
            else:
                c0,c1=(by_pad[b.start].x,by_pad[b.start].y),(by_pad[b.end].x,by_pad[b.end].y)
            idx=0 if axis=='x' else 1
            if abs(c0[idx]-value)<1e-8 and abs(c1[idx]-value)<1e-8:
                row['status']='NÃO AVALIÁVEL';row['reason']+=' Viga coincidente com plano de corte.'
                break
            if (not b.internal_rib and min(c0[idx],c1[idx])+1e-8 < value < max(c0[idx],c1[idx])-1e-8):
                row['status']='NÃO AVALIÁVEL'
                row['reason']+=' Viga externa atravessa o plano sem nó físico intermédio; recuperação conservativa não disponível.'
                break
        rows.append(row)
    for source,(pad_name,x1,y1,x2,y2) in sorted(lines.items()):
        pad=by_pad[pad_name];t=float(options.wall_thickness_by_source_m[source])
        d=pad.h-options.cover_m-1.5*options.phi_mm/1000.
        if not 0<d<pad.h:
            raise NetworkError(f'Secção física {source}: altura útil inválida.')
        length=hypot(x2-x1,y2-y1)
        if length<=1e-8:
            raise NetworkError(f'Secção física {source}: troço nulo.')
        if abs(x2-x1)<=1e-8*max(1,length):
            axis='x';center=x1;normal=-1 if y2>y1 else +1
        elif abs(y2-y1)<=1e-8*max(1,length):
            axis='y';center=y1;normal=+1 if x2>x1 else -1
        else:
            record(f'parede:{source}:obliqua','parede',source,None,None,'D — geometria oblíqua',
                   'Plano perpendicular oblíquo não suportado pelo recuperador conforme; sem aproximação x/y.',
                   wall_thickness_m=t,effective_depth_m=d)
            continue
        for side in (-1,1):
            for loc,away in (('face',0.),('corte_a_d',d)):
                station=center+side*normal*(t/2+away)
                zone='D — face de parede / transferência concentrada' if away < pad.h-1e-8 else 'B CANDIDATA — exige avaliação geométrica independente'
                record(f'parede:{source}:{"+" if side>0 else "-"}:{loc}',
                       'parede',source,axis,station,zone,
                       'Corte global conforme; não equivale à secção local da parede. Regiões de extremidade, outros troços e largura resistente por verificar.',
                       pad=pad_name,position=loc,side='+' if side>0 else '-',
                       wall_thickness_m=t,effective_depth_m=d,wall_length_m=length)
    if options.include_beams:
        for i,b in enumerate(beams):
            p0,p1=by_pad[b.start],by_pad[b.end]
            if b.start_node:
                x0,y0,x1,y1=b.start_x,b.start_y,b.end_x,b.end_y
            else:
                x0,y0,x1,y1=p0.x,p0.y,p1.x,p1.y
            length=hypot(x1-x0,y1-y0)
            source=b.name or f'viga_{i+1}'
            if abs(y1-y0)<=1e-8*max(1,length):
                axis='x';a0=x0;a1=x1
            elif abs(x1-x0)<=1e-8*max(1,length):
                axis='y';a0=y0;a1=y1
            else:
                record(f'viga:{source}:obliqua','viga',source,None,None,'D — orientação oblíqua',
                       'Corte oblíquo não suportado; não substituir por projeção x/y.',height_m=b.h)
                continue
            for fraction in (.25,.5,.75):
                dist=length*min(fraction,1-fraction)
                region=('D — vizinhança de ligação/extremidade' if dist < b.h-1e-8 else
                        'B CANDIDATA — verificar cargas e descontinuidades')
                record(f'viga:{source}:s{round(fraction*100)}', 'viga',source,axis,a0+fraction*(a1-a0),region,
                       'Corte plano da rede completa, não secção composta viga+placa; braço interno, largura eficaz e transferência por verificar.',
                       station_ratio=fraction,span_m=length,height_m=b.h,
                       distance_from_nearest_end_m=dist)
    xs=tuple(sorted(set(round(r['station_m'],10) for r in rows if r['status']=='PLANEADO' and r['axis']=='x')))
    ys=tuple(sorted(set(round(r['station_m'],10) for r in rows if r['status']=='PLANEADO' and r['axis']=='y')))
    return rows,xs,ys


def attach_recovered_cuts(rows,cuts):
    """Associe resultado global ao plano, SEM o transformar num VEd/MEd local EC2."""
    by_key={(c.get('axis','x'),round(c['station_m'] if 'station_m' in c else c['x_m'],10)):c for c in cuts}
    result=[]
    for r in rows:
        entry=dict(r)
        if entry['status']=='PLANEADO':
            c=by_key.get((entry['axis'],round(entry['station_m'],10)))
            if c is None:
                entry['status']='NÃO AVALIÁVEL';entry['reason']+=' Sem resposta do corte conforme.'
            else:
                entry['status']='REGIÃO D — REQUER STM' if entry['region'].startswith('D') else 'TRIAGEM NUMÉRICA — B CANDIDATA'
                entry['global_plane_Fz_kN']=c['combined_cut_Fz_kN']
                entry['global_plane_Mx_kNm']=c['left_transfer_6d'][3]
                entry['global_plane_My_kNm']=c['combined_cut_My_kNm']
                entry['cut_edges']=c['cut_edges']
                entry['global_balance_6d']=c['global_balance_6d']
        entry['ec2_design_eligibility']='NÃO'
        result.append(entry)
    return result


def compare_physical_section_mesh(runs, *, relative_limit=.05):
    """Triagem multi-malha, por identificação física, com 3+ malhas.

    Compara apenas Fz e o momento sobre o eixo tangencial do PLANO GLOBAL.
    Fontes físicas e posição/estado do plano devem manter-se invariáveis.
    Uma zona D nunca passa a EC2 B por convergência numérica.
    """
    from .network_mesh_audit import _audit_same_physical_loads
    if not isfinite(relative_limit) or relative_limit <= 0 or relative_limit >= 1:
        raise NetworkError('Secções físicas: limite de convergência inválido.')
    if len(runs)<3 or len({m for m,_ in runs})!=len(runs):
        raise NetworkError('Secções físicas: exigir pelo menos três malhas distintas.')
    for mesh,_ in runs:
        if len(mesh)!=2 or any(type(n) is not int or n<2 for n in mesh):
            raise NetworkError('Secções físicas: malha inválida.')
    for (prev,_),(new,_) in zip(runs,runs[1:]):
        if any(n<p for p,n in zip(prev,new)) or prev==new:
            raise NetworkError('Secções físicas: malhas sem refinamento progressivo.')
    case_keys=[{(c.case,c.kind) for c in result.cases} for _,result in runs]
    if not case_keys[0] or any(keys!=case_keys[0] for keys in case_keys[1:]):
        raise NetworkError('Secções físicas: combinações incompatíveis.')
    output={'version':'1.88.4','meshes':[list(m) for m,_ in runs],
            'status':'TRIAGEM NUMÉRICA — NÃO EC2', 'cases':[],
            'qualification':'O corte é GLOBAL: não representa a secção local da parede/nervura; região D, largura eficaz, GEO/EC2 por verificar.'}
    for case,kind in sorted(case_keys[0]):
        cases=[next(c for c in result.cases if (c.case,c.kind)==(case,kind)) for _,result in runs]
        if any(c.status != 'VERIFICAR' for c in cases):
            raise NetworkError(f'Secções físicas: combinação {case} não resolvida em todas as malhas.')
        _audit_same_physical_loads(cases)
        if any(c.nodal_equilibrium.get('status') != 'EQUILIBRIO_NODAL_LIVRE_CONFORME' for c in cases):
            raise NetworkError(f'Secções físicas: falta equilíbrio nodal na combinação {case}.')
        def index(c):
            rows={}
            for row in c.physical_section_audit:
                key=row['id']
                if key in rows:raise NetworkError(f'Secções físicas: secção {key} duplicada.')
                rows[key]=row
            return rows
        records=[index(c) for c in cases]
        if not records[0] or any(set(r)!=set(records[0]) for r in records[1:]):
            raise NetworkError('Secções físicas: secções diferentes entre malhas.')
        output_case={'case':case,'kind':kind,'rows':[]}
        for id_ in sorted(records[0]):
            history=[row[id_] for row in records]
            identity=lambda r: (r['axis'],r['station_m'],r['region'],r['type'],r['source'],r['ec2_design_eligibility'])
            if any(identity(r)!=identity(history[0]) for r in history[1:]):
                raise NetworkError(f'Secções físicas: geometria/região de {id_} mudou entre malhas.')
            first=history[0]
            entry={'id':id_,'region':first['region'],'axis':first['axis'],
                   'station_m':first['station_m'],'ec2_design_eligibility':'NÃO'}
            if any(r['status']=='NÃO AVALIÁVEL' for r in history):
                entry['status']='NÃO AVALIÁVEL';entry['reason']='Plano excluído numa ou mais malhas.'
            else:
                moment='global_plane_My_kNm' if first['axis']=='x' else 'global_plane_Mx_kNm'
                comparisons={}
                for metric in ('global_plane_Fz_kN',moment):
                    values=[r[metric] for r in history]
                    deltas=[abs(b-a)/max(abs(a),abs(b),1.) for a,b in zip(values[-3:-1],values[-2:])]
                    comparisons[metric]={'values':values,'last_two_relative_changes':deltas,'stable':all(d<=relative_limit for d in deltas)}
                stable=all(x['stable'] for x in comparisons.values())
                entry['status']=('D — SEM DIMENSIONAMENTO EC2' if first['region'].startswith('D') else
                                 'ESTABILIDADE NUMÉRICA PRELIMINAR — NÃO EC2' if stable else
                                 'NÃO ESTABILIZADO — NÃO EC2')
                entry['numerically_stable']=stable
                entry['comparisons']=comparisons
            output_case['rows'].append(entry)
        output['cases'].append(output_case)
    return output
