"""Auditoria de convergência de malha nas redes 3D (triagem numérica, NÃO EC2/GEO).

Analisa sempre as mesmas combinações com malhas sucessivas, comparando
individualmente os 12 esforços locais nas extremidades de cada viga, pressões,
contacto e deslocamentos por fundação. Falhas de cálculo ou dados ausentes
BLOQUEIAM a qualificação, sem recorrer a valores inferidos ou a envolventes.

Não extrapola para malha infinita nem converte a estabilidade numérica em
aprovação normativa. Um elemento de viga isolado e uma ShellMITC4 ligados no
mesmo nó não resolvem, por si só, a região D de ancoragem.
"""
from __future__ import annotations
from dataclasses import dataclass, asdict
from math import isfinite
from typing import Callable
from .foundation_network import NetworkError, NetworkResult

@dataclass(frozen=True)
class MeshAuditLimits:
    relative: float = .02      # 2 %: controlo de estabilidade NUMÉRICO, não regulamentar
    force_floor_kN: float = .01
    moment_floor_kNm: float = .01
    pressure_floor_kPa: float = .02
    displacement_floor_mm: float = .005
    rotation_floor_rad: float = .000005
    contact_fraction_abs: float = .01

    def validate(self):
        vals=(self.relative,self.force_floor_kN,self.moment_floor_kNm,
              self.pressure_floor_kPa,self.displacement_floor_mm,
              self.rotation_floor_rad,self.contact_fraction_abs)
        if not all(isfinite(v) for v in vals) or not 0 < self.relative <= .20 or any(v<0 for v in vals[1:]):
            raise NetworkError('Tolerâncias de convergência inválidas.')


def _quantities(case):
    result={}
    for pad in case.pads:
        stem=f'fundacao:{pad.name}'
        result[f'{stem}:qmax_kPa']=(float(pad.q_max_kPa),'kPa')
        result[f'{stem}:Rsolo_kN']=(float(pad.R_soil_kN),'kN')
        result[f'{stem}:assentamento_mm']=(float(pad.settlement_mm),'mm')
        result[f'{stem}:contacto']=(float(pad.contact_fraction),'fraction')
    names=set()
    for index,beam in enumerate(case.beam_actions):
        # IDs exactos, estáveis, evitando comparar acidentalmente vigas diferentes.
        key=(beam.get('name') or f'viga_{index+1}',beam['start'],beam['end'],
             str(beam.get('node_A')),str(beam.get('node_B')))
        if key in names:raise NetworkError('Identificador duplicado de viga na auditoria de malha.')
        names.add(key)
        stem='viga:'+':'.join(key)
        for side in ('end_A','end_B'):
            values=beam[side]
            if len(values)!=6:raise NetworkError('Extremidade de viga sem seis esforços locais.')
            for name,value,unit in zip(('N','Vy','Vz','T','My','Mz'),values,
                                       ('kN','kN','kN','kNm','kNm','kNm')):
                result[f'{stem}:{side}:{name}']=(float(value),unit)
    for rib in case.rib_profiles:
        if not rib.get('name') or len(rib.get('samples',[]))!=3:
            raise NetworkError('Nervura com estações de leitura incompletas.')
        for sample in rib['samples']:
            st=sample['station_ratio']
            if st not in (.25,.5,.75):
                raise NetworkError('Nervura com estação não comparável entre malhas.')
            stem=f'nervura:{rib["name"]}:s{int(round(st*100))}'
            kin=sample.get('kinematics')
            if not kin or abs(kin.get('station_ratio',-1)-st)>1e-10:
                raise NetworkError('Nervura sem cinemática na mesma estação física.')
            result[stem+':w_shell_mm']=(float(kin['vertical_disp_mm']),'mm')
            result[stem+':rot_tangent_rad']=(float(kin['tangent_rotation_rad']),'rad')
            result[stem+':u_rib_z_mm']=(float(kin['rib_centroid_disp_xyz_m'][2])*1000.,'mm')
            for key,unit in (('N_kN','kN'),('Vy_kN','kN'),('Vz_kN','kN'),
                             ('T_kNm','kNm'),('My_kNm','kNm'),('Mz_kNm','kNm')):
                if stem+':'+key in result:raise NetworkError('Nervura duplicada.')
                result[stem+':'+key]=(float(sample[key]),unit)
        # A transferência entre a nervura incremental e os nós da casca é
        # sensível à malha. Não confundir a estabilidade da pressão do solo
        # com a estabilidade dos esforços neste corredor físico.
        exchange=rib.get('node_transfer')
        if exchange is not None:
            name=rib['name']
            for quantity,key,unit in (('max_jump_force_kN','force','kN'),
                                      ('max_jump_moment_kNm','moment','kNm')):
                k=f'nervura:{name}:troca_no_shell:max_{key}'
                if k in result:raise NetworkError('Auditoria de transferência de nervura duplicada.')
                result[k]=(float(exchange[quantity]),unit)
        for component,e in rib['envelopes'].items():
            k=f'nervura:{rib["name"]}:maxabs:{component}'
            if k in result:raise NetworkError('Nervura duplicada.')
            result[k]=(float(e['peak_abs']),e['unit'])
    for beam in case.beam_actions:
        if (beam.get('internal_rib') and (beam.get('extra_h_m') or 0)>1e-8
            and not any(r['name']==beam.get('name') for r in case.rib_profiles)):
            raise NetworkError('Nervura incremental com esforços locais não recuperados.')
    # Cortes de largura CONTROLADA nas mesmas posições entre malhas. Não
    # confundir b, 2b com largura eficaz normativa nem com soma composta.
    rib_pairs=set()
    for pair in case.rib_plate_pairs:
        key=(pair['name'],pair['station_ratio'])
        if key in rib_pairs:raise NetworkError('Faixa de nervura repetida na auditoria.')
        rib_pairs.add(key)
        if not pair.get('plate_strip_cuts'):
            raise NetworkError('Auditoria de nervura sem faixas de integração v1.82.')
        for label,strip in pair['plate_strip_cuts'].items():
            if label not in ('1b','2b') or strip['status']!='TRIAGEM':
                raise NetworkError('Faixa de integração incompleta; malha não qualificada.')
            prefix=f'nervura:{key[0]}:s{int(round(100*key[1]))}:faixa:{label}'
            for prop,unit in (('Mnn_kNm','kNm'),('Vn_kN','kN'),('Nnn_kN','kN'),
                              ('width_intersected_m','m')):
                item=prefix+':'+prop
                if item in result:raise NetworkError('Faixa de nervura duplicada.')
                result[item]=(float(strip[prop]),unit)
    for cut in case.plate_sections:
        if cut.get('status')!='TRIAGEM':
            raise NetworkError(f"Corte físico não avaliável: {cut.get('id')}.")
        ident=cut.get('id')
        if not ident or any(k not in cut for k in ('Mnn_kNm','Mnt_kNm','Vn_kN','Nnn_kN','width_intersected_m')):
            raise NetworkError('Corte da placa sem esforços ou identificação.')
        stem='placa:'+str(ident)
        for key,unit in (('Mnn_kNm','kNm'),('Mnt_kNm','kNm'),('Vn_kN','kN'),
                         ('Nnn_kN','kN'),('width_intersected_m','m')):
            if stem+':'+key in result:
                raise NetworkError('Identificador duplicado de corte físico na placa.')
            result[stem+':'+key]=(float(cut[key]),unit)
    # v1.88.3: audit a physically fixed cut station and its weak-equilibrium
    # transfer separately from the non-converged Gauss stress boundary.
    conforming_seen=set()
    for cut in getattr(case,'conforming_cuts',[]):
        axis=cut.get('axis','x')
        x=float(cut.get('station_m',cut.get('x_m',float('nan'))))
        if axis not in ('x','y') or not isfinite(x) or cut.get('ec2_design_eligibility')!='NÃO':
            raise NetworkError('Corte conforme inválido na auditoria de malha.')
        stem=f'corte_conforme:{axis}{x:.9f}'
        if stem in conforming_seen:
            raise NetworkError('Corte conforme duplicado na auditoria de malha.')
        conforming_seen.add(stem)
        moment='combined_cut_My_kNm' if axis=='x' else 'combined_cut_Mx_kNm'
        for key,unit in (('combined_cut_Fz_kN','kN'),(moment,'kNm')):
            result[f'{stem}:{key}']=(float(cut[key]),unit)

    # v1.87: integrais de tração recuperada numa fronteira XY inalterável.
    # Nunca confundir a nova triagem com os fluxos de elementos inteiros.
    seen=set()
    for sub in case.subdomain_balance:
        fixed=sub.get('fixed_physical_control')
        if not fixed:continue
        name=fixed['rib']
        if name in seen:raise NetworkError('Controlo físico fixo duplicado para uma nervura.')
        seen.add(name)
        prefix=f'fronteira_fixa:{name}'
        for key,unit in (('physical_intersection_area_m2','m2'),
                         ('physical_area_fraction','fraction'),
                         ('boundary_covered_length_m','m')):
            result[prefix+':'+key]=(float(fixed[key]),unit)
        if len(fixed['shell_boundary_traction_6d'])!=6:
            raise NetworkError('Controlo físico fixo sem seis componentes.')
        for label,value,unit in zip(('Fx','Fy','Fz','Mx','My','Mz'),
                                    fixed['shell_boundary_traction_6d'],
                                    ('kN','kN','kN','kNm','kNm','kNm')):
            result[prefix+':tracao_media:'+label]=(float(value),unit)
    if not all(isfinite(v) for v,u in result.values()):
        raise NetworkError('Resultados não finitos no estudo de malha.')
    return result


def _physical_load_signature(case):
    """Compara cada ORIGEM física de carga, nunca IDs da malha.

    Os momentos são reduzidos a XYZ global a partir das mesmas convenções
    de entrada utilizadas na auditoria de cargas espaciais do motor.  A
    agregação permite que a distribuição de uma parede tenha um número
    diferente de nós em malhas distintas sem alterar a carga física.
    """
    grouped = {}
    for row in case.applied_loads:
        try:
            key = (str(row['pad']), str(row['source']), str(row['shape']))
            if not all(key):
                raise ValueError('origem de ação vazia')
            n, mx, my, hx, hy, mz, x, y = (float(row[k]) for k in
                ('N_kN', 'Mx_kNm', 'My_kNm', 'Hx_kN', 'Hy_kN',
                 'Mz_kNm', 'x_m', 'y_m'))
            if not all(isfinite(v) for v in (n, mx, my, hx, hy, mz, x, y)):
                raise ValueError('ação não finita')
        except (KeyError, TypeError, ValueError, OverflowError) as exc:
            raise NetworkError('Proveniência de ações: registo nodal inválido.') from exc
        acc = grouped.setdefault(key, [0.] * 6)
        # Mx/My: convenção FootingsEC7 para compressão vertical positiva;
        # Mz: produto vetorial usual das ações horizontais em XY.
        values = (n, mx + n*y, my + n*x, hx, hy,
                  mz + x*hy - y*hx)
        for i, v in enumerate(values):
            acc[i] += v
    return grouped


def _audit_same_physical_loads(cases):
    """Falha fechada quando malhas distintas resolvem ações diferentes."""
    signatures = [_physical_load_signature(c) for c in cases]
    if not any(signatures):
        # Um modelo sem resultados locais pode ser uma fixture sintética
        # antiga. Mas não aceitar estudo local de Shell/nervura real sem
        # qualquer rasto das fontes efetivamente aplicadas no OpenSeesPy.
        if any(c.plate_sections or c.rib_profiles or c.subdomain_balance for c in cases):
            raise NetworkError('Malhas com esforços locais mas sem proveniência nodal de ações.')
        return {'status': 'SEM PROVENIÊNCIA NODAL', 'sources': 0,
                'note': 'Nenhuma carga nodal auditável nesta série; não equivale a validação de ações.'}
    reference = signatures[0]
    if not reference or any(set(s) != set(reference) for s in signatures[1:]):
        raise NetworkError('Malhas com origens de ações diferentes ou sem cargas auditáveis.')
    max_delta = 0.
    for signature in signatures[1:]:
        for name, before in reference.items():
            after = signature[name]
            for component, a, b in zip(('N','Mx','My','Hx','Hy','Mz'), before, after):
                delta = abs(a-b)
                max_delta = max(max_delta, delta)
                tol = max(1e-5, 1e-6 * max(abs(a),abs(b),1.))
                if delta > tol:
                    raise NetworkError('Malhas com ações físicas diferentes: '
                                       f'{name}, componente {component} '
                                       f'({a:.7g} / {b:.7g}).')
    return {'status': 'ORIGENS DE AÇÕES INVARIANTES',
            'sources': len(reference), 'maximum_absolute_change': max_delta,
            'components': ['N','Mx','My','Hx','Hy','Mz'],
            'reference': 'Redução ao referencial XYZ global; não aprova a proveniência do ficheiro de origem.'}


def _audit_complete_physical_boundaries(cases):
    """Uma fronteira incompleta não é comparável para esforço local."""
    checked = set()
    for c in cases:
        for sub in c.subdomain_balance:
            fixed = sub.get('fixed_physical_control')
            if not fixed:
                continue
            rib = fixed['rib']
            checked.add(rib)
            if fixed['boundary_status'] != 'FAIXA_FISICA_COMPLETA':
                raise NetworkError(f'{rib}: contorno de controlo truncado ou fora da placa.')
            nominal_area = float(fixed['nominal_area_m2'])
            area = float(fixed['physical_intersection_area_m2'])
            perimeter = float(fixed['boundary_nominal_length_m'])
            covered = float(fixed['boundary_covered_length_m'])
            if not all(isfinite(x) for x in (nominal_area, area, perimeter, covered)):
                raise NetworkError(f'{rib}: geometria física não finita.')
            if nominal_area<=0 or perimeter<=0 or abs(area-nominal_area)>1e-6*nominal_area \
                    or abs(covered-perimeter)>max(1e-7,1e-6*perimeter):
                raise NetworkError(f'{rib}: fronteira física sem cobertura integral e consistente.')
    return sorted(checked)


def compare_mesh_results(runs: list[tuple[tuple[int,int],NetworkResult]],
                         limits: MeshAuditLimits = MeshAuditLimits()) -> dict:
    """Avaliação pura, independente do solver. Requer >=3 malhas e estabilidade
    nos dois últimos refinamentos, SEM aceitar somente o último par.
    """
    limits.validate()
    if len(runs)<3 or len(set(mesh for mesh,_ in runs))!=len(runs):
        raise NetworkError('Auditoria: exigir três ou mais malhas distintas.')
    # Uma sequencia de malhas distintas nao representa necessariamente
    # refinamento: bloquear coarsening, permutacoes e indices invalidos.
    for mesh, _ in runs:
        if (len(mesh)!=2 or any(type(n) is not int or n < 2 for n in mesh)):
            raise NetworkError('Auditoria: dimensões de malha inválidas.')
    for (previous,_),(current,_) in zip(runs,runs[1:]):
        if (any(c < p for c,p in zip(current, previous))
            or not any(c > p for c,p in zip(current, previous))):
            raise NetworkError('Auditoria: malhas devem representar refinamento monotónico em ambos os eixos.')
    ids=[set((c.case,c.kind) for c in res.cases) for _,res in runs]
    if not ids[0] or any(index!=ids[0] for index in ids):
        raise NetworkError('Malhas com conjuntos diferentes de combinações; não comparar.')
    report={'status':'NÃO QUALIFICADO','method':'Estabilidade numérica de malha; não dimensionamento EC2/GEO',
            'meshes':[list(mesh) for mesh,_ in runs], 'limits':asdict(limits), 'cases':[],
            'disclaimer':'A recuperação ShellMITC4 de médias de Gauss não é projecto EC2, nem valida regiões D, GEO ou STR.'}
    for case_id in sorted(ids[0]):
        cases=[next(c for c in res.cases if (c.case,c.kind)==case_id) for _,res in runs]
        # A auditoria de malha é exclusivamente numérica: as secções junto a
        # vigas/parede podem ser regiões D (NP EN 1992-1-1 §§5.6.4 e 6.5).
        # Não converter resultados estáveis em autorização de dimensionamento.
        d_regions=sorted(set(str(cut.get('id','')) for cut in cases[0].plate_sections
                             if cut.get('ec2_design_eligibility','').startswith('NÃO QUALIFICADO')))
        item={'case':case_id[0],'kind':case_id[1],'status':'NÃO QUALIFICADO',
              'mesh_statuses':[c.status for c in cases], 'critical':[], 'comparisons':[],
              'd_region_candidates':d_regions,
              'ec2_design_status':'NÃO QUALIFICADO — verificação das regiões D, armaduras e ancoragens pendente',
              'ec2_normative_refs':['NP EN 1992-1-1:2010 §5.6.4',
                                    'NP EN 1992-1-1:2010 §6.5',
                                    'NP EN 1992-1-1:2010 §8.4']}
        if any(c.status!='VERIFICAR' for c in cases):
            item['reason']='Uma ou mais malhas não foram resolvidas/auditadas; não há estudo local válido.'
            report['cases'].append(item);continue
        try:
            # O contorno de controlo é uma entrada física, NÃO uma variável
            # da malha: diferenças de coordenadas devem invalidar a comparação.
            def boundary_definitions(c):
                return {s['fixed_physical_control']['rib']: tuple(
                    tuple(round(float(q),9) for q in xy)
                    for xy in s['fixed_physical_control']['physical_corners_xy_m'])
                    for s in c.subdomain_balance if s.get('fixed_physical_control')}
            physical=[boundary_definitions(c) for c in cases]
            if any(x!=physical[0] for x in physical[1:]):
                raise NetworkError('Malhas com contornos físicos de controlo distintos; não comparar esforços.')
            # Verificar primeiro dados locais para preservar diagnósticos
            # específicos (ex.: corte inexistente), antes das proveniências.
            quantities=[_quantities(c) for c in cases]
            item['load_provenance'] = _audit_same_physical_loads(cases)
            item['fixed_boundaries_checked'] = _audit_complete_physical_boundaries(cases)
            # v1.88.1: verificar as FONTES físicas sobre os contornos, antes
            # de qualificar os esforços da casca. O registo é geométrico e
            # não depende do número de nós de cada malha.
            def boundary_source_state(c):
                return {sub['fixed_physical_control']['rib']:
                        sub['fixed_physical_control'].get('physical_source_interference')
                        for sub in c.subdomain_balance if sub.get('fixed_physical_control')}
            boundary_states=[boundary_source_state(c) for c in cases]
            if any(state != boundary_states[0] for state in boundary_states[1:]):
                raise NetworkError('Fontes físicas/contornos com auditorias diferentes entre malhas.')
            item['fixed_boundary_source_audits'] = boundary_states[0]
            boundary_interferences={name:details['interferences']
                for name,details in boundary_states[0].items()
                if details is not None and details.get('interferences')}
            item['fixed_boundary_source_interferences'] = boundary_interferences
            # Proveniência da fonte deve existir para cortes qualificados.
            item['fixed_boundary_missing_source_geometry'] = [name
                for name,details in boundary_states[0].items()
                if details is None or details.get('source_count') is None]
            keys=set(quantities[0])
            if not keys or any(set(row)!=keys for row in quantities):
                raise NetworkError('Malhas com fundações/vigas ou variáveis de saída diferentes.')
            unstable=[]
            for idx in range(1,len(quantities)):
                previous,current=quantities[idx-1],quantities[idx]
                for key in sorted(keys):
                    before,unit=previous[key];after,u=current[key]
                    if unit!=u:raise NetworkError('Unidades de comparação diferentes.')
                    diff=abs(after-before)
                    if unit=='fraction':
                        allowed=limits.contact_fraction_abs
                    else:
                        floor={'kN':limits.force_floor_kN,'kNm':limits.moment_floor_kNm,
                               'kPa':limits.pressure_floor_kPa,'mm':limits.displacement_floor_mm,
                               'rad':limits.rotation_floor_rad,'m':.0005,'m2':.0005}[unit]
                        allowed=max(floor,limits.relative*max(abs(before),abs(after)))
                    record={'mesh_from':list(runs[idx-1][0]),'mesh_to':list(runs[idx][0]),
                            'quantity':key,'previous':before,'current':after,'unit':unit,
                            'absolute_change':diff,'allowance':allowed,'stable':diff<=allowed}
                    item['comparisons'].append(record)
                    # Apenas os dois últimos refinamentos são obrigatórios;
                    # todos os anteriores são conservados como dados de auditoria.
                    if idx>=len(quantities)-2 and not record['stable']:
                        unstable.append(record)
            item['critical']=sorted(unstable,key=lambda v:v['absolute_change']/max(v['allowance'],1e-15),reverse=True)[:30]
            obstructed=bool(boundary_interferences or item['fixed_boundary_missing_source_geometry'])
            item['status']='ESTABILIDADE NUMÉRICA PRELIMINAR' if not unstable and not obstructed else 'NÃO ESTABILIZADO'
            item['reason']=('Contornos físicos atravessados por ações concentradas/lineares; recuperação local não qualificável.'
                            if boundary_interferences else
                            'Contornos sem geometria completa das fontes físicas; qualificação impedida.'
                            if item['fixed_boundary_missing_source_geometry'] else
                            'Duas transições finais dentro das tolerâncias declaradas, sem qualificação EC2/EC7.'
                            if not unstable else f'{len(unstable)} discrepâncias locais nas duas últimas transições.')
        except (NetworkError,TypeError,ValueError,OverflowError,KeyError) as exc:
            item['reason']=f'Auditoria inválida: {exc}'
        report['cases'].append(item)
    if report['cases'] and all(row['status']=='ESTABILIDADE NUMÉRICA PRELIMINAR' for row in report['cases']):
        report['status']='ESTABILIDADE NUMÉRICA PRELIMINAR'
    elif any(row['status']=='NÃO ESTABILIZADO' for row in report['cases']):
        report['status']='NÃO ESTABILIZADO'
    return report


def run_network_mesh_audit(solve_at_mesh: Callable[[int,int],NetworkResult],
                           meshes=((4,4),(8,6),(12,8),(16,10)),
                           limits: MeshAuditLimits=MeshAuditLimits()) -> dict:
    """Executa o motor com as mesmas cargas e guarda apenas dados auditáveis.

    A responsabilidade de manter a mesma geometria e combinações em todas as
    chamadas pertence a solve_at_mesh; integrações com cadastro copiam config.
    """
    limits.validate()
    if len(meshes)<3 or len(set(meshes))!=len(meshes):
        raise NetworkError('Pelo menos três malhas distintas são obrigatórias.')
    for nx,ny in meshes:
        if any(type(k) is not int or k<2 or k>24 or k%2 for k in (nx,ny)):
            raise NetworkError('Malhas devem ser pares e estar no intervalo [2,24].')
    for (px,py),(nx,ny) in zip(meshes,meshes[1:]):
        if nx<px or ny<py or (nx==px and ny==py):
            raise NetworkError('Malhas de ensaio sem refinamento monotónico.')
    runs=[]
    for nx,ny in meshes:
        res=solve_at_mesh(nx,ny)
        if not isinstance(res,NetworkResult):raise NetworkError('O solver não devolveu NetworkResult.')
        if res.mesh_audit and tuple(res.mesh_audit.get('used',()))!=(nx,ny):
            raise NetworkError('Auditoria de convergência: malha efetiva diferente da solicitada; desative a recuperação automática.')
        runs.append(((nx,ny),res))
    return compare_mesh_results(runs,limits)


def format_mesh_audit(report:dict) -> str:
    lines=['FOOTINGSEC7 | AUDITORIA DE MALHA — PRÉ-ANÁLISE',
           'Estado: '+report['status'],
           'Malhas: '+', '.join(f'{x}x{y}' for x,y in report['meshes']),
           'Critério numérico (não normativo): '+str(report['limits']),
           'Não representa verificação EC2/EC7 ou convergência física de regiões D.','']
    for c in report['cases']:
        lines.append(f"{c['case']} / {c['kind']} — {c['status']}")
        lines.append(c['reason'])
        if c.get('fixed_boundary_source_interferences'):
            lines.append('FONTES SOBRE FRONTEIRAS: '+str(c['fixed_boundary_source_interferences']))
        if c.get('fixed_boundary_missing_source_geometry'):
            lines.append('Fontes geométricas desconhecidas nas fronteiras: '+str(c['fixed_boundary_missing_source_geometry']))
        if c.get('d_region_candidates'):
            lines.append('Regiões D potenciais: '+', '.join(c['d_region_candidates'][:12]))
        lines.append(c.get('ec2_design_status','NÃO QUALIFICADO PARA EC2'))
        for row in c['critical'][:12]:
            lines.append(f"  {row['quantity']}: {row['previous']:.5g} -> {row['current']:.5g} "
                         f"{row['unit']}; delta={row['absolute_change']:.5g}, "
                         f"limite={row['allowance']:.5g}")
        lines.append('')
    return '\n'.join(lines)
