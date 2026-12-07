"""EC2 | Auditoria mecânica de vigas de redes de fundações (etapa v1.71).

IMPORTANTE: este módulo não certifica um dimensionamento EC2 integral.
Reúne solicitações concomitantes OpenSeesPy, flexão, corte, torção,
armaduras declaradas, geometria e amarração reta num *screen* rastreável.
Aprovação global é IMPOSSÍVEL sem regiões D, nós, punçoamento, ELS, etc.

Base: NP EN 1992-1-1:2010, §§3.1,3.2,6.1,6.2.3,6.3.2,6.5,7.3,
8.2,8.4,9.2 (e A1:2019 e Anexo Nacional, sujeitos a conferência).
Biasioli et al., JRC EUR 26566 (2014), DOI 10.2788/35386.
Valores de parâmetros escolhidos pelo utilizador não são parâmetros normativos.
Unidades: N/mm²=MPa, mm, kN e kNm.
"""
from __future__ import annotations

from dataclasses import asdict, dataclass
from math import isfinite, pi, sqrt, ceil
from typing import Any, Mapping, Sequence

from .data import Materials
from .foundation import concrete_properties
from .foundation_network import NetworkBeam, NetworkResult
from .joint_d_regions import straight_bond_screen

NORM = 'NP EN 1992-1-1:2010 + A1:2019 (confirmar Anexo Nacional PT)'
STATUS = 'TRIAGEM EC2 — NÃO APROVAÇÃO STR/GEO/ELS'
CITATIONS = {
    'flexion':'NP EN 1992-1-1:2010, §§3.1.7, 6.1, 9.2.1.1',
    'shear':'NP EN 1992-1-1:2010, §§6.2.2, 6.2.3, 9.2.2',
    'torsion':'NP EN 1992-1-1:2010, §§6.3.1–6.3.2 (6.26–6.31), 9.2.3',
    'anchorage':'NP EN 1992-1-1:2010, §§8.2, 8.4.2–8.4.4',
    'd_regions':'NP EN 1992-1-1:2010, §§5.6.4, 6.5, 8.4',
    'service':'NP EN 1992-1-1:2010, §§7.2–7.4',
}


def _pos(value: Any, name: str, *, zero: bool=False) -> float:
    if isinstance(value, bool):
        raise ValueError(f'{name}: valor booleano inválido.')
    try: x=float(value)
    except (TypeError,ValueError,OverflowError) as exc: raise ValueError(f'{name}: valor inválido.') from exc
    if not isfinite(x) or (x<0 if zero else x<=0):
        raise ValueError(f'{name}: valor não finito ou fora do domínio.')
    return x


def _bars(raw: Mapping[str,Any], key: str) -> dict:
    if not isinstance(raw,Mapping):raise ValueError(f'{key}: definição de varões em falta.')
    phi=_pos(raw.get('diameter_mm'),key+' Ø')
    n=raw.get('count')
    if isinstance(n,bool) or not isinstance(n,int) or not 1<=n<=30 or phi not in (10.,12.,16.,20.,25.,32.):
        raise ValueError(f'{key}: varões devem ter n inteiro e Ø10/12/16/20/25/32.')
    return dict(phi=phi,n=n,area=n*pi*phi*phi/4,
        anchor_a=_pos(raw.get('anchor_A_mm'),key+' lbd A',zero=True),
        anchor_b=_pos(raw.get('anchor_B_mm'),key+' lbd B',zero=True))


def _section_bending(m_kNm:float, steel:dict, bw_mm:float, d_mm:float, mat:Materials, cp:dict) -> dict:
    """Bloco rectangular EC2 para secção SIMPLESMENTE armada, sem axial."""
    fcd=cp['fcd']; fyd=cp['fyd'];lam=cp['lambda'];eta=cp['eta']
    area=steel['area'];x=area*fyd/(eta*fcd*bw_mm*lam)
    mr=area*fyd*(d_mm-lam*x/2)/1e6
    x_limit=(.45 if mat.fck<=50 else .35)*d_mm  # limite conservador interno, não limiar geral EC2
    a_min=max(.26*cp['fctm']/mat.fyk,.0013)*bw_mm*d_mm
    return dict(d_mm=d_mm,As_min_mm2=a_min,As_provided_mm2=area,
        x_mm=x,x_limit_mm=x_limit,MEd_kNm=m_kNm,MRd_kNm=mr,
        utilisation=m_kNm/mr if mr>0 else float('inf'),
        status=('OK_TRIAGEM' if area>=a_min and x<=x_limit and mr+1e-9>=m_kNm
                else 'NÃO_SATISFAZ'),citation=CITATIONS['flexion'])


def _geometry(b:NetworkBeam,detail:Mapping[str,Any],mat:Materials) -> tuple[dict,dict,dict,dict]:
    if not isinstance(detail,Mapping):raise ValueError('Detalhe EC2 em falta.')
    if not str(detail.get('materials_source','')).strip():
        raise ValueError('Exigir fonte dos materiais EC2; não inferir da rigidez Ecm.')
    cover=_pos(detail.get('cover_mm'),'c_nom')
    if cover<20: raise ValueError('Recobrimento <20 mm: fora do domínio conservador deste módulo.')
    top=_bars(detail.get('top'), 'top')
    bottom=_bars(detail.get('bottom'), 'bottom')
    raw=detail.get('stirrups')
    if not isinstance(raw,Mapping):raise ValueError('Estribos em falta.')
    phi=_pos(raw.get('diameter_mm'),'Ø estribo')
    legs=raw.get('legs')
    if phi not in (6.,8.,10.,12.,16.) or isinstance(legs,bool) or legs!=2:
        raise ValueError('Estribos: esta auditoria conservadora só admite 2 ramos; disposições diferentes exigem modelo próprio.')
    spacing=_pos(raw.get('spacing_mm'),'espaçamento estribos')
    closed=raw.get('closed') is True
    width=b.b*1000; height=b.h*1000
    if width<=2*(cover+phi+16) or height<=2*(cover+phi+16):
        raise ValueError('Secção sem espaço para a armadura proposta.')
    dg=_pos(mat.max_aggregate_mm,'dimensão máxima agregado',zero=True)
    # Verificação de uma camada, §8.2: min claro >= max(20,Ø,dg+5).
    geometries={}
    for face,bar in (('top',top),('bottom',bottom)):
        n=bar['n'];dia=bar['phi']
        if n<2: raise ValueError(f'{face}: exigir pelo menos dois varões por face.')
        clear=(width-2*(cover+phi)-n*dia)/(n-1)
        minimum=max(20.,dia,dg+5.)
        geometries[face]=dict(clear_spacing_mm=clear,required_clear_mm=minimum,
            status='OK_TRIAGEM' if clear+1e-9>=minimum else 'NÃO_SATISFAZ')
    return dict(width_mm=width,height_mm=height,cover_mm=cover,stirrup_dia_mm=phi,
                stirrup_spacing_mm=spacing,legs=legs,closed=closed,bar_spacing=geometries),top,bottom,raw


def _torsion_and_shear(v_kN:float,t_kNm:float,det:Mapping[str,Any],g:dict,
                       mat:Materials,cp:dict,d_mm:float) -> dict:
    b,h=g['width_mm'],g['height_mm'];s=g['stirrup_spacing_mm']
    cot=_pos(det.get('cot_theta'),'cot theta')
    if not 1.0<=cot<=2.5:
        raise ValueError('cot(theta) fora da faixa conservadora [1;2,5]. Conferir Anexo Nacional.')
    z=.9*d_mm
    fyd=cp['fyd'];fcd=cp['fcd'];nu1=.6*(1-mat.fck/250.)
    if nu1<=0:raise ValueError('nu1 inválido: betão fora do domínio.')
    # Varões rectos apenas; estribos fechados para torção. §6.3.2.
    area=b*h; perimeter=2*(b+h)
    a_long=g['cover_mm']+g['stirrup_dia_mm']+max(det['top']['diameter_mm'],det['bottom']['diameter_mm'])/2
    tef=max(area/perimeter,2*a_long)
    if min(b,h)<=2*tef:raise ValueError('Secção torsional sem contorno interno válido.')
    Ak=(b-tef)*(h-tef);uk=2*((b-tef)+(h-tef))
    theta_factor=cot/(cot*cot+1.)  # sin theta cos theta
    vrdmax=b*z*nu1*fcd/(cot+1/cot)/1000
    trdmax=2*nu1*fcd*Ak*tef*theta_factor/1e6
    # Efeito concomitante das duas componentes transversas deve ser tratado em 3D.
    # Vz no eixo local z; Vy é auditado e não aprovado neste módulo.
    req_shear=v_kN*1000/(z*fyd*cot)
    req_torsion=t_kNm*1e6/(2*Ak*fyd*cot)   # área de UM ramo / espaçamento
    req_min=.08*sqrt(mat.fck)/mat.fyk*b
    leg_area=pi*g['stirrup_dia_mm']**2/4
    total_prov=g['legs']*leg_area/s
    # Conservador para dois ramos resistentes a Vz: ambos suportam esforços de torção do mesmo sentido.
    required_total=max(req_min,req_shear)+2*req_torsion
    shear_vrds=total_prov*z*fyd*cot/1000
    # Torção obriga a estribos FECHADOS e armadura longitudinal ao longo do perímetro.
    torsion_req_long=t_kNm*1e6*uk*cot/(2*Ak*fyd)
    tor=det.get('torsion_longitudinal')
    tor_info=None
    if t_kNm>1e-8:
        tor_info=_bars(tor,'torsion_longitudinal')
        if tor_info['n']<4:
            raise ValueError('Torção: mínimo de quatro varões longitudinais nos cantos.')
        # EC2 §9.2.3(4): cantos + espaçamento máximo de 350 mm no contorno interior.
        wi=b-2*(g['cover_mm']+g['stirrup_dia_mm']+tor_info['phi']/2)
        hi=h-2*(g['cover_mm']+g['stirrup_dia_mm']+tor_info['phi']/2)
        n_min=2*ceil(wi/350)+2*ceil(hi/350)
        if tor_info['n']<n_min:
            raise ValueError(f'Torção EC2 §9.2.3(4): {tor_info["n"]} varões insuficientes para limite de 350 mm (mínimo geométrico {n_min}).')
    demand_ratio=v_kN/vrdmax+t_kNm/trdmax
    max_spacing=(min(perimeter/8.,.75*d_mm,min(b,h)) if t_kNm>1e-8 else min(600.,.75*d_mm))
    # A regra de espaçamento torsional e sua geometria exigem estudo de pormenor.
    ok=(demand_ratio<=1+1e-9 and total_prov>=required_total-1e-9 and
        s<=max_spacing+1e-9 and (t_kNm<1e-8 or (g['closed'] and
        tor_info is not None and tor_info['area']>=torsion_req_long)))
    return dict(VEd_kN=v_kN,TEd_kNm=t_kNm,VRdmax_kN=vrdmax,TRdmax_kNm=trdmax,
        interaction_6_29=demand_ratio,Asw_per_s_required_mm2_mm=required_total,
        Asw_per_s_provided_mm2_mm=total_prov,Asw_per_s_min_mm2_mm=req_min,
        Asw_per_s_shear_mm2_mm=req_shear,Asw_per_s_torsion_per_leg_mm2_mm=req_torsion,
        Asl_torsion_required_mm2=torsion_req_long,
        Asl_torsion_provided_mm2=tor_info['area'] if tor_info else 0.,
        Ak_mm2=Ak,tef_mm=tef,uk_mm=uk,z_mm=z,cot_theta=cot,
        stirrup_spacing_max_screen_mm=max_spacing,VRds_kN=shear_vrds,
        status='OK_TRIAGEM' if ok else 'NÃO_SATISFAZ',
        citation=CITATIONS['shear']+'; '+CITATIONS['torsion'])


def _anchorage(det:Mapping[str,Any],top:dict,bottom:dict,mat:Materials,t_required:bool) -> dict:
    records={}
    for name,bar in (('top',top),('bottom',bottom)):
        fbd,lb_rqd,lb=straight_bond_screen(bar['phi'],mat,eta1=.7)
        records[name]=dict(fbd_MPa=fbd,lbrqd_mm=lb_rqd,lbd_screen_mm=lb,
            anchor_A_mm=bar['anchor_a'],anchor_B_mm=bar['anchor_b'],
            status='OK_TRIAGEM' if min(bar['anchor_a'],bar['anchor_b'])+1e-9>=lb else 'NÃO_SATISFAZ')
    if t_required:
        bar=_bars(det['torsion_longitudinal'],'torsion_longitudinal')
        fbd,lb_rqd,lb=straight_bond_screen(bar['phi'],mat,eta1=.7)
        records['torsion_longitudinal']=dict(fbd_MPa=fbd,lbrqd_mm=lb_rqd,lbd_screen_mm=lb,
            anchor_A_mm=bar['anchor_a'],anchor_B_mm=bar['anchor_b'],
            status='OK_TRIAGEM' if min(bar['anchor_a'],bar['anchor_b'])+1e-9>=lb else 'NÃO_SATISFAZ')
    return dict(status=('OK_TRIAGEM' if all(v['status']=='OK_TRIAGEM' for v in records.values())
                        else 'NÃO_SATISFAZ'),faces=records,citation=CITATIONS['anchorage'],
        limitation='Apenas comprimentos rectos declarados; não confirma confinamento, splitting, localização da armadura ou zonas nodais.')


def _check_one_beam(case, action:dict,beam:NetworkBeam,detail:Mapping[str,Any],mat:Materials)->dict:
    if str(action.get('start'))!=beam.start or str(action.get('end'))!=beam.end or (
       beam.name and action.get('name')!=beam.name):
        raise ValueError('Ordem/ID das vigas não corresponde aos resultados OpenSeesPy.')
    ends=[]
    for key in ('end_A','end_B'):
        a=action[key]
        if not isinstance(a,(list,tuple)) or len(a)!=6 or not all(isfinite(float(v)) for v in a):
            raise ValueError('Esforços locais 6D inválidos.')
        ends.append([float(v) for v in a])
    from .beam_span_actions import beam_action_points
    sections=[a for a,_ in beam_action_points(action)]
    n=max(abs(v[0]) for v in sections);vy=max(abs(v[1]) for v in sections)
    vz=max(abs(v[2]) for v in sections);torsion=max(abs(v[3]) for v in sections)
    my=max(abs(v[4]) for v in sections);mz=max(abs(v[5]) for v in sections)
    result=dict(beam=beam.name or f'{beam.start}_{beam.end}',case=case.case,kind=case.kind,
        nodes=(beam.start_node,beam.end_node),end_A=ends[0],end_B=ends[1],
        envelope=dict(N_kN=n,Vy_kN=vy,Vz_kN=vz,T_kNm=torsion,My_kNm=my,Mz_kNm=mz),
        status='NÃO QUALIFICADO',warnings=[],references=CITATIONS)
    if case.kind!='ELU' or case.status!='VERIFICAR':
        result['warnings'].append('Combinação não ELU ou rede sem equilíbrio admissível.');return result
    if detail is None:
        result['warnings'].append('Pormenorização não fornecida para esta viga.');return result
    try:
        geo,top,bottom,st=_geometry(beam,detail,mat)
        cp=concrete_properties(mat)
        top_d=geo['height_mm']-geo['cover_mm']-geo['stirrup_dia_mm']-top['phi']/2
        bottom_d=geo['height_mm']-geo['cover_mm']-geo['stirrup_dia_mm']-bottom['phi']/2
        if min(top_d,bottom_d)<=0:raise ValueError('Altura útil inválida.')
        # Dimensionamento conservador de AMBAS as faces para o máximo absoluto My.
        result['flexion']={
            'top':_section_bending(my,top,geo['width_mm'],top_d,mat,cp),
            'bottom':_section_bending(my,bottom,geo['width_mm'],bottom_d,mat,cp)}
        result['shear_torsion']=_torsion_and_shear(vz,torsion,detail,geo,mat,cp,min(top_d,bottom_d))
        result['anchorage']=_anchorage(detail,top,bottom,mat,torsion>1e-8)
        result['spacing']=geo['bar_spacing']
        if n>.01:
            result['warnings'].append('Esforço normal N: flexão composta N–M não resolvida por este módulo.')
        if vy>.01:result['warnings'].append('Esforço transverso local Vy: corte biaxial/combinação espacial pendente.')
        if mz>.01:result['warnings'].append('Momento local Mz: flexão biaxial e disposição lateral pendentes.')
        if torsion>1e-8:result['warnings'].append('Pormenor completo de estribos de torção, continuidade e região D por verificar.')
        if any(row['status']!='OK_TRIAGEM' for row in result['flexion'].values()):
            result['warnings'].append('Flexão: armadura insuficiente ou secção fora do âmbito.')
        if result['shear_torsion']['status']!='OK_TRIAGEM':
            result['warnings'].append('Corte/torção: resistência ou armaduras insuficientes.')
        if result['anchorage']['status']!='OK_TRIAGEM':
            result['warnings'].append('Amarração reta: comprimento declarado insuficiente.')
        if any(v['status']!='OK_TRIAGEM' for v in geo['bar_spacing'].values()):
            result['warnings'].append('Espaçamento livre de varões insuficiente.')
        result['status']='TRIAGEM PARCIAL SATISFEITA — NÃO APROVAÇÃO' if not result['warnings'] else 'NÃO QUALIFICADO'
    except (TypeError,ValueError,KeyError,ZeroDivisionError,OverflowError) as exc:
        result['warnings'].append(f'Dados inválidos: {exc}')
    return result


def audit_network_ec2(result:NetworkResult, beams:Sequence[NetworkBeam],mat:Materials,
                      details:Mapping[str,Any], *, mesh_audit:dict|None=None) -> dict:
    """Auditoria de TODOS os casos e vigas com bloqueios fail-closed.

    Os detalhes nunca são inferidos a partir do Ecm ou de resultados numéricos.
    Apenas etiquetas de TRIAGEM, nunca aprovação de STR/GEO/ELS.
    """
    if not isinstance(result,NetworkResult) or not beams:
        raise ValueError('Rede calculada e vigas são obrigatórias.')
    if not isinstance(details,Mapping):raise ValueError('Detalhes EC2 devem ser um dicionário.')
    if any(not isfinite(float(getattr(mat,k))) or getattr(mat,k)<=0 for k in ('fck','fyk','gamma_c','gamma_s','alpha_cc')):
        raise ValueError('Materiais EC2 inválidos.')
    if not 12 <= mat.fck <= 50 or mat.fyk not in (400,500):
        raise ValueError('Auditoria EC2 limitada a C12/15–C50/60 e A400/A500; valores fora do domínio.')
    ids=[b.name or f'{b.start}_{b.end}' for b in beams]
    if len(set(ids))!=len(ids):raise ValueError('Vigas sem identificadores únicos no auditor EC2.')
    unknown=set(details)-set(ids)
    if unknown:raise ValueError('Detalhes EC2 referem vigas não existentes: '+', '.join(sorted(unknown)))
    case_rows=[]
    for case in result.cases:
        if not case.beam_actions:
            case_rows.append(dict(case=case.case,kind=case.kind,status='NÃO QUALIFICADO',
                 warning='Sem esforços locais de vigas; sem dimensionamento.'));continue
        if len(case.beam_actions)!=len(beams):
            case_rows.append(dict(case=case.case,kind=case.kind,status='NÃO QUALIFICADO',
                 warning='Número de vigas nos resultados incompatível com o cadastro.'));continue
        beamrows=[_check_one_beam(case,a,b,details.get(b.name or f'{b.start}_{b.end}'),mat)
                  for a,b in zip(case.beam_actions,beams)]
        case_rows.append(dict(case=case.case,kind=case.kind,status='NÃO QUALIFICADO',beams=beamrows))
    has_elu=any(c.kind=='ELU' for c in result.cases)
    audit_valid=mesh_audit is not None and mesh_audit.get('status')=='ESTABILIDADE NUMÉRICA PRELIMINAR'
    return dict(title='AUDITORIA EC2 DE VIGAS — NÃO É CERTIFICADO DE DIMENSIONAMENTO',
        status='NÃO QUALIFICADO PARA PROJECTO/EXECUÇÃO',norm=NORM,network=result.name,
        materials=asdict(mat),materials_source=[str(d.get('materials_source','')) for d in details.values() if isinstance(d,Mapping)],
        cases=case_rows,checks=dict(elu_present=has_elu,mesh_numerically_stable=audit_valid,
            regions_D_qualified=False,punching_verified=False,crack_verified=False,
            long_term_sls_verified=False,geotechnical_verified=False,windows_validated=False),
        citations=CITATIONS,
        bibliography=[
            'IPQ, NP EN 1992-1-1:2010 (EN 1992-1-1:2004 + AC:2008), com NP EN 1992-1-1:2010/A1:2019, verificar NA aplicável.',
            'Biasioli et al., Eurocode 2: Background and Applications—Design of Concrete Buildings, EUR 26566, JRC, 2014, DOI:10.2788/35386.',
            'fib, Model Code for Concrete Structures 2010, 2013, DOI:10.1002/9783433604090 (complementar, não substitui NP EN).'],
        limitations=['Resultados da viga vêm das extremidades de elasticBeamColumn; exige convergência das secções físicas.',
            'As duas faces usam envelope conservadora |My|; N, Vy e Mz necessitam dimensionamento combinado.',
            'Regiões D, ligação viga-sapata, fadiga, punçoamento, cobrimento de durabilidade e ELS não validados.',
            'Tolerâncias e x/d são barreiras internas, não provas de conformidade EC2.'])


def beams_from_network_config(config:dict,entries:list,coordinates:dict) -> list[NetworkBeam]:
    """Recupera a ordem e os nós verdadeiros das vigas do cadastro, sem suposições geométricas."""
    from .network_catalog import resolve_network_joint_beams
    rows=resolve_network_joint_beams(config.get('beams',[]),entries,coordinates)
    return [NetworkBeam(str(r['start']),str(r['end']),float(r['b']),float(r['h']),
                        Ecm_MPa=float(r.get('Ecm_MPa',31000.)),nu=float(r.get('nu',.2)),
                        name=str(r.get('name','')),
                        **{k:r[k] for k in ('start_node','end_node','start_x','start_y','end_x','end_y') if k in r})
            for r in rows]


def format_ec2_network_audit(report:dict)->str:
    lines=['FOOTINGSEC7 | TRIAGEM EC2 DAS VIGAS — SEM APROVAÇÃO',
           'Rede: '+report['network'], 'Estado: '+report['status'],
           'Normas: '+report['norm'],
           'A auditoria não fecha regiões D, geometria de ancoragem, punçoamento, ELS ou GEO.','']
    for case in report['cases']:
        lines.append(f"{case['case']} ({case['kind']}): {case['status']}")
        if case.get('warning'):lines.append('  '+case['warning'])
        for beam in case.get('beams',[]):
            lines.append(f"  {beam['beam']}: {beam['status']}; My={beam['envelope']['My_kNm']:.3f} kNm; "
                         f"Vz={beam['envelope']['Vz_kN']:.3f} kN; T={beam['envelope']['T_kNm']:.3f} kNm")
            if 'flexion' in beam:
                for name,check in beam['flexion'].items():
                    lines.append(f"    {name}: As={check['As_provided_mm2']:.1f} mm², MRd={check['MRd_kNm']:.2f} kNm, "
                                 f"MEd={check['MEd_kNm']:.2f} kNm; {check['status']}")
            if 'shear_torsion' in beam:
                check=beam['shear_torsion']
                lines.append(f"    V+T: interação={check['interaction_6_29']:.3f}; "
                             f"Asw/s={check['Asw_per_s_provided_mm2_mm']:.3f}/" 
                             f"{check['Asw_per_s_required_mm2_mm']:.3f} mm²/mm; {check['status']}")
            for warning in beam['warnings']:
                lines.append('    BLOQUEIO/PENDÊNCIA: '+warning)
    lines.extend(['', 'CRITÉRIOS NORMATIVOS:',
                  *(' - '+k+': '+v for k,v in report['citations'].items()),
                  '', 'ESTADO GLOBAL: NÃO QUALIFICADO PARA PROJECTO/EXECUÇÃO'])
    return '\n'.join(lines)
