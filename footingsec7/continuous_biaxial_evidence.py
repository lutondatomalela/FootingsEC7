"""Conforming terminal N–My–Mz trial, not an EC2 design or adoption.

One symmetric catalogue arrangement per physical beam, common to every
selected terminal and ELU variant. Coverage is derived independently of the
recovered rows. Unselected terminals and project cases remain explicit.
No extrapolation to D regions, V/T, anchorage, service or detailing.
"""
from collections import Counter, defaultdict
from math import isfinite, pi
import numpy as np
from .section_biaxial import candidate_bars, check_candidate_biaxial
from .joint_nominal_tension import nominal_actions, tension_lower_bound
from .foundation import concrete_properties
from .calculation_progress import report

SCOPE=('Triagem N–My–Mz de secções conformes T3, EC2 3.1.7, 3.2.7 e 6.1. '
       'Armadura de ensaio, não adotada. Sem convergência resistente, V/T, '
       'regiões D, amarração, pormenorização ou ELS. '
       'Recobrimento global de projeto e estribo Ø8 usados como hipótese de ensaio.')
HEADERS=['Viga','Terminais selecionados','Terminais previstos','Respostas recuperadas',
         'Respostas previstas na amostra','Variantes ELU da amostra','Variantes ELU do projeto',
         'Armadura de ensaio por face','Tentativas N–My–Mz','Estado','Motivo / âmbito']
CASE_HEADERS=['Viga','Fundação física','Caso','N (kN)','My (kNm)','Mz (kNm)',
              'Vy (kN)','Vz (kN)','T (kNm)','Comparação N–My–Mz']


def _ids(values):
    rows=[tuple(v) for v in values if v[1]=='ELU']
    if len(set(rows))!=len(rows):raise ValueError('T3 N–M: variantes ELU repetidas.')
    return sorted(rows)


def attach_terminal_trials(result,materials,cover_m,requested_ids,project_ids):
    expected=_ids(requested_ids);full=_ids(project_ids)
    if not set(expected)<=set(full):raise ValueError('T3 N–M: amostra fora do cadastro.')
    if not expected:return
    if not isfinite(cover_m) or cover_m<=0:raise ValueError('T3 N–M: recobrimento inválido.')
    selected=set(result.mesh_audit.get('conforming_requested_members',[]))
    specs=result.mesh_audit.get('continuous_terminal_manifest',[])
    groups=defaultdict(list);keys=Counter((s['member'],s['beam']) for s in specs)
    for s in specs:groups[s['beam']].append(s)
    cases=defaultdict(list)
    for c in result.cases:cases[c.case,c.kind].append(c)
    rows=[];fyd=concrete_properties(materials)['fyd']
    for beam,all_specs in sorted(groups.items()):
        wanted=[s for s in all_specs if s['member'] in selected]
        if not wanted:continue
        report('Triagem N–My–Mz T3',len(rows),sum(any(s['member'] in selected for s in g) for g in groups.values()),beam)
        row=dict(beam=beam,selected_terminals=len(wanted),total_terminals=len(all_specs),
                 expected_responses=len(wanted)*len(expected),recovered_responses=0,
                 selected_variants=len(expected),project_variants=len(full),
                 complete_project_scope=False,design_eligible=False,attempts=0,
                 candidate=None,cases=[],missing=[],scope=SCOPE,status='BLOQUEADO')
        rows.append(row)
        actions=[]
        # Independent scope and identity, never use a favorable envelope from another case.
        if len(all_specs)!=2 or any(keys[s['member'],beam]!=1 for s in all_specs):
            row['reason']='Cadastro de terminais inválido ou duplicado.';continue
        if len({(s['width_m'],s['height_m']) for s in all_specs})!=1:
            row['reason']='Dimensões incompatíveis.';continue
        for s in wanted:
            for key in expected:
                why=None;recovered=None
                cs=cases.get(key,[])
                if len(cs)!=1 or cs[0].status!='VERIFICAR':why='Caso ausente, repetido ou rejeitado.'
                else:
                    rr=[r for r in cs[0].nodal_equilibrium.get('continuous_joint_evidence',[]) if r.get('member')==s['member']]
                    if len(rr)!=1 or (rr[0].get('case'),rr[0].get('kind'))!=key:why='Região ausente, repetida ou incoerente.'
                    elif rr[0].get('conforming',{}).get('equilibrium_ok') is not True:why='Equilíbrio conforme não demonstrado.'
                    else:
                        pp=[p for p in rr[0]['conforming'].get('ports',[]) if p.get('beam')==beam]
                        if len(pp)!=1:why='Terminal ausente ou repetido.'
                        else:
                            try:
                                p=pp[0]
                                if p.get('center_m')!=s['center_m'] or p.get('axis')!=s['axis'] or (p.get('width_m'),p.get('height_m'))!=(s['width_m'],s['height_m']):raise ValueError('Secção física não coincide com o cadastro.')
                                recovered=nominal_actions(p['wrench'],p['axis'])
                            except (KeyError,ValueError,TypeError,ArithmeticError) as exc:why=str(exc)
                if why:row['missing'].append(dict(member=s['member'],case=key[0],reason=why))
                else:actions.append(dict(member=s['member'],case=key[0],actions=recovered))
        row['recovered_responses']=len(actions);row['cases']=actions
        row['complete_project_scope']=len(wanted)==len(all_specs) and expected==full and not row['missing']
        if row['missing'] or not actions:row['reason']='Cobertura da amostra incompleta; não pesquisar candidato.';continue
        b,h=all_specs[0]['width_m'],all_specs[0]['height_m'];geo=dict(b=b,h=h)
        trials=sorted((2*n*pi*phi**2/4,n,phi) for n in range(2,7) for phi in (12,16,20,25,32))
        geometry_count=0;lower_rejected=0;nonconverged=0
        for area,n,phi in trials:
            candidate=dict(As_provided=area/2,beam_bar_diameter_mm=phi,beam_stirrup_diameter_mm=8)
            try:bars=candidate_bars(geo,candidate,cover_m,materials)
            except ValueError:continue
            geometry_count+=1
            # Necessary total tensile force bound; never sufficient.
            if any(tension_lower_bound(a['actions']['N_kN'],a['actions']['Mt_kNm'],a['actions']['Mz_kNm'],b,h)>area*fyd/1000+1e-8 for a in actions):
                lower_rejected+=1;continue
            row['attempts']+=1;checks=[]
            for a in actions:
                v=a['actions'];vec=[v[k] for k in ('N_kN','Vt_kN','Vz_kN','Torsion_kNm','Mt_kNm','Mz_kNm')]
                try:r=check_candidate_biaxial(geo,candidate,cover_m,materials,vec)
                except (ValueError,ArithmeticError,RuntimeError) as exc:
                    checks.append(dict(member=a['member'],case=a['case'],actions=v,comparison='NÃO DEMONSTRADO',reason=str(exc)));continue
                ok=all(z['equilibrium_ok'] and z['strain_domain_ok'] for z in r['checks'])
                checks.append(dict(member=a['member'],case=a['case'],actions=v,comparison='SATISFEITA — POR VERIFICAR' if ok else 'NÃO DEMONSTRADA',details=r))
            if all(a['comparison']=='SATISFEITA — POR VERIFICAR' for a in checks):
                row['candidate']=dict(bars_per_face=n,diameter_mm=phi,area_total_mm2=area,centroids=bars,cover_m=cover_m,stirrup_mm=8)
                row['cases']=checks;row['status']='COMPARAÇÃO N–My–Mz SATISFEITA — POR VERIFICAR';row['reason']=SCOPE;break
            nonconverged+=1
        row.update(geometry_candidates_examined=geometry_count,lower_bound_rejected=lower_rejected,unsatisfied_or_unresolved=nonconverged)
        if row['candidate'] is None:row['status']='NÃO DEMONSTRADO — TRIAGEM';row['reason']='Nenhum candidato de ensaio demonstrado no catálogo pesquisado; não prova insuficiência da secção.'
    result.mesh_audit['continuous_biaxial_trials']=dict(rows=rows,design_eligible=False,scope=SCOPE,selected_variants=len(expected),project_variants=len(full),
        expected_beams=len(rows),with_candidate=sum(r['candidate'] is not None for r in rows),complete_project_scope=sum(r['complete_project_scope'] for r in rows))


def summary_rows(result):
    for r in result.mesh_audit.get('continuous_biaxial_trials',{}).get('rows',[]):
        c=r['candidate'];yield [r['beam'],r['selected_terminals'],r['total_terminals'],r['recovered_responses'],r['expected_responses'],r['selected_variants'],r['project_variants'],f"{c['bars_per_face']}Ø{c['diameter_mm']}" if c else None,r['attempts'],r['status'],r['reason']]


def case_rows(result):
    for r in result.mesh_audit.get('continuous_biaxial_trials',{}).get('rows',[]):
        for a in r['cases']:
            v=a['actions'];yield [r['beam'],a['member'],a['case'],*[v[k] for k in ('N_kN','Mt_kNm','Mz_kNm','Vt_kN','Vz_kN','Torsion_kNm')],a.get('comparison','SEM CANDIDATO COMUM')]
        for a in r['missing']:yield [r['beam'],a['member'],a['case'],None,None,None,None,None,None,a['reason']]
