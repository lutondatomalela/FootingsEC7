"""Concomitant terminal N–My–Mz / Vy–Vz–T / longitudinal reserve audit.

Uses the existing conservative internal beam screens, not a normative spatial
interaction law. A single arrangement for the validated sample; never adopted.
"""
from math import pi, isfinite
import numpy as np
from .section_biaxial import candidate_bars, check_candidate_biaxial
from .network_design_checks import beam_biaxial_shear_torsion_screen
from .beam_longitudinal_reserve import longitudinal_reserve
from .foundation import concrete_properties
from .joint_nominal_tension import tension_lower_bound
from .calculation_progress import checkpoint

SCOPE=('Triagem conjunta experimental N–My–Mz, Vy–Vz–T e reserva longitudinal; '
       'EC2 6.1, 6.2.3, 6.3.2, 9.2.2/3. Soma espacial conservadora interna, '
       'sem prova de interação integral, amarração, regiões D, ELS ou convergência. '
       'Estribo Ø8 fechado e cot θ=2; nenhum candidato adotado.')
HEADERS=['Viga','Respostas recuperadas','Respostas previstas','Variantes da amostra','Variantes ELU do projeto','Varões por face superior/inferior','Varões adicionais por face lateral','Estribos de ensaio','Estado','Motivo / âmbito']
CASE_HEADERS=['Viga','Fundação física','Caso','N–My–Mz','Util. betão (triagem)','Util. estribos','Reserva longitudinal','Falta máx. de aço (mm²)','Comparação conjunta','Disposição ensaiada']
PITCHES=(200,175,150,125,100,75)
ACTION_KEYS=('N_kN','Vt_kN','Vz_kN','Torsion_kNm','Mt_kNm','Mz_kNm')


def _vector(a):
    v=[float(a[k]) for k in ACTION_KEYS]
    if not all(isfinite(x) for x in v):raise ValueError('Ações não finitas.')
    return v


def transverse_candidate(beam,candidate,cover,mat,actions):
    """Fixed diameter, common pitch. Conservative spacing cap for both planes
    and torsion, using the existing effective closed-loop perimeter.
    No detailing approval (bends, leg support and confinement not checked).
    """
    b,h=1000*beam['b'],1000*beam['h'];ds=candidate['beam_stirrup_diameter_mm'];phi=candidate['beam_bar_diameter_mm'];c=cover*1000
    d=h-c-ds-phi/2;dy=b-c-ds-phi/2
    screens=[beam_biaxial_shear_torsion_screen(a,b,h,d,c,ds,phi,mat,2.) for a in actions]
    if not screens:raise ValueError('Sem ações para triagem.')
    if any(v['interaction_biaxial_screen']>1+1e-9 for v in screens):return None,'betão'
    tef=screens[0]['tef_mm'];uk=2*(b+h-2*tef)
    cap=min(.75*d,.75*dy,uk/8,b,h)
    demand=max(v['Asw_s_required_closed_loop_mm2_mm'] for v in screens)
    for pitch in PITCHES:
        provision=2*pi*ds**2/4/pitch
        if pitch<=cap+1e-8 and provision>=demand-1e-10:
            return dict(candidate,d_mm=d,beam_stirrup_spacing_mm=pitch,Asw_s_provided_mm2_mm=provision,spacing_cap_mm=cap),None
    return None,'estribos'


def attach_terminal_interaction(result,materials,cover_m):
    source=result.mesh_audit.get('continuous_biaxial_trials');result.mesh_audit.pop('continuous_interaction_trials',None)
    if not source:return
    if not isfinite(cover_m) or cover_m<=0:raise ValueError('Recobrimento inválido.')
    manifest=result.mesh_audit.get('continuous_terminal_manifest',[]);rows=[];cp=concrete_properties(materials)
    for r in source['rows']:
        row=dict(beam=r['beam'],selected_terminals=r['selected_terminals'],total_terminals=r['total_terminals'],expected_responses=r['expected_responses'],recovered_responses=r['recovered_responses'],selected_variants=r['selected_variants'],project_variants=r['project_variants'],complete_project_scope=r['complete_project_scope'],design_eligible=False,candidate=None,cases=[],attempts=0,screen_rejections={},status='BLOQUEADO',reason='Cobertura ou geometria insuficiente.')
        rows.append(row)
        if r['status']=='BLOQUEADO' or r['missing'] or not r['cases'] or r['recovered_responses']!=r['expected_responses'] or len(r['cases'])!=r['expected_responses']:continue
        keys=[(a['member'],a['case']) for a in r['cases']]
        if len(set(keys))!=len(keys):continue
        specs=[s for s in manifest if s['beam']==r['beam']]
        if len(specs)!=2 or len({(s['width_m'],s['height_m']) for s in specs})!=1:continue
        b,h=specs[0]['width_m'],specs[0]['height_m'];beam=dict(b=b,h=h)
        try:actions=[_vector(a['actions']) for a in r['cases']]
        except (ValueError,TypeError,KeyError):continue
        catalogue=sorted((2*(n+side)*pi*phi**2/4,n,side,phi) for n in range(2,7) for side in range(3) for phi in (12,16,20,25,32))
        def reject(reason):row['screen_rejections'][reason]=row['screen_rejections'].get(reason,0)+1
        for area,n,side,phi in catalogue:
            checkpoint();base=dict(As_provided=n*pi*phi**2/4,beam_bar_diameter_mm=phi,beam_side_bars_per_face=side,beam_stirrup_diameter_mm=8)
            try:
                bars=candidate_bars(beam,base,cover_m,materials)
                candidate,why=transverse_candidate(beam,base,cover_m,materials,actions)
            except (ValueError,ArithmeticError):reject('geometria');continue
            if candidate is None:reject(why);continue
            # Face longitudinal minima, using actual candidate depth. Both
            # planes are screened conservatively; still not full detailing.
            minimum=max(.26*cp['fctm']/materials.fyk,.0013)
            if base['As_provided']<minimum*b*1000*candidate['d_mm'] or (side+2)*pi*phi**2/4<minimum*h*1000*(b*1000-cover_m*1000-8-phi/2):reject('aço mínimo indicativo');continue
            if any(tension_lower_bound(a[0],a[4],a[5],b,h)>area*cp['fyd']/1000+1e-8 for a in actions):reject('tração');continue
            row['attempts']+=1;checks=[]
            trial_label=f'{n}Ø{phi}/face; laterais {side}Ø{phi}/face; Ø8//{candidate["beam_stirrup_spacing_mm"]}'
            for k,a in zip(keys,actions):
                v=dict(member=k[0],case=k[1],nm_satisfied=False,comparison='NÃO DEMONSTRADA',trial=trial_label)
                try:
                    p=check_candidate_biaxial(beam,candidate,cover_m,materials,a)
                    q=longitudinal_reserve(beam,candidate,cover_m,materials,a,p)
                    nm=all(x['equilibrium_ok'] and x['strain_domain_ok'] for x in p['checks'])
                    ok=nm and q['passed'] and q['concrete_screen']<=1+1e-9 and q['stirrup_ratio']<=1+1e-9
                    if ok:
                        # Conservative absolute stress reserve used in the existing screen.
                        # Preserve the concomitant demand for the same actual bar index.
                        req=np.asarray(q['torsion_per_bar_mm2'])+np.asarray(q['shear_per_bar_mm2'])
                        aa=np.asarray(bars)[:,2]
                        stress=np.max([np.abs(np.asarray(z['steel_compression_MPa'])) for z in p['checks']],axis=0)+req/aa*cp['fyd']
                        if not np.isfinite(stress).all() or np.any(stress>cp['fyd']+1e-6):raise ValueError('Reserva individual incompatível com tensão de amarração.')
                        v['bond_trial_stress_MPa']=np.minimum(stress,cp['fyd']).tolist()
                    v.update(nm_satisfied=nm,concrete_screen=q['concrete_screen'],stirrup_ratio=q['stirrup_ratio'],reserve_satisfied=q['passed'],max_shortage_mm2=max((z['sum_shortage_mm2'] for z in q['checks']),default=None),comparison='SATISFEITA — POR VERIFICAR' if ok else 'NÃO DEMONSTRADA')
                except (ValueError,TypeError,KeyError,ArithmeticError,RuntimeError) as exc:v['reason']=str(exc)
                checks.append(v)
            if all(v['comparison']=='SATISFEITA — POR VERIFICAR' for v in checks):
                row.update(candidate=dict(bars_per_face=n,side_bars_per_face=side,diameter_mm=phi,total_area_mm2=area,stirrup_mm=8,spacing_mm=candidate['beam_stirrup_spacing_mm'],spacing_cap_mm=candidate['spacing_cap_mm'],cover_m=cover_m,centroids=bars),cases=checks,status='COMPARAÇÕES SATISFEITAS — POR VERIFICAR',reason=SCOPE);break
            reject('N–M / reserva');row['cases']=checks
        if row['candidate'] is None:row.update(status='NÃO DEMONSTRADO — TRIAGEM',reason='Nenhum candidato comum demonstrado no catálogo discreto. '+SCOPE)
    result.mesh_audit['continuous_interaction_trials']=dict(rows=rows,design_eligible=False,scope=SCOPE,expected_beams=len(rows),with_candidate=sum(r['candidate'] is not None for r in rows))


def summary_rows(result):
    for r in result.mesh_audit.get('continuous_interaction_trials',{}).get('rows',[]):
        c=r['candidate'];yield [r['beam'],r['recovered_responses'],r['expected_responses'],r['selected_variants'],r['project_variants'],f"{c['bars_per_face']}Ø{c['diameter_mm']}" if c else None,c['side_bars_per_face'] if c else None,f"Ø{c['stirrup_mm']}//{c['spacing_mm']} mm" if c else None,r['status'],r['reason']]


def case_rows(result):
    for r in result.mesh_audit.get('continuous_interaction_trials',{}).get('rows',[]):
        for a in r['cases']:yield [r['beam'],a['member'],a['case'],a['nm_satisfied'],a.get('concrete_screen'),a.get('stirrup_ratio'),a.get('reserve_satisfied'),a.get('max_shortage_mm2'),a['comparison'],a.get('trial')]
