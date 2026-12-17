"""Concomitant supplementary longitudinal steel screen on fixed bar centroids.
EC2 (6.28), (6.18), 9.2.3. No compression credit. Two-way shear addition
is deliberately assigned to BOTH opposite faces; an internal conservative
screen, not a normative spatial interaction formula. Only assesses available
steel stress reserve using the absolute existing steel stress; anchorage, splitting and exact stress-field compatibility
are not established. Units mm, MPa, kN, kNm.
"""
from math import isfinite
import numpy as np
from .foundation import concrete_properties
from .network_design_checks import beam_biaxial_shear_torsion_screen


def longitudinal_reserve(beam,candidate,cover,mat,actions,biaxial):
    bars=np.asarray(biaxial['bar_centroids_yz_mm2'],float)
    if bars.ndim!=2 or bars.shape[1]!=3 or not np.isfinite(bars).all() or np.any(bars[:,2]<=0):raise ValueError('Varões inválidos.')
    b,h=1000*beam['b'],1000*beam['h'];cot=2.
    v=beam_biaxial_shear_torsion_screen(actions,b,h,candidate['d_mm'],1000*cover,candidate['beam_stirrup_diameter_mm'],candidate['beam_bar_diameter_mm'],mat,cot)
    fyd=concrete_properties(mat)['fyd'];tef=v['tef_mm'];lengths=(h-tef,b-tef);uk=2*sum(lengths)
    # Partition torsion demand between walls; corners receive contributions
    # from both walls exactly once each, without reusing the same steel reserve.
    torsion_area=float(v['Asl_torsion_required_mm2']);torsion=np.zeros(len(bars));shear=np.zeros(len(bars));faces=[]
    for axis,side_length,V in ((0,lengths[0],actions[1]),(1,lengths[1],actions[2])):
        along=1-axis
        for side in (-1,1):
            end=max(side*bars[:,axis]);ids=np.flatnonzero(abs(side*bars[:,axis]-end)<=1e-7)
            ids=ids[np.argsort(bars[ids,along])];coords=bars[ids,along]
            if len(ids)<2 or coords[-1]-coords[0]<=1e-8:raise ValueError('Face sem armadura longitudinal distribuível.')
            dif=np.diff(coords);weights=np.r_[dif[0]/2,(dif[:-1]+dif[1:])/2,dif[-1]/2]/(coords[-1]-coords[0])
            torsion[ids]+=torsion_area*side_length/uk*weights
            shear[ids]+=abs(V)*1000*cot/(2*fyd)*weights
            faces.append(dict(axis=axis,side=side,bar_indices=ids.tolist(),torsion_area_mm2=torsion_area*side_length/uk,max_spacing_mm=float(max(dif))))
    if abs(sum(torsion)-torsion_area)>1e-8*max(1.,torsion_area):raise ValueError('Área longitudinal de torção não conservada.')
    req=torsion+shear;checks=[]
    for r in biaxial['checks']:
        if not (r['equilibrium_ok'] and r['strain_domain_ok']):continue
        ss=np.asarray(r['steel_compression_MPa'],float)
        if ss.shape!=(len(bars),) or not np.isfinite(ss).all():raise ValueError('Tensões de aço inválidas.')
        reserve=bars[:,2]*np.clip(1-abs(ss)/fyd,0,1)
        shortage=np.maximum(req-reserve,0);checks.append(dict(required_mm2=req.tolist(),reserve_mm2=reserve.tolist(),shortage_mm2=shortage.tolist(),sum_shortage_mm2=float(sum(shortage)),passed=bool(np.all(shortage<=1e-7))))
    spacing_ok=all(f['max_spacing_mm']<=350+1e-8 for f in faces) if torsion_area>1e-8 else True
    complete=len(checks)==len(biaxial['checks']) and bool(checks)
    ok=complete and spacing_ok and all(c['passed'] for c in checks)
    return dict(status='RESERVA SATISFEITA — POR VERIFICAR' if ok else 'RESERVA NÃO DEMONSTRADA',complete=complete,passed=ok,spacing_ok=spacing_ok,faces=faces,torsion_area_mm2=torsion_area,additional_shear_area_mm2=float(sum(shear)),torsion_per_bar_mm2=torsion.tolist(),shear_per_bar_mm2=shear.tolist(),checks=checks,concrete_screen=v['interaction_biaxial_screen'],stirrup_ratio=v['Asw_s_required_closed_loop_mm2_mm']/candidate['Asw_s_provided_mm2_mm'],scope='EC2 6.28, 6.18, 9.2.3; reserva local descontando a tensão absoluta já mobilizada, sem crédito da compressão, corte adicionado às duas faces opostas; triagem interna, não verificação integral nem amarração.')


def attach_beam_interaction(result,config,project):
    """Use the same fixed candidate at every recovered ELU section in normal
    network postprocessing. Export compact rows; full strain-state audit is
    available separately. Never let a comparison imply an integral STR pass.
    """
    from .section_biaxial import check_candidate_biaxial
    from .beam_span_actions import beam_action_points
    from .calculation_progress import report,checkpoint
    candidates={r['element']:r for r in result.design_screen if r.get('section','').startswith('Viga')}
    beams={b.get('name') or f'{b["start"]}_{b["end"]}':b for b in config.get('beams',[])}
    for i,c in enumerate(result.cases):
        if c.kind!='ELU' or c.status!='VERIFICAR':continue
        report('Interação dos esforços das vigas',i,len(result.cases),c.case)
        rows=[]
        for b in c.beam_actions:
            name=b.get('name');base=dict(element=name,scope='Comparações N–My–Mz e reserva de aço para corte/torção; amarração, regiões D e interação integral por verificar.')
            if b.get('internal_rib') or name not in candidates or name not in beams or not b.get('span_sections'):
                rows.append(dict(base,status='POR VERIFICAR',reason='Secção composta, armadura candidata ou recuperação física do vão indisponível.'));continue
            if candidates[name].get('candidate_search_state') in ('SEM_CANDIDATO_COMUM','ERRO_PESQUISA','SEM_RESPOSTA','INAPLICAVEL'):
                rows.append(dict(base,status='POR VERIFICAR',reason='Sem disposição candidata comum para interação; flexão/corte separados são apenas diagnósticos.'));continue
            for actions,section in beam_action_points(b):
                checkpoint();r=dict(base,section=section,actions=list(actions),status='POR VERIFICAR')
                try:
                    p=check_candidate_biaxial(beams[name],candidates[name],project.geometry.c_nom,project.materials,actions)
                    q=longitudinal_reserve(beams[name],candidates[name],project.geometry.c_nom,project.materials,actions,p)
                    nm=all(x['equilibrium_ok'] and x['strain_domain_ok'] for x in p['checks'])
                    favourable=nm and q['passed'] and q['concrete_screen']<=1+1e-9 and q['stirrup_ratio']<=1+1e-9
                    r.update(nm_satisfied=nm,reserve_complete=q['complete'],reserve_satisfied=q['passed'],concrete_screen=q['concrete_screen'],stirrup_ratio=q['stirrup_ratio'],torsion_area_mm2=q['torsion_area_mm2'],additional_shear_area_mm2=q['additional_shear_area_mm2'],max_shortage_mm2=max((v['sum_shortage_mm2'] for v in q['checks']),default=None),status='COMPARAÇÕES SATISFEITAS — POR VERIFICAR' if favourable else 'CANDIDATO NÃO DEMONSTRADO')
                except (ValueError,TypeError,KeyError,ArithmeticError) as exc:r['reason']=str(exc)
                rows.append(r)
        c.horizontal_audit['beam_interaction_reserve']=rows
