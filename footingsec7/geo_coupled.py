"""Auditoria geotécnica conservadora de resultados MEF 3D do conjunto.

NP EN 1997-1:2010: 6.5.2 (capacidade), 6.5.3 (deslizamento),
6.6 (assentamentos); Anexo D (exemplo de solução analítica).

IMPORTANTE: a reação do contacto NÃO é a resistência última do terreno.
O módulo não aprova GEO e não usa um resultado elástico como prova de
resistência; regista cargas, excentricidades e condicionantes GEO/ELS.
"""
from __future__ import annotations

from dataclasses import dataclass
from math import cos, sin, radians, hypot, isfinite, tan, atan
from typing import Any

from .soil_limit import is_sls_limit
from .opensees_3d import Mesh3D, OpenSees3DResult
from .geo_sliding_torsion import SlidingTorsionScreen, audit_sliding_torsion
from .geo_capacity_screen import (BearingScreen, SlidingScreen, bearing_screen,
                                  inclined_bearing_screen, sliding_screen)


@dataclass(frozen=True)
class GeoPadAudit:
    pad_index: int
    N_contact_kN: float
    q_max_kPa: float
    contact_pct: float
    x_resultant_m: float | None
    y_resultant_m: float | None
    eccentricity_B_m: float | None
    eccentricity_L_m: float | None
    B_eff_m: float | None
    L_eff_m: float | None
    bearing_area_eff_m2: float | None
    status: str
    detail: str


@dataclass(frozen=True)
class GeoCoupledAudit:
    status: str
    detail: str
    pads: tuple[GeoPadAudit, ...] = ()
    total_contact_kN: float | None = None
    ground_horizontal_kN: float | None = None
    global_sliding_ratio_screen: float | None = None
    q_sls_limit_kPa: float | None = None
    sls_exceedances: tuple[str, ...] = ()
    prerequisites: tuple[str, ...] = ()
    bearing_screens: tuple[BearingScreen, ...] = ()
    sliding_screens: tuple[SlidingScreen, ...] = ()
    # Triagem adicional com H individual obtido das reações reais 3D (ASDimplex).
    inclined_bearing_screens: tuple[BearingScreen, ...] = ()
    pad_sliding_screens: tuple[SlidingScreen, ...] = ()
    pad_shear_kN: tuple[tuple[float,float], ...] = ()
    sliding_torsion_screens: tuple[SlidingTorsionScreen, ...] = ()


def audit_coupled_geo(mesh: Mesh3D | None,
                      result: OpenSees3DResult | None,
                      soil: Any, *, combination: str,
                      kind: str, da1_mode: str,
                      contact_mu: tuple[float,float] | None = None,
                      expected_normal_kN: float | None = None,
                      embedment_m: float | None = None,
                      base_inclination_deg: float = 0.,
                      da1_provenance: Any | None = None) -> GeoCoupledAudit:
    """Reconstrói N, excentricidades 3D e ELS de dois apoios via q*A.

    Os índices das pressões têm de coincidir com a malha emitida pelo solver;
    dados incompletos NÃO são interpolados nem aceites silenciosamente.
    Nenhum rácio de deslizamento constitui verificação EC7 6.5.3, pois
    faltam mobilização, condições de drenagem/NA e efeitos de interação.
    """
    if result is None or not result.executed or mesh is None:
        return GeoCoupledAudit('NÃO CALCULADO', 'MEF 3D não executado: GEO não pode ser inferido.')
    if len(result.mesh_data)!=len(mesh.nodes):
        return GeoCoupledAudit('NÃO CALCULADO','Campo de contacto incompleto; não reconstruir reações GEO.')
    errors=[]
    nodes={(n.x,n.y,n.pad):n for n in mesh.nodes}
    if len(nodes)!=len(mesh.nodes):
        return GeoCoupledAudit('NÃO CALCULADO','Nós duplicados no campo de contacto.')
    mapped={}
    for x,y,q,sett,pad in result.mesh_data:
        vals=(x,y,q,sett)
        if not all(isfinite(float(v)) for v in vals) or int(pad) not in (0,1):
            return GeoCoupledAudit('NÃO CALCULADO','Pressão, deslocamento ou identificação não finitos.')
        key=(x,y,int(pad))
        if key not in nodes or key in mapped or q< -1e-6:
            return GeoCoupledAudit('NÃO CALCULADO','Contacto negativo, nó ausente ou nó duplicado.')
        mapped[key]=max(0.,float(q))
    if len(mapped)!=len(mesh.nodes):
        return GeoCoupledAudit('NÃO CALCULADO','Faltam reações de contacto.')
    audit=[]
    for idx,p in enumerate(mesh.pads):
        pp=[(n,mapped[(n.x,n.y,idx)]) for n in mesh.nodes if n.pad==idx]
        N=sum(n.area*q for n,q in pp)
        if N<=1e-8:
            audit.append(GeoPadAudit(idx,N,0.,0.,None,None,None,None,None,None,None,
                                      'SEM CONTACTO','Não existe resultante de compressão; GEO por avaliar.'))
            errors.append('Sapata '+str(idx)+' sem compressão')
            continue
        xx=sum(n.area*q*n.x for n,q in pp)/N
        yy=sum(n.area*q*n.y for n,q in pp)/N
        a=radians(mesh.azimuth_deg if p.rotation_deg is None else p.rotation_deg)
        # Coordenadas do centrogeométrico na origem local do modelo.
        a0=radians(mesh.azimuth_deg)
        cx=cos(a0)*p.center_x-sin(a0)*p.center_t
        cy=sin(a0)*p.center_x+cos(a0)*p.center_t
        dx,dy=xx-cx,yy-cy
        eB=cos(a)*dx+sin(a)*dy
        eL=-sin(a)*dx+cos(a)*dy
        be=p.B-2*abs(eB);le=p.L-2*abs(eL)
        status=('GEOMETRIA EFETIVA INVÁLIDA' if min(be,le)<=1e-9
                else 'AVALIAR GEO')
        if min(be,le)<=1e-9:errors.append('Sapata '+str(idx)+' com excentricidade fora da área efetiva')
        qmax=max(q for _,q in pp)
        contact=100*sum(n.area for n,q in pp if q>1e-7)/(p.B*p.L)
        audit.append(GeoPadAudit(idx,N,qmax,contact,xx,yy,eB,eL,
                     max(0.,be),max(0.,le),max(0.,be)*max(0.,le),status,
                     'Área eficaz B’L’ obtida da posição da resultante de contacto; '
                     'não é capacidade resistente. EC7 §6.5.2 / Anexo D.'))
    total=sum(p.N_contact_kN for p in audit)
    if expected_normal_kN is not None and isfinite(float(expected_normal_kN)):
        tol=max(.05,.002*abs(expected_normal_kN))
        if abs(total-expected_normal_kN)>tol:
            errors.append('Equilíbrio vertical não confirmado: '+f'R={total:.3f}, E={expected_normal_kN:.3f} kN')
    # ELS: controlo independente do limite de projeto, nunca inferir resistência GEO.
    limit=(float(getattr(soil,'q_sls_limit',0.) or 0.) if getattr(soil,'geotechnical_input_mode','parameters')=='parameters'
           else float(getattr(soil,'sigma_adm_kpa',0.) or 0.) if is_sls_limit(soil) else 0.)
    exceed=[]
    if kind.upper().startswith('ELS') and limit>0:
        exceed=[f'Sapata {i}: qmax={v.q_max_kPa:.2f} kPa > limite ELS {limit:.2f} kPa'
                for i,v in enumerate(audit) if v.q_max_kPa>limit+1e-8]
    prereq=[]
    if getattr(soil,'geotechnical_input_mode','parameters')!='parameters':
        prereq.append('Sem parâmetros geotécnicos de resistência: tensão limite fornecida não verifica GEO completo.')
    if kind.upper()=='ELU' and da1_mode!='explicit_da1':
        prereq.append('DA1-C1/C2 não são ações independentes; ELU genéricas não validam GEO.')
    if kind.upper()=='ELU' and da1_mode=='explicit_da1':
        if da1_provenance is None:
            prereq.append('Sem auditoria documental C1/A1 e C2/A2 da origem das reações.')
        else:
            prereq.append('DA1 '+da1_provenance.status+': '+da1_provenance.details)
            if da1_provenance.status not in ('IDENTIFICADAS — CONFERIR ORIGEM',):
                errors.append('Ações DA1 não demonstradas: '+da1_provenance.status)
    if float(getattr(soil,'water_table_depth',0.)) < 0.:
        prereq.append('Nível freático acima do terreno: efeito hidráulico a rever.')
    # Resistência de atrito do modelo e resistência EC7 NÃO são a mesma coisa.
    H=None;ratio=None
    if result.shear_reactions_kN is not None:
        hx,hy=result.shear_reactions_kN
        if all(isfinite(float(v)) for v in (hx,hy)):
            H=hypot(hx,hy)
            if contact_mu is not None and all(isfinite(float(x)) and 0<=x<=1 for x in contact_mu):
                cap=sum(v.N_contact_kN*mu for v,mu in zip(audit,contact_mu))
                ratio=H/cap if cap>1e-12 else None
                prereq.append('Rácio H/(ΣμN) é diagnóstico do contacto MEF, não EC7 §6.5.3.')
    if result.global_force_error_kN is None or result.global_moment_error_kNm is None:
        prereq.append('Resíduos globais 6D indisponíveis para auditoria.')
    # Um solver convergente com resíduos 6D incompletos/grandes NÃO permite
    # sequer produzir a triagem, que depende das ações equilibradas.
    screen_allowed=True
    if kind.upper()=='ELU':
        ferror=result.global_force_error_kN
        merror=result.global_moment_error_kNm
        if ferror is None or merror is None or len(ferror)!=3 or len(merror)!=3:
            prereq.append('Sem fecho global 6D: triagem GEO desativada.')
            screen_allowed=False
        elif (not all(isfinite(float(v)) for v in (*ferror,*merror)) or
              max(abs(v) for v in ferror)>max(.05,.002*total) or
              max(abs(v) for v in merror)>max(.05,.002*total*max(p.B for p in mesh.pads))):
            errors.append('Resíduo 6D excessivo: triagem GEO desativada.')
    # Dados por sapata: conservar os seis componentes de reação do terreno.
    # Na falta de contactos tangenciais reais, NÃO repartir H global por áreas
    # nem pelos esforços das colunas. Uma força resultante nula pode esconder
    # duas forças de corte opostas (relevantes para rotação/torsão).
    pad_shear=[]
    wrenches=getattr(result,'pad_ground_wrenches',()) or ()
    if wrenches:
        if len(wrenches)!=len(mesh.pads) or set(w.pad_index for w in wrenches)!=set(range(len(mesh.pads))):
            errors.append('Reações horizontais individuais ausentes/duplicadas.')
        else:
            ordered=sorted(wrenches,key=lambda w:w.pad_index)
            try:
                for i,w in enumerate(ordered):
                    fx,fy,fz=(float(v) for v in w.force_kN)
                    if not all(isfinite(float(v)) for v in (*w.force_kN,*w.moment_about_center_kNm)):
                        raise ValueError('Reação individual não finita.')
                    if abs(fz-audit[i].N_contact_kN)>max(.05,.002*total):
                        raise ValueError('Reação vertical individual difere de q×A.')
                    xcenter,ycenter=w.center_xy_m
                    pp=[(n,mapped[(n.x,n.y,i)]) for n in mesh.nodes if n.pad==i]
                    mx=sum(n.area*q*(n.y-ycenter) for n,q in pp)
                    my=-sum(n.area*q*(n.x-xcenter) for n,q in pp)
                    mtol=max(.05,.002*max(total,1.)*max(mesh.pads[i].B,mesh.pads[i].L))
                    if (abs(w.moment_about_center_kNm[0]-mx)>mtol or
                            abs(w.moment_about_center_kNm[1]-my)>mtol):
                        raise ValueError('Momentos de contacto da sapata não coincidem com q×A.')
                    if (abs(float(w.contact_area_m2)-mesh.pads[i].B*mesh.pads[i].L)>
                            1e-7*max(1.,mesh.pads[i].B*mesh.pads[i].L)):
                        raise ValueError('Área da reação individual incompatível com a malha.')
                    pad_shear.append((fx,fy))
                if result.shear_reactions_kN is None or any(
                        abs(sum(v[k] for v in pad_shear)-result.shear_reactions_kN[k])>
                        max(.05,.002*max(total,1.)) for k in range(2)):
                    raise ValueError('Reações horizontais individuais não fecham com ΣH do contacto.')
            except (ValueError,TypeError,IndexError):
                pad_shear=[]
                errors.append('Reações horizontais por sapata não consistentes com o contacto 3D.')
    elif kind.upper()=='ELU':
        prereq.append('H por sapata indisponível; triagem com inclinação não calculada.')
    # Resposta GEO continua TRIAGEM (contacto elástico, não resistência EC7).
    bearing_screens=[]
    sliding_screens=[]
    inclined_screens=[]
    pad_sliding_screens=[]
    torsion_screens=[]
    if not errors and screen_allowed and kind.upper()=='ELU' and combination in ('C1','C2'):
        conds=('drained','undrained') if getattr(soil,'analysis_mode','both')=='both' else (getattr(soil,'analysis_mode','both'),)
        if embedment_m is None:
            prereq.append('Profundidade de fundação não fornecida: triagem GEO indisponível.')
        else:
            for cond in conds:
                for pad in audit:
                    if pad.B_eff_m is None or pad.L_eff_m is None or min(pad.B_eff_m,pad.L_eff_m)<=0:
                        continue
                    bearing_screens.append(bearing_screen(
                        pad.pad_index,pad.B_eff_m,pad.L_eff_m,pad.N_contact_kN,
                        soil,combination,cond,embedment_m,base_inclination_deg))
                sliding_screens.append(sliding_screen(
                    tuple(p.N_contact_kN for p in audit),result.shear_reactions_kN,
                    tuple(p.bearing_area_eff_m2 or 0. for p in audit),
                    soil,combination,cond,embedment_m))
                if len(pad_shear)==len(mesh.pads):
                    if getattr(result,'ground_shear_nodes',()):
                        try:
                            torsion_screens.extend(audit_sliding_torsion(
                                mesh,result,soil,combination=combination,condition=cond,
                                embedment_m=embedment_m))
                        except (ValueError,TypeError,OverflowError,ArithmeticError) as exc:
                            errors.append('Campo H–Mz inconsistente: '+str(exc))
                    else:
                        prereq.append('H–Mz por nó indisponível; triagem de torção não calculada.')
                if len(pad_shear)==len(mesh.pads):
                    for i,pad in enumerate(audit):
                        if min(pad.B_eff_m or 0.,pad.L_eff_m or 0.)<=0:
                            continue
                        hx,hy=pad_shear[i]
                        angle=radians(mesh.azimuth_deg if mesh.pads[i].rotation_deg is None
                                      else mesh.pads[i].rotation_deg)
                        hb=cos(angle)*hx+sin(angle)*hy
                        hl=-sin(angle)*hx+cos(angle)*hy
                        inclined_screens.append(inclined_bearing_screen(
                            i,pad.B_eff_m,pad.L_eff_m,pad.N_contact_kN,hb,hl,
                            soil,combination,cond,embedment_m,base_inclination_deg))
                        pad_sliding_screens.append(sliding_screen(
                            (pad.N_contact_kN,),(hx,hy),
                            (pad.bearing_area_eff_m2 or 0.,),
                            soil,combination,cond,embedment_m,pad_index=i))
            if any(x.status=='NÃO CALCULADO' for x in (*bearing_screens,*sliding_screens,*inclined_screens,*pad_sliding_screens)):
                prereq.append('Triagem GEO incompleta: verificar domínio de aplicação e campos obrigatórios.')
            if any(x.status.startswith('ALERTA') for x in (*bearing_screens,*sliding_screens,*inclined_screens,*pad_sliding_screens,*torsion_screens)):
                prereq.append('ALERTA: triagem GEO desfavorável; investigar antes de dimensionar.')
    if errors:
        # Nunca disponibilizar rácios preliminares se a reconstrução H–Mz
        # identificou campos ou resultantes inconsistentes.
        bearing_screens=[]; sliding_screens=[]; inclined_screens=[]
        pad_sliding_screens=[]; torsion_screens=[]
        status='INCONSISTENTE'
    elif exceed:
        status='LIMITE ELS EXCEDIDO — VERIFICAR'
    else:
        status='VERIFICAR'
    return GeoCoupledAudit(status,'; '.join(errors or exceed) if (errors or exceed)
         else 'Contactos e resultantes extraídos; GEO/STR/ELS não concluídos.',
         tuple(audit),total,H,ratio,limit if limit>0 else None,tuple(exceed),tuple(prereq),tuple(bearing_screens),tuple(sliding_screens),
         tuple(inclined_screens),tuple(pad_sliding_screens),tuple(pad_shear),tuple(torsion_screens))
