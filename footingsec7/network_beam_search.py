"""Discrete beam candidates for pure My flexure/service and concomitant Vz–T.
Does not certify N–My–Mz interaction, toroidal longitudinal reinforcement,
anchorage or D-regions. No changes to geometry or material parameters.
"""
from dataclasses import replace
from math import pi, sqrt, isfinite
from .data import Reinforcement,LONGITUDINAL_BAR_DIAMETERS_MM
from .foundation import concrete_properties
from .calc import _crack_width,durability_assessment
from .network_design_checks import beam_biaxial_shear_torsion_screen
from .calculation_progress import checkpoint


def choose_beam_candidate(elu, qp, els, b_m, h_m, cover_m, geo, mat, *, return_catalogue=False):
    if not elu or not all(len(a)==6 and all(isfinite(x) for x in a) for group in (elu,qp,els) for a in group):
        raise ValueError('Esforços concomitantes incompletos ou inválidos.')
    b,h,c=b_m*1000,h_m*1000,cover_m*1000
    if not all(isfinite(x) and x>0 for x in (b,h,c)) or h<=2*c:raise ValueError('Geometria da viga inválida.')
    cp=concrete_properties(mat);fcd,fyd,lam,eta=(cp[k] for k in ('fcd','fyd','lambda','eta'))
    M=max(abs(a[4]) for a in elu);MQP=max((abs(a[4]) for a in qp),default=0.);MS=max((abs(a[4]) for a in els),default=0.)
    g=replace(geo,B=b_m,L=b_m,h=h_m,c_nom=cover_m);choices=[]
    for ds in (10,12,16):
        # for each arrangement use actual rather than nominal d and c
        for dia in LONGITUDINAL_BAR_DIAMETERS_MM:
            d=h-c-ds-dia/2;z=.9*d
            clear_span=b-2*(c+ds+dia/2)
            if min(d,z,clear_span)<=0 or h-2*(c+ds+dia)<max(20,dia,mat.max_aggregate_mm+5):continue
            maximum=int(1+clear_span/(dia+max(20,dia,mat.max_aggregate_mm+5)))
            for n in range(2,maximum+1):
                checkpoint()
                As=n*pi*dia**2/4;x=As*fyd/(eta*fcd*b*lam)
                if x>(.45 if mat.fck<=50 else .35)*d or As<max(.26*cp['fctm']/mat.fyk,.0013)*b*d or 2*As>.04*b*h:continue
                MRd=As*fyd*(d-lam*x/2)/1e6
                # The existing crack model uses a 1 m strip. Scaling both M and As
                # by actual beam width preserves stress, reinforcement ratio and wk.
                r=Reinforcement('beam',M/b_m,0,0,0,dia,clear_span/(n-1),As/b_m,d,z,x,0.)
                w=_crack_width(MQP/b_m,r,g,mat,True);s=_crack_width(MS/b_m,r,g,mat,False)
                cover_ratio=durability_assessment(g,mat,dia)['utilization']
                uflex=max(M/MRd,w['wk_mm']/mat.crack_width_limit_mm,s['sigma_s_MPa']/(mat.steel_stress_limit_ratio*mat.fyk),s['sigma_c_MPa']/(mat.concrete_stress_limit_ratio*mat.fck),cover_ratio)
                # Shear/torque geometry depends on the bar arrangement, not the case.
                # Use all actual concomitant ends (never sum independent maxima).
                try:
                    limits=[beam_biaxial_shear_torsion_screen(a,b,h,d,c,ds,dia,mat) for a in elu]
                except ValueError:
                    if any(abs(a[3])+abs(a[1])>1e-8 for a in elu):continue
                    # No valid torsional section: keep pure shear candidate only.
                    from .beam_design import _shear_design
                    sh=_shear_design(max(abs(a[2]) for a in elu),mat,b,d,As)
                    limits=[dict(interaction=sh.ved_kN/sh.vrdmax_kN,Asw_s_required_mm2_mm=max(sh.asw_per_s_required_mm2_mm,sh.asw_per_s_min_mm2_mm),Asl_torsion_required_mm2=0.)]
                demand=max(v.get('Asw_s_required_closed_loop_mm2_mm',v['Asw_s_required_mm2_mm']) for v in limits)
                inter=max(v.get('interaction_biaxial_screen',v['interaction']) for v in limits)
                extra=max(v['Asl_torsion_required_mm2'] for v in limits)
                spacing_max=min(200.,.75*d,2*(b+h)/8 if extra>1e-8 else 600.,min(b,h) if extra>1e-8 else 600.)
                for spacing in (100,125,150,175,200):
                    if spacing>spacing_max:continue
                    transverse=2*pi*ds**2/(4*spacing)
                    util=max(uflex,inter,demand/transverse)
                    weight=2*As+transverse*2*(b+h) # relative steel volume; torsion longitudinal not included
                    key=(util>1+1e-9,util if util>1+1e-9 else 0.,weight,dia,-spacing)
                    # Required steel for the actual candidate depth (pure My, EC2 rectangular block).
                    # No value when the singly reinforced ductility domain is exceeded.
                    disc=d*d-2*M*1e6/(eta*fcd*b)
                    x_req=(d-sqrt(disc))/lam if disc>=0 else None
                    As_req=(max(eta*fcd*b*lam*x_req/fyd,max(.26*cp['fctm']/mat.fyk,.0013)*b*d)
                            if x_req is not None and x_req<=(.45 if mat.fck<=50 else .35)*d else None)
                    record=dict(As_required=As_req,bars=f'{n}Ø{dia} por face',beam_bar_diameter_mm=dia,beam_stirrup_diameter_mm=ds,
                         d_mm=d,As_provided=As,MRd_kNm=MRd,wk_mm=w['wk_mm'] if qp else None,wk_limit_mm=mat.crack_width_limit_mm,
                         sigma_s_MPa=s['sigma_s_MPa'] if els else None,sigma_c_MPa=s['sigma_c_MPa'] if els else None,
                         stirrups=f'2Ø{ds}//{spacing} mm (fechados)',beam_stirrup_spacing_mm=spacing,
                         screen_utilization=util,combined_VT_ratio=inter,combined_biaxial_VT_screen=inter,Asw_s_required_mm2_mm=demand,Asw_s_provided_mm2_mm=transverse,
                         Asl_torsion_additional_required_mm2=extra,service_complete=bool(qp and els),
                         reason='Candidato My/ELS e triagem Vy–Vz–T; armadura longitudinal adicional de torção, interação N–My–Mz, ancoragens, regiões D e deformações por verificar.' if util<=1+1e-9 else 'Nenhuma satisfação integral do candidato no catálogo; verificar as utilizações parciais.')
                    choices.append((key,record))
    if return_catalogue:
        # Only candidates satisfying the original preliminary screens. No
        # change to the original selection or numerical solver.
        return [r for key,r in sorted(choices,key=lambda a:a[0]) if not key[0]]
    return min(choices,key=lambda a:a[0])[1] if choices else None
