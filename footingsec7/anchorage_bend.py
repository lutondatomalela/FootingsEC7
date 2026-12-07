"""Conservative geometry/resistance diagnostic for a 90° upward bar end.

EC2 8.3(2),(3), 8.4.3/4, 9.8.2.2. No alpha reductions; apply the
concrete-inside-bend condition (8.1) even if an exemption might be possible.
Full estimated tensile force at beginning of bend; eta1=0.7 on entire path.
Does not design the three-dimensional cage or verify actual distribution of
bar force, clashes, splitting steel, available mandril or workmanship.
"""
from math import ceil, pi, isfinite
from dataclasses import replace
from .foundation import concrete_properties

REF='NP EN 1992-1-1:2010 §8.3 (8.1), Quadro 8.1N; §§8.4.3–8.4.4, 9.8.2.2'


def screen_bend_90(geo,mat,*,phi,spacing,d_mm,other_phi,checks,setback_mm=0.):
    """One common bend/tail per side, checked at all sampled stations.

    All geometric inputs in mm except geo (m). No relief from the anchorage
    length with shape factors; lower-bound clear space, reserve both upper
    layers and clear gap. 5phi straight tail is an internal detailing rule.
    """
    h=geo.h*1000;c=geo.c_nom*1000
    if not isfinite(setback_mm) or setback_mm<0:raise ValueError('Recuo de dobra inválido.')
    if not all(isfinite(x) and x>0 for x in (h,phi,spacing,d_mm,other_phi)) or not isfinite(c) or c<0 or d_mm>=h:
        raise ValueError('Geometria de dobra inválida.')
    if not checks:return dict(status='POR VERIFICAR',reason='Sem secções elegíveis.',reference=REF)
    if any(not all(isfinite(float(r[k])) for k in ('sigma_sd_MPa','x_m')) or r['sigma_sd_MPa']<0 or r['x_m']<=0 for r in checks):
        raise ValueError('Ações de amarração inválidas.')
    cp=concrete_properties(mat);fcd=concrete_properties(replace(mat,fck=min(mat.fck,55.)))['fcd']
    sigma=max(float(r['sigma_sd_MPa']) for r in checks)
    fbt=sigma*pi*phi**2/4 # N per bar; no decay credited along straight length.
    ab=min(spacing/2,c+phi/2)
    mandrel_steel=(4 if phi<=16 else 7)*phi
    mandrel_concrete=fbt*(1/ab+1/(2*phi))/fcd
    mandrel=5*ceil(max(mandrel_steel,mandrel_concrete)/5.)
    radius=(mandrel+phi)/2
    x_tangent=c+phi/2+radius+setback_mm
    z_bottom=h-d_mm
    z_end_curve=z_bottom+radius
    clear=max(20.,mat.max_aggregate_mm+5,phi,other_phi)
    z_end_max=h-c-phi-other_phi-clear
    available_tail=max(0.,z_end_max-z_end_curve)
    arc=pi*radius/2
    fbd=2.25*.7*(1 if phi<=32 else (132-phi)/100)*cp['fctd']
    if min(fbd,fcd,cp['fyd'])<=0:raise ValueError('Materiais inválidos.')
    required_tail=5*phi
    valid=True;max_util=0.;gov=None
    for r in checks:
        if r['sigma_sd_MPa']<=1e-9:continue
        x=r['x_m']*1000;straight=x-x_tangent
        lbrqd=phi*r['sigma_sd_MPa']/(4*fbd)
        lbd=max(lbrqd,.3*lbrqd,10*phi,100.)
        tail=max(0.,lbd-straight-arc)
        required_tail=max(required_tail,tail)
        avail=max(0.,straight)+arc+available_tail
        util=lbd/max(avail,1e-12)
        if util>=max_util:max_util=util;gov=dict(x_m=r['x_m'],required_length_mm=lbd,available_path_mm=avail)
        if straight<-1e-9:valid=False
    # A finite straight end plus bend must fit inside the proposed cage; do
    # not treat a cut inside the bend as an automatically anchored bar.
    fits=(valid and z_bottom>=c+phi/2-1e-8 and spacing-phi>=clear-1e-8 and
          required_tail<=available_tail+1e-8 and sigma<=cp['fyd']+1e-8 and max_util<=1+1e-9)
    return dict(status='ALTERNATIVA GEOMÉTRICA — PORMENOR POR VERIFICAR' if fits else 'ALTERNATIVA INSUFICIENTE',
        setback_mm=setback_mm,mandrel_mm=mandrel,mandrel_steel_min_mm=mandrel_steel,mandrel_concrete_min_mm=mandrel_concrete,
        axis_radius_mm=radius,axis_arc_mm=arc,Fbt_per_bar_kN=fbt/1000,ab_mm=ab,fbd_MPa=fbd,
        required_tail_mm=required_tail,available_tail_mm=available_tail,tangent_distance_from_edge_mm=x_tangent,
        required_length_mm=gov['required_length_mm'] if gov else 0.,available_path_mm=gov['available_path_mm'] if gov else None,
        path_ratio=max_util,governing_station_m=gov['x_m'] if gov else None,geometry_screen_satisfied=fits,
        reason='Uma dobra a 90° por extremidade; eta1=0,7; α=1; mandril (8.1) com força integral estimada. Reserva de duas camadas superiores e folga; não verifica conflitos, distribuição efetiva da força, fendilhamento transversal ou disponibilidade de mandril. Não substitui a amarração reta por aprovada.',reference=REF)
