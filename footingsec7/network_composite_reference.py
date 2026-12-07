"""Referência ELÁSTICA independente para uma faixa placa + nervura inferior.

A faixa é apenas uma secção rectangular idealizada com compatibilidade de
extensões axial/flexão de Euler-Bernoulli. NÃO é uma largura efectiva EC2,
não inclui redistribuição transversal da ShellMITC4, cisalhamento, torção,
fendilhação, região D ou verificação GEO. A referência é de verificação
numérica; N/M reais da casca/nervura não são compostos automaticamente.
"""
from __future__ import annotations

from math import isfinite
from .foundation_network import NetworkError


def elastic_composite_section(*, slab_width_m: float, slab_h_m: float,
                               rib_width_m: float, total_h_m: float,
                               Ecm_MPa: float) -> dict:
    """Secção de referência com origem no plano médio da placa (z=0).

    Placa: retângulo [-h/2,+h/2] com largura ``slab_width_m``.
    Nervura INCREMENTAL: retângulo [-h/2-d,-h/2] com largura ``rib_width_m``.
    A composição respeita as áreas distintas e a excentricidade real.
    """
    vals=(slab_width_m,slab_h_m,rib_width_m,total_h_m,Ecm_MPa)
    try: w,h,b,H,E=(float(v) for v in vals)
    except (TypeError,ValueError) as exc:
        raise NetworkError('Referência composta: geometria ou módulo E inválido.') from exc
    if not all(isfinite(v) and v>0 for v in (w,h,b,H,E)) or w+1e-12<b or H<=h+1e-9:
        raise NetworkError('Referência composta: espessura total deve exceder placa, largura de faixa >= b e dimensões positivas.')
    d=H-h
    a0=w*h; ar=b*d; z0=0.;zr=-H/2.
    i0=w*h**3/12.; ir=b*d**3/12.
    a=a0+ar
    s=ar*zr
    zbar=s/a
    i_mid=i0+ir+ar*zr**2
    i_na=i_mid-s*s/a
    if i_na<=0 or not isfinite(i_na):raise NetworkError('Referência composta: inércia degenerada.')
    return dict(slab_width_m=w,slab_h_m=h,rib_width_m=b,total_h_m=H,
        rib_extra_h_m=d,Ecm_MPa=E,E_kN_m2=E*1000.,
        plate_A_m2=a0,rib_extra_A_m2=ar,total_A_m2=a,
        rib_centroid_z_m=zr,neutral_axis_z_m=zbar,
        plate_I_about_own_centroid_m4=i0,rib_extra_I_about_own_centroid_m4=ir,
        first_moment_about_shell_m3=s,I_about_shell_midplane_m4=i_mid,
        I_about_neutral_axis_m4=i_na,
        E_I_kNm2=E*1000.*i_na,
        note=('Secção de referência Euler-Bernoulli linear com faixa GEOMÉTRICA explicitada; '
              'não atribuir largura efectiva EC2; não compor resultantes FEM nem dimensionar armaduras.'))


def reference_generalized_strains(section: dict, *, N_kN: float, M_about_shell_kNm: float) -> dict:
    """Inverte matriz elástica EA/ES/EI; momento M=∫z σ dA (convenção declarada).

    eps(z) = eps_shell + kappa*z; sigma=E*eps. N = ∫sigma dA,
    M_shell=∫z*sigma dA. No referencial da casca (z=0), não equivale ao
    sinal de ``localForce`` de elementos OpenSees sem corte orientado.
    """
    try:n,m=float(N_kN),float(M_about_shell_kNm)
    except (TypeError,ValueError) as exc:
        raise NetworkError('Referência composta: N/M inválidos.') from exc
    if not all(isfinite(v) for v in (n,m)):
        raise NetworkError('Referência composta: N/M não finitos.')
    E=section['E_kN_m2'];A=section['total_A_m2'];z=section['neutral_axis_z_m']
    i=section['I_about_neutral_axis_m4']
    kappa=(m-z*n)/(E*i)
    eps=n/(E*A)-kappa*z
    a0=section['plate_A_m2']; ar=section['rib_extra_A_m2']
    zr=section['rib_centroid_z_m']
    i0=section['plate_I_about_own_centroid_m4'];ir=section['rib_extra_I_about_own_centroid_m4']
    np=E*a0*eps;nr=E*ar*(eps+kappa*zr)
    mp=E*i0*kappa
    mr=E*(ir*kappa+ar*zr*(eps+kappa*zr))
    if abs(np+nr-n)>1e-8*max(1.,abs(n)) or abs(mp+mr-m)>1e-8*max(1.,abs(m)):
        raise NetworkError('Referência composta: esforços não conservados.')
    h=section['slab_h_m'];H=section['total_h_m']
    return dict(N_input_kN=n,M_shell_input_kNm=m,
        epsilon_at_shell=eps,curvature_1_m=kappa,
        plate_N_kN=np,rib_extra_N_kN=nr,
        plate_M_shell_kNm=mp,rib_extra_M_shell_kNm=mr,
        plate_top_strain=eps+kappa*h/2.,
        rib_bottom_strain=eps-kappa*(H-h/2.),
        N_closure_kN=np+nr-n,M_closure_kNm=mp+mr-m,
        qualification='APENAS SOLUÇÃO ELÁSTICA DE REFERÊNCIA, SEM RESULTADOS RESISTENTES EC2')


def reference_cantilever_tip_deflection(*, section: dict, span_m: float,
                                        tip_force_kN: float) -> float:
    """Flecha Euler-Bernoulli exacta em módulo |P| L³/(3 E I_NA)."""
    try:L,p=float(span_m),float(tip_force_kN)
    except (TypeError,ValueError) as exc:
        raise NetworkError('Referência de consola: L/P inválido.') from exc
    if not isfinite(L) or L<=0 or not isfinite(p):
        raise NetworkError('Referência de consola: L/P inválido.')
    return abs(p)*L**3/(3.*section['E_I_kNm2'])


def audit_rib_elastic_geometry(rib: dict, *, requested_widths=(1.,2.)) -> dict:
    """Propriedades de referência para faixas b/2b; não compõe esforços FEM.

    Indicador de discretização: mede Lmax/h e número de segmentos. Não há
    limite numérico de aceitação automático: exige estudo de convergência.
    """
    n=len(rib.get('segments') or [])
    if n<1:raise NetworkError('Nervura sem segmentos para auditoria composta.')
    span=float(rib.get('span_m') or 0.)
    parts=[float(seg['s_end_m'])-float(seg['s_start_m']) for seg in rib['segments']]
    if any(not isfinite(v) or v<=0 for v in parts) or span<=0 or abs(sum(parts)-span)>1e-6:
        raise NetworkError('Nervura sem discretização longitudinal coerente.')
    widths={}
    for multiplier in requested_widths:
        name=f'{float(multiplier):g}b'
        widths[name]=elastic_composite_section(
            slab_width_m=float(multiplier)*rib['beam_b_m'],
            slab_h_m=rib['slab_h_m'],rib_width_m=rib['beam_b_m'],
            total_h_m=rib['beam_total_h_m'],Ecm_MPa=rib['Ecm_MPa'])
    return dict(section_by_geometric_strip=widths,segments=n,
        max_segment_length_m=max(parts),max_segment_length_over_total_h=max(parts)/float(rib['beam_total_h_m']),
        status='REFERÊNCIA ELÁSTICA / CONVERGÊNCIA LONGITUDINAL POR DEMONSTRAR',
        design_eligible=False,
        warning=('b e 2b NÃO são larguras efectivas EC2; resultados de secção homogénea '
                 'não constituem soma das resultantes ShellMITC4 e da nervura. '
                 'Estudo longitudinal e transversal de malha e regiões D pendentes.'))
