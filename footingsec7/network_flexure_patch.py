"""Patch independente de FLEXÃO da placa + nervura incremental (v1.85).

Ensaio ELÁSTICO de curvatura imposta numa faixa de ShellMITC4 coplanar,
com nervura inferior ``elasticBeamColumn`` com ``-jntOffset``. Comparam-se
N e M na MESMA secção x=L/2 com a referência integral de secção homogénea.
Não é um ensaio de fundação Winkler nem uma regra de combinação EC2.

Premissas deliberadas: nu=0 (isola flexão longitudinal e elimina a flexão
anticlástica), faixa rectangular sem contactos/aberturas, deflexão vertical
e rotação prescritas na malha para produzir curvatura constante. Os DOF
axiais permanecem livres (excepto x=0), impondo N_total ~ 0. NÃO são
impostas as reacções ou os esforços da secção: são lidos do OpenSees.
"""
from __future__ import annotations

from math import isfinite

from .foundation_network import NetworkError, NetworkPad
from .network_composite_reference import elastic_composite_section
from .network_opensees3d import _Node
from .network_plate_sections import integrate_plate_cut, recover_shell_elements


def bending_composite_patch(*, length_m=2., width_m=1., slab_h_m=.55,
                            rib_b_m=.35, total_h_m=.8, Ecm_MPa=30000.,
                            curvature_1_m=1e-4, nx=8, ny=2):
    """Recupera N/M de um patch composto e compara com EI_neutro * curvatura.

    A comparação usa a extremidade B do elemento de nervura imediatamente
    à esquerda do corte; nela ``localForce[6]`` é N interno (negativo em
    compressão). O momento interno ``localForce[10]`` é My nessa secção.
    O transporte para o plano da casca é ``M_rib,0 = My + z_r*N_rib`` para
    eixo x longitudinal e z negativo. Não confundir com momentos globais de
    extremidade que aparecem com sinais opostos nos nós A e B.
    """
    section=elastic_composite_section(slab_width_m=width_m,slab_h_m=slab_h_m,
        rib_width_m=rib_b_m,total_h_m=total_h_m,Ecm_MPa=Ecm_MPa)
    try:
        L=float(length_m);kappa=float(curvature_1_m)
        n_x=int(nx);n_y=int(ny)
    except (ValueError,TypeError,OverflowError) as exc:
        raise NetworkError('Patch de flexão: malha, comprimento ou curvatura inválida.') from exc
    if not (isfinite(L) and L>0 and isfinite(kappa) and kappa>0
            and n_x>=2 and n_y>=2 and n_x<=64 and n_y<=16
            and n_x%2==0 and nx==n_x and ny==n_y):
        raise NetworkError('Patch de flexão: comprimento/curvatura positivos; nx par 2–64; ny 2–16.')
    if n_y%2:
        raise NetworkError('Patch de flexão: malha transversal par para haver eixo de nervura.')
    from .opensees_runtime import load_opensees
    ops=load_opensees()
    E=section['E_kN_m2'];h=section['slab_h_m'];w=section['slab_width_m']
    b=section['rib_width_m'];d=section['rib_extra_h_m'];H=section['total_h_m']
    offset=-H/2.;nodes={};mapped=[];quads=[]
    try:
        ops.wipe()
        ops.model('basic','-ndm',3,'-ndf',6)
        for j in range(n_y+1):
            for i in range(n_x+1):
                tag=1+j*(n_x+1)+i
                x=L*i/n_x;y=-w/2+w*j/n_y
                ops.node(tag,x,y,0.)
                nodes[(i,j)]=tag
                mapped.append(_Node(tag,x,y,0.,0))
                # Ux is free except at the left boundary; the imposed curvature
                # therefore generates an axial membrane strain consistent with
                # the neutral axis, rather than an artificial axial restraint.
                ops.fix(tag,1 if i==0 else 0,1,0,1,0,1)
        ops.section('ElasticMembranePlateSection',1,E,0.,h,0.)
        for j in range(n_y):
            for i in range(n_x):
                a,bb,c,dd=(nodes[(i,j)],nodes[(i+1,j)],
                            nodes[(i+1,j+1)],nodes[(i,j+1)])
                eid=400000+len(quads)
                ops.element('ShellMITC4',eid,a,bb,c,dd,1)
                quads.append((0,a,bb,c,dd))
        ops.geomTransf('Linear',1,0.,0.,1.,'-jntOffset',0.,0.,offset,0.,0.,offset)
        area=b*d;iy=b*d**3/12.;iz=d*b**3/12.
        for i in range(n_x):
            ops.element('elasticBeamColumn',200+i,nodes[(i,n_y//2)],
                nodes[(i+1,n_y//2)],area,E,E/2.,max(iy,iz)*2.,iy,iz,1)
        ops.timeSeries('Linear',1)
        ops.pattern('Plain',1,1)
        for (i,j),tag in nodes.items():
            x=L*i/n_x
            # Shell Kirchhoff field: theta_y=kappa*x, w=-kappa*x²/2.
            # The shell's mid-plane axial Ux is solved, not prescribed.
            ops.sp(tag,3,-kappa*x*x/2.)
            ops.sp(tag,5,kappa*x)
        ops.system('BandGeneral')
        ops.numberer('RCM')
        ops.constraints('Transformation')
        ops.algorithm('Linear')
        ops.integrator('LoadControl',1.)
        ops.analysis('Static')
        if ops.analyze(1)!=0:
            raise NetworkError('Patch de flexão: solução OpenSeesPy não convergiu.')
        pad=NetworkPad('PATCH',L/2.,0.,L,w,15000.,h=h)
        elems=recover_shell_elements(ops,[pad],mapped,quads)
        cut=integrate_plate_cut(elems,'PATCH',section_id='FLEXURE_PATCH_L2',
            x=L/2.,y=0.,nx=1.,ny=0.,source='patch',offset_m=0.,strip_width_m=w)
        if cut['status']!='TRIAGEM' or cut['strip_coverage_status']!='FAIXA_GEOMETRICAMENTE_COMPLETA':
            raise NetworkError('Patch de flexão: corte não representa a faixa completa.')
        # At x=L/2, element to its LEFT; its right end is the selected section.
        response=ops.eleResponse(200+n_x//2-1,'localForce')
        if response is None or len(response)!=12:
            raise NetworkError('Patch de flexão: esforços de nervura indisponíveis.')
        if any(not isfinite(float(v)) for v in response):
            raise NetworkError('Patch de flexão: esforços não finitos.')
        Nplate=cut['Nnn_kN'];Mplate=cut['Mnn_kNm']
        Nrib=float(response[6]);Myrib=float(response[10])
        Mrib_mid=Myrib+offset*Nrib
        Ncomposed=Nplate+Nrib
        Mcomposed=Mplate+Mrib_mid
        Np_ref=E*section['plate_A_m2']*(-section['neutral_axis_z_m'])*kappa
        Nr_ref=E*section['rib_extra_A_m2']*(section['rib_centroid_z_m']-section['neutral_axis_z_m'])*kappa
        Mp_ref=E*section['plate_I_about_own_centroid_m4']*kappa
        Mr_ref=E*(section['rib_extra_I_about_own_centroid_m4'] +
                   section['rib_extra_A_m2']*section['rib_centroid_z_m']*
                   (section['rib_centroid_z_m']-section['neutral_axis_z_m']))*kappa
        M_ref=section['E_I_kNm2']*kappa
        if abs(Np_ref+Nr_ref)>1e-8*max(1.,abs(Np_ref)):
            raise NetworkError('Patch de flexão: referência axial inconsistente.')
        if abs(Mp_ref+Mr_ref-M_ref)>1e-8*max(1.,abs(M_ref)):
            raise NetworkError('Patch de flexão: referência flectora inconsistente.')
        expected=dict(plate_N_kN=Np_ref,rib_N_kN=Nr_ref,total_N_kN=0.,
            plate_M_kNm=Mp_ref,rib_M_about_shell_kNm=Mr_ref,
            total_M_about_shell_kNm=M_ref)
        measured=dict(plate_N_kN=Nplate,rib_N_kN=Nrib,
            total_N_kN=Ncomposed,plate_M_kNm=Mplate,
            rib_M_at_centroid_kNm=Myrib, rib_axial_offset_M_kNm=offset*Nrib,
            wrong_M_if_offset_ignored_kNm=Mplate+Myrib,
            rib_M_about_shell_kNm=Mrib_mid,total_M_about_shell_kNm=Mcomposed)
        # Control both signed projections and the zero-force closure. Do not
        # compare 'zero' to a large relative denominator, which is misleading.
        errors={
            'plate_N_relative':abs(Nplate-Np_ref)/max(abs(Np_ref),1.),
            'rib_N_relative':abs(Nrib-Nr_ref)/max(abs(Nr_ref),1.),
            'total_N_over_plate_ref':abs(Ncomposed)/max(abs(Np_ref),1.),
            'plate_M_relative':abs(Mplate-Mp_ref)/max(abs(Mp_ref),1.),
            'rib_M_about_shell_relative':abs(Mrib_mid-Mr_ref)/max(abs(Mr_ref),1.),
            'total_M_relative':abs(Mcomposed-M_ref)/max(abs(M_ref),1.),
        }
        # A patch reference is considered conforming only against deliberately
        # narrow numerical tolerances, NOT engineering acceptance thresholds.
        max_error=max(errors.values())
        if max_error>0.01:
            raise NetworkError(f'Patch de flexão: referência não conforme (erro {max_error:.4%}).')
        return dict(status='PATCH DE FLEXÃO ELÁSTICO CONFORME — NÃO EC2/GEO',
            method='Curvatura imposta, flexão longitudinal, Poisson=0; sem solo nem cargas externas',
            imposed_curvature_1_m=kappa,nx=n_x,ny=n_y,span_m=L,
            section=section,expected=expected,measured=measured,errors=errors,
            shell_cut_status=cut['strip_coverage_status'],
            offset_omission_relative_error=abs(Mplate+Myrib-M_ref)/abs(M_ref),
            design_eligible=False,
            qualification=('Benchmark controlado: valida sinais, N/M e transporte por excentricidade ' 
                'para uma faixa homogénea. Não qualifica largura EC2, contacto, ' 
                'momentos locais do modelo real ou regiões D.'))
    finally:
        ops.wipe()
