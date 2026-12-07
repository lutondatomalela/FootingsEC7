"""Patch test elástico independente — membrana ShellMITC4 + nervura inferior.

Não há solo, contacto, fissuração, flexão da placa, restrições EC2 nem regiões D.
Condições de contorno: z e rotações fixos; tracção axial uniforme na borda,
com esforço adicional aplicado ao ponto da nervura. Permite verificar Nxx,
força axial da nervura, compatibilidade de deslocamento e excentricidade,
sem inferir que o modelo completo está validado para dimensionamento.
"""
from __future__ import annotations
from math import isfinite
from .foundation_network import NetworkError, NetworkPad
from .network_composite_reference import elastic_composite_section
from .network_opensees3d import _Node
from .network_plate_sections import recover_shell_elements,integrate_plate_cut


def axial_composite_patch(*, length_m=1., width_m=1., slab_h_m=.55,
                          rib_b_m=.35, total_h_m=.8, Ecm_MPa=30000.,
                          poisson=.2, axial_strain=1e-5):
    """Resolve a malha 2x2; compara resultantes NUMÉRICAS com EA ε analítico."""
    s=elastic_composite_section(slab_width_m=width_m,slab_h_m=slab_h_m,
         rib_width_m=rib_b_m,total_h_m=total_h_m,Ecm_MPa=Ecm_MPa)
    L=float(length_m);nu=float(poisson);eps=float(axial_strain)
    if not all(isfinite(v) for v in (L,nu,eps)) or L<=0 or not -0.49<nu<0.49 or eps<=0:
        raise NetworkError('Patch axial: vão, coeficiente Poisson ou extensão inválidos.')
    from .opensees_runtime import load_opensees
    ops=load_opensees()
    E=s['E_kN_m2'];G=E/(2*(1+nu));h=s['slab_h_m'];b=s['rib_width_m'];d=s['rib_extra_h_m'];w=s['slab_width_m']
    if not (h>0 and d>0):raise NetworkError('Patch axial: espessura adicional inválida.')
    nodes={};quads=[];next_id=0
    try:
        ops.wipe();ops.model('basic','-ndm',3,'-ndf',6)
        for j,y in enumerate((-w/2,0.,w/2)):
            for i,x in enumerate((0.,L/2,L)):
                next_id+=1
                tag=next_id;nodes[(i,j)]=tag
                ops.node(tag,x,y,0.)
                # Extremos x=0 fixos em ux; um único uy fixa translação y.
                # z e rotações nulos apenas para isolar o ensaio MEMBRANAR.
                ops.fix(tag,1 if i==0 else 0,
                        1 if (i==0 and j==0) else 0,1,1,1,1)
        ops.section('ElasticMembranePlateSection',1,E,nu,h,0.)
        for j in range(2):
            for i in range(2):
                a,bb,c,dd=(nodes[(i,j)],nodes[(i+1,j)],nodes[(i+1,j+1)],nodes[(i,j+1)])
                tag=400000+2*j+i
                ops.element('ShellMITC4',tag,a,bb,c,dd,1)
                quads.append((0,a,bb,c,dd))
        off=-s['total_h_m']/2
        ops.geomTransf('Linear',1,0.,0.,1.,'-jntOffset',0.,0.,off,0.,0.,off)
        area=b*d
        for i in range(2):
            ops.element('elasticBeamColumn',200+i,nodes[(i,1)],nodes[(i+1,1)],
                        area,E,G,.001,.0001,.0001,1)
        shell_fx=E*eps*w*h
        rib_fx=E*eps*area
        ops.timeSeries('Linear',1);ops.pattern('Plain',1,1)
        for j,weight in enumerate((.25,.5,.25)):
            ops.load(nodes[(2,j)],shell_fx*weight+(rib_fx if j==1 else 0.),
                     0.,0.,0.,0.,0.)
        ops.system('BandGeneral');ops.numberer('RCM');ops.constraints('Transformation')
        ops.algorithm('Linear');ops.integrator('LoadControl',1.)
        ops.analysis('Static')
        if ops.analyze(1)!=0:
            raise NetworkError('Patch axial: OpenSeesPy não convergiu.')
        disp=[float(ops.nodeDisp(nodes[(2,j)],1)) for j in range(3)]
        mapped=[_Node(tag,float(i)*L/2.,(-w/2,0.,w/2)[j],0.,0)
                for (i,j),tag in nodes.items()]
        pad=NetworkPad('REFERENCE',L/2.,0.,L,w,15000,h=h)
        shell=recover_shell_elements(ops,[pad],mapped,quads)
        cut=integrate_plate_cut(shell,'REFERENCE',section_id='patch-v184',
             x=L/2,y=0.,nx=1.,ny=0.,offset_m=0.,source='patch',strip_width_m=w)
        if cut['status']!='TRIAGEM' or cut['strip_coverage_status']!='FAIXA_GEOMETRICAMENTE_COMPLETA':
            raise NetworkError('Patch axial: faixa incompleta.')
        rib_local=ops.eleResponse(200,'localForce')
        # Na secção à direita do primeiro elemento N=+end_B.
        if not rib_local or len(rib_local)!=12:
            raise NetworkError('Patch axial: nervura sem esforços.')
        rib_n=float(rib_local[6]);total=cut['Nnn_kN']+rib_n
        ref=E*eps*s['total_A_m2']
        errors=dict(plate_force_relative=abs(cut['Nnn_kN']-shell_fx)/shell_fx,
                    rib_force_relative=abs(rib_n-rib_fx)/rib_fx,
                    total_force_relative=abs(total-ref)/ref,
                    ux_relative=max(abs(v-eps*L) for v in disp)/(eps*L))
        if any(v>1.e-7 for v in errors.values()):
            raise NetworkError('Patch axial: rigidez/forças não conformes à referência analítica.')
        return dict(status='PATCH AXIAL ELÁSTICO CONFORME — NÃO EC2/GEO',
            reference_type='Placa ShellMITC4 + nervura incremental elasticBeamColumn, sem solo',
            imposed_strain=eps,span_m=L,section=s,
            expected=dict(plate_N_kN=shell_fx,rib_N_kN=rib_fx,total_N_kN=ref,
                          end_ux_m=eps*L),
            measured=dict(plate_cut_N_kN=cut['Nnn_kN'],
                          rib_internal_N_kN=rib_n,total_N_kN=total,
                          end_ux_m=disp,shell_cut_width_m=cut['width_intersected_m']),
            errors=errors,
            limitation='Patch UNICAMENTE MEMBRANAR: M/V/T, solo, regiões D, armaduras e EC2/EC7 por qualificar.')
    finally:
        ops.wipe()
