"""Independent displacement-controlled axial and pure-bending elastic patch (nu=0).
Shell strip occupies first half. Compare overlapping full-span beam with
partitioned beam on second half and a full-shell reference. Rigid section
kinematics are imposed for this patch only, not a network coupling prescription.
"""
from .opensees_runtime import load_opensees
from .foundation_network import NetworkError


def axial_overlap_patch(*, length=2., width=.4, height=.5, E_MPa=32000., strain=1e-5, divisions=2, mode_load="axial"):
    from math import isfinite
    if not all(isfinite(v) and v>0 for v in (length,width,height,E_MPa,strain)) or type(divisions) is not int or divisions<2 or divisions%2:
        raise NetworkError('Patch: parâmetros inválidos.')
    if mode_load not in ("axial","bending"):raise NetworkError("Patch: modo inválido.")
    E=E_MPa*1000; G=E/2; A=width*height; Iy=width*height**3/12; Iz=height*width**3/12
    ops=load_opensees(); result={}
    for mode in ('full_shell','overlap','partition'):
        try:
            ops.wipe();ops.model('basic','-ndm',3,'-ndf',6)
            # Prescribed affine displacement at all physical nodes. Add a
            # disconnected dummy spring with one free DOF for solver stability.
            n=divisions; dx=length/n; tags={}; used=set()
            def node(i,j):
                k=(i,j)
                if k not in tags:
                    tag=1+3*i+j;tags[k]=tag;used.add(tag)
                    ops.node(tag,i*dx,(j-1)*width/2,0.)
                    ops.fix(tag,0 if i and mode_load=="axial" else 1,1,0 if i and mode_load=="bending" else 1,1,0 if i and mode_load=="bending" else 1,1)
                return tags[k]
            ops.section('ElasticMembranePlateSection',1,E,0.,height,0.)
            for i in range(n if mode=='full_shell' else n//2):
                for j in range(2):
                    ops.element('ShellMITC4',100+2*i+j,node(i,j),node(i+1,j),node(i+1,j+1),node(i,j+1),1)
            if mode!='full_shell':
                ops.geomTransf('Linear',1,0.,0.,1.)
                # same interpolation under affine kinematics, independent mesh
                start=0 if mode=='overlap' else n//2
                ops.element('elasticBeamColumn',500,node(start,1),node(n,1),A,E,G,.001,Iy,Iz,1)
            ops.node(90001,0,0,0);ops.node(90002,0,0,0);ops.fix(90001,1,1,1,1,1,1);ops.fix(90002,0,1,1,1,1,1)
            ops.uniaxialMaterial('Elastic',90001,1.);ops.element('zeroLength',90001,90001,90002,'-mat',90001,'-dir',1)
            ops.timeSeries('Linear',1);ops.pattern('Plain',1,1)
            for (i,j),tag in tags.items():
                if i:
                    x=i*dx
                    if mode_load=="axial":ops.sp(tag,1,strain*x)
                    else:
                        ops.sp(tag,3,-strain*x*x/2)
                        ops.sp(tag,5,strain*x)
            ops.constraints('Transformation');ops.numberer('RCM');ops.system('BandGeneral');ops.algorithm('Linear');ops.integrator('LoadControl',1.);ops.analysis('Static')
            if ops.analyze(1)!=0:raise NetworkError('Patch: falha OpenSees.')
            ops.reactions();work=sum(ops.nodeReaction(t,k)*ops.nodeDisp(t,k) for t in used for k in (1,3,5))/2
            expected=E*(A if mode_load=="axial" else Iy)*strain**2*length/2*(1.5 if mode=='overlap' else 1.)
            if abs(work-expected)>1e-8*expected:raise NetworkError(f'Patch: energia {work} != {expected}')
            result[mode]=dict(energy_kNm=work,expected_kNm=expected,relative_error=abs(work-expected)/expected)
        finally:ops.wipe()
    return result


def load_controlled_overlap_patch(*, length=2., width=.4, height=.5, E_MPa=32000., load=10., divisions=4, mode_load='axial'):
    """Free response, half strip to half beam, aligned interface at midspan.

    Cross-section edge nodes at the shell/beam interface are rigidly tied to
    the central node; the full shell comparator uses the same rigid end
    section to distribute the load. The overlap comparator has two half-span
    beams, both coupled at the interface, one parallel to the shell.
    Only pure axial load and pure bending moment; nu=0, no soil or shear.
    """
    from math import isfinite
    if not all(isfinite(v) and v>0 for v in (length,width,height,E_MPa,load)) or type(divisions) is not int or divisions<2 or divisions%2 or mode_load not in ('axial','bending'):
        raise NetworkError('Patch livre: parâmetros inválidos.')
    E=E_MPa*1000;G=E/2;A=width*height;Iy=width*height**3/12;Iz=height*width**3/12
    ops=load_opensees();out={}; n=divisions; dx=length/n
    for mode in ('full_shell','overlap','partition'):
        try:
            ops.wipe();ops.model('basic','-ndm',3,'-ndf',6)
            tags={}
            def node(i,j):
                k=(i,j)
                if k not in tags:
                    tag=1+3*i+j;tags[k]=tag
                    ops.node(tag,i*dx,(j-1)*width/2,0.)
                    if i==0:ops.fix(tag,1,1,1,1,1,1)
                return tags[k]
            ops.section('ElasticMembranePlateSection',1,E,0.,height,0.)
            end=n if mode=='full_shell' else n//2
            for i in range(end):
                for j in range(2):ops.element('ShellMITC4',100+2*i+j,node(i,j),node(i+1,j),node(i+1,j+1),node(i,j+1),1)
            for j in (0,2):ops.rigidLink('beam',node(end,1),node(end,j))
            if mode!='full_shell':
                ops.geomTransf('Linear',1,0.,0.,1.)
                if mode=='overlap':ops.element('elasticBeamColumn',501,node(0,1),node(end,1),A,E,G,.001,Iy,Iz,1)
                ops.element('elasticBeamColumn',502,node(end,1),node(n,1),A,E,G,.001,Iy,Iz,1)
            tip=node(n,1);dof=1 if mode_load=='axial' else 5
            force=[0.]*6;force[dof-1]=load
            ops.timeSeries('Linear',1);ops.pattern('Plain',1,1);ops.load(tip,*force)
            ops.constraints('Transformation');ops.numberer('RCM');ops.system('BandGeneral');ops.algorithm('Linear');ops.integrator('LoadControl',1.);ops.analysis('Static')
            if ops.analyze(1)!=0:raise NetworkError('Patch livre: falha OpenSees.')
            val=ops.nodeDisp(tip,dof);expected=load*length/(E*(A if mode_load=='axial' else Iy))*(.75 if mode=='overlap' else 1.)
            if abs(val-expected)>1e-7*expected:raise NetworkError(f'Patch livre: {val} != {expected}')
            ops.reactions();react=sum(ops.nodeReaction(t,dof) for (i,j),t in tags.items() if i==0)
            if abs(react+load)>1e-7*load:raise NetworkError('Patch livre: equilíbrio de reação inválido.')
            out[mode]=dict(displacement_or_rotation=val,expected=expected,relative_error=abs(val-expected)/expected,reaction=react)
        finally:ops.wipe()
    return out
