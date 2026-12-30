"""Experimental monotonic N-My probe. Run in an isolated OpenSeesPy process."""
import math


def probe(width, height, layers, axial, moment, *, strips=120, steps=50,
          fc=30., fy=500., Es=200000., hardening=.005):
    """mm, MPa, kN, kNm. Rows (depth from top, count, diameter).
    Positive moment tensions top. Unconfined concrete, no tensile resistance.
    This routine owns and clears the OpenSees domain.
    """
    if (type(strips)!=int or strips<20 or type(steps)!=int or steps<1 or
            not all(math.isfinite(x) for x in (width,height,axial,moment,fc,fy,Es,hardening))
            or min(width,height,fc,fy,Es)<=0 or not 0<=hardening<1 or not layers):
        raise ValueError('Invalid section or material')
    dz,concrete,bars=section_rows(width,height,layers,strips)
    import openseespy.opensees as ops
    ops.wipe()
    try:
        ops.model('basic','-ndm',2,'-ndf',3)
        ops.node(1,0.,0.)
        ops.node(2,0.,0.)
        ops.fix(1,1,1,1)
        ops.fix(2,0,1,0)
        ops.uniaxialMaterial('Concrete01',1,-fc,-.002,-.2*fc,-.0035)
        ops.uniaxialMaterial('Steel01',2,fy,Es,hardening)
        ops.section('Fiber',1,'-noCentroid')
        for i,area in enumerate(concrete):
            ops.fiber((i+.5)*dz-height/2,0.,area,1)
        for y,area in bars:
            ops.fiber(y,0.,area,2)
        ops.element('zeroLengthSection',1,1,2,1)
        ops.timeSeries('Linear',1)
        ops.pattern('Plain',1,1)
        ops.load(2,axial*1000,0.,moment*1e6)
        ops.system('FullGeneral')
        ops.numberer('Plain')
        ops.constraints('Plain')
        ops.test('NormUnbalance',.001,60,0)
        ops.algorithm('Newton')
        ops.integrator('LoadControl',1./steps)
        ops.analysis('Static')
        result=dict(reached=False,factor=0.,design_eligible=False)
        for step in range(steps):
            if ops.analyze(1)!=0:
                return result
            e,k=ops.eleResponse(1,'section','deformation')
            n,m=ops.eleResponse(1,'section','force')
            factor=ops.getTime()
            if not all(math.isfinite(x) for x in (e,k,n,m,factor)) or max(
                    abs(n-axial*1000*factor),abs(m-moment*1e6*factor))>.01:
                raise RuntimeError('Section equilibrium mismatch')
            edge=-e+abs(k)*height/2
            result.update(factor=factor,curvature_m_inv=k*1000,
                          compression_strain=edge,steel_strain=max(e-y*k for y,_ in bars))
            if edge>=.0035:
                result['strain_stop']=True
                return result
        def stress(y,tag):
            sigma,strain=ops.eleResponse(1,'section','fiber',y,0.,tag,'stressStrain')
            if not math.isfinite(sigma) or abs(strain-(e-y*k))>1.e-9:
                raise RuntimeError('Inconsistent fibre response')
            return sigma
        result.update(reached=True,
            steel_tension_MPa=max(0.,max(stress(y,2) for y,_ in bars)),
            concrete_compression_MPa=max(0.,max(-stress((i+.5)*dz-height/2,1) for i in range(strips))))
        return result
    finally:
        ops.wipe()


def section_rows(width,height,layers,strips):
    """Concrete strips net of steel and lumped bar rows, in mm and mm²."""
    dz=height/strips
    concrete=[width*dz]*strips
    bars=[]
    for depth,count,diameter in layers:
        if (type(count)!=int or count<1 or not 0<diameter<=width/count
                or not diameter/2<=depth<=height-diameter/2):
            raise ValueError('Invalid reinforcement')
        radius=diameter/2
        bars.append((depth-height/2,count*math.pi*radius**2))
        def primitive(x):
            t=max(-1.,min(1.,x/radius))
            return radius**2*(math.asin(t)+t*math.sqrt(max(0.,1-t*t)))
        for i in range(strips):
            concrete[i]-=count*(primitive((i+1)*dz-depth)-primitive(i*dz-depth))
    if min(concrete)<=0:
        raise ValueError('Invalid concrete area')
    return dz,concrete,bars
