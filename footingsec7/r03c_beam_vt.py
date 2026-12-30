"""Preliminary Vz + T screening of rectangular non-prestressed beams.
Closed two-leg links. Same steel grade as the main bars. No Vy resistance.
"""
from math import pi, sqrt, isfinite


def screen_vt(rows, dims, section, cfg, mat, fck, fyk):
    if not isfinite(fck) or not 0<fck<=50 or not 0<mat.fyd<=fyk:
        raise ValueError('Invalid beam strength or unsupported concrete grade')
    b,h=dims[1]*1000,dims[2]*1000
    dia=cfg['stirrup_mm']
    if dia not in (6,8,10,12,16):
        raise ValueError('Unsupported closed stirrup diameter')
    axis=max(section[face]['axis_mm'] for face in ('top','bottom'))
    d=h-axis
    z=.9*d
    cot=cfg.get('cot_theta',2.)
    if type(cot) not in (int,float) or not 1<=cot<=2.5:raise ValueError('Invalid cot_theta')
    perimeter=max(v.get('layers',[v])[0]['axis_mm'] for v in (section['top'],section['bottom']))
    t=max(b*h/(2*(b+h)),2*perimeter)
    if t>=min(b,h):
        raise ValueError('Invalid equivalent torsion wall')
    ak=(b-t)*(h-t)
    uk=2*(b+h-2*t)
    stress=.6*(1-fck/250)*mat.fcd/(cot+1/cot)
    vmax=b*z*stress/1e3
    tmax=2*ak*t*stress/1e6
    minimum=.08*sqrt(fck)*b/fyk
    def demand(row):
        a=row['actions']
        v,tor=abs(a['Vz']),abs(a['T'])
        shear=v*1e3/(z*mat.fyd*cot)
        # One torsion flow per leg. Shear is shared by the two vertical legs.
        flow=tor*1e6/(2*ak*mat.fyd*cot)
        return dict(trace=row,strut_ratio=v/vmax+tor/tmax,
                    required_mm2_m=1000*max(minimum,shear+2*flow),
                    shear_mm2_m=shear*1000,torsion_per_leg_mm2_m=flow*1000,
                    additional_longitudinal_T_mm2=tor*1e6*uk*cot/(2*ak*mat.fyd),
                    additional_tension_V_kN=.5*v*cot)
    states=[demand(row) for row in rows]
    strut=max(states,key=lambda r:r['strut_ratio'])
    steel=max(states,key=lambda r:r['required_mm2_m'])
    torsion=max(states,key=lambda r:r['additional_longitudinal_T_mm2'])
    max_pitch=min(.75*d,200.)
    if torsion['additional_longitudinal_T_mm2']>0:
        max_pitch=min(max_pitch,(b+h)/4,b,h)
    leg_spacing=b-2*cfg['cover_mm']-dia
    area=2*pi*dia**2/4
    pitch=next((s for s in (200,175,150,125,100) if s<=max_pitch and
                s-dia>=max(20,dia,cfg['aggregate_mm']+5) and
                area*1000/s>=steel['required_mm2_m']),None)
    flags=[]
    if strut['strut_ratio']>1: flags.append('Escoras de betão insuficientes')
    if leg_spacing>min(.75*d,600): flags.append('Afastamento transversal excessivo')
    if pitch is None: flags.append('Sem passo admissível no catálogo')
    if flags: pitch=None
    return dict(design_eligible=False,diameter_mm=dia,pitch_mm=pitch,issues=flags,
                provided_mm2_m=area*1000/pitch if pitch else None,
                max_pitch_mm=max_pitch,leg_spacing_mm=leg_spacing,cot_theta=cot,
                minimum_mm2_m=minimum*1000,VRd_max_kN=vmax,TRd_max_kNm=tmax,
                t_eff_mm=t,Ak_mm2=ak,uk_mm=uk,strut=strut,steel=steel,torsion=torsion,
                max_abs_Vy_unchecked_kN=max(abs(r['actions']['Vy']) for r in rows),
                max_additional_tension_V_kN=max(r['additional_tension_V_kN'] for r in states))
