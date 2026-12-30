"""Instantaneous state-II diagnostic. No automatic global stiffness update."""
import numpy as np
from .r03c_section_resistance import cracked_state


def secant_ii(width_m, depth_m, section, side, material, axial_kN, my_kNm):
    """Fixed-N secant relative to zero moment. Positive My tensions top.
    Include both side faces. Ignore Mz, torsion, creep and tension stiffening.
    """
    h=depth_m*1000
    if not np.isfinite([width_m,h,axial_kN,my_kNm]).all() or min(width_m,h)<=0 or abs(my_kNm)<1e-6:
        raise ValueError('Invalid geometry or negligible moment')
    y,area=[],[]
    for key in ('top','bottom'):
        face=section[key]
        for layer in face.get('layers',[face]):
            d=layer['axis_mm']
            if not 0<d<h/2 or not layer['area_mm2']>0:
                raise ValueError('Invalid longitudinal layer')
            y.append(h-d if key=='top' else d)
            area.append(layer['area_mm2'])
    if side is not None:
        count=side['count']
        if type(count)!=int or count<1 or not side['area_mm2']>0 or not side['pitch_mm']>0:
            raise ValueError('Invalid side layout')
        start=side.get('start_axis_mm',h-y[0])
        for i in range(1,count+1):
            y.append(h-start-i*side['pitch_mm'])
            area.append(2*side['area_mm2']/count)
    actions=np.array([[axial_kN,0],[axial_kN,my_kNm]])/width_m
    state,steel,_,_,res=cracked_state(h,y,np.array(area)/width_m,material,actions)
    k=state[:,1]/depth_m
    delta=k[1]-k[0]
    if delta*my_kNm<=0 or not np.isfinite(delta):
        raise ValueError('Invalid curvature increment')
    ei=my_kNm/delta
    gross=material.E*1000*width_m*depth_m**3/12
    return dict(EI_II_kNm2=float(ei),ratio=float(ei/gross),
                curvature_m_inv=float(k[1]),baseline_m_inv=float(k[0]),
                steel_peak_MPa=float(abs(steel).max()*material.Es),
                residual=float(res.max()),design_eligible=False)
