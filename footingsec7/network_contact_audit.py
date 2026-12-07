"""Separate constitutive saturation from global sliding design (EC7 6.5.3).
No passive soil resistance credited. A favourable ratio is necessary only;
no certification of DA1, torsional capacity, local mechanisms or horizontal ELS.
"""
from math import hypot, isfinite
from dataclasses import asdict


def contact_metrics(rows):
    active=[r for r in rows if r['soil_R_kN']>1e-8]
    capacity=sum(r['mu']*r['soil_R_kN'] for r in active)
    hx=sum(r['soil_Rx_kN'] for r in rows);hy=sum(r['soil_Ry_kN'] for r in rows)
    area=sum(r['area_m2'] for r in active)
    saturated=sum(r['area_m2'] for r in active if r['friction_ratio']>=.999)
    return dict(peak_friction_ratio=max((r['friction_ratio'] for r in active),default=0.),
        resultant_friction_ratio=hypot(hx,hy)/capacity if capacity>0 else None,
        summed_friction_ratio=sum(hypot(r['soil_Rx_kN'],r['soil_Ry_kN']) for r in active)/capacity if capacity>0 else None,
        saturated_area_fraction=saturated/area if area else None,
        horizontal_displacement_max_mm=max((hypot(r.get('displacement_X_mm',0.),r.get('displacement_Y_mm',0.)) for r in rows),default=0.),
        contact_area_m2=area,friction_capacity_kN=capacity)


def sliding_design_screen(rows, *, gamma_phi, provenance=False, hx=None, hy=None, combined=False):
    """Necessary translational bound for drained friction-only design.
    Reactions are concomitant effective compression; input mu is characteristic.
    The bound is NOT sufficient for torsional or subset failure, even with DA1.
    """
    if not isfinite(gamma_phi) or gamma_phi<1:raise ValueError('γφ inválido.')
    if not rows:return dict(status='NÃO CALCULADO')
    h=hypot(sum(r['soil_Rx_kN'] for r in rows) if hx is None else hx,
            sum(r['soil_Ry_kN'] for r in rows) if hy is None else hy)
    rd=sum(max(0.,r['soil_R_kN'])*r['mu']/gamma_phi for r in rows)
    # Torsional bound about centroid of compressive reactions. The actual
    # traction field provides a constructive sufficient check only for the
    # idealized discrete equilibrium at the assumed effective normal forces.
    active=[r for r in rows if r['soil_R_kN']>1e-8]
    total=sum(r['soil_R_kN'] for r in active)
    cx=sum(r.get('x_m',0.)*r['soil_R_kN'] for r in active)/total if total else 0.
    cy=sum(r.get('y_m',0.)*r['soil_R_kN'] for r in active)/total if total else 0.
    mz=sum((r.get('x_m',0.)-cx)*r['soil_Ry_kN']-(r.get('y_m',0.)-cy)*r['soil_Rx_kN'] for r in rows)
    tr=sum(hypot(r.get('x_m',0.)-cx,r.get('y_m',0.)-cy)*r['soil_R_kN']*r['mu']/gamma_phi for r in active)
    def local_ratio(r):
        demand=hypot(r['soil_Rx_kN'],r['soil_Ry_kN']);cap=r['mu']*r['soil_R_kN']/gamma_phi
        return demand/cap if cap>0 else (float('inf') if demand>1e-10 else 0.)
    local=max((local_ratio(r) for r in active),default=0.)
    feasible=local<=1+1e-7 and all(hypot(r['soil_Rx_kN'],r['soil_Ry_kN'])<=1e-7 for r in rows if r['soil_R_kN']<=1e-8)
    result=dict(Hd_kN=h,Rd_kN=rd,gamma_phi=gamma_phi,utilization=h/rd if rd>0 else None,
        Mz_about_contact_centroid_kNm=mz,torque_capacity_upper_bound_kNm=tr,torque_utilization_bound=abs(mz)/tr if tr>0 else None,
        combined_field_status=('CAMPO DE TRAÇÕES ADMISSÍVEL — MODELO DISCRETO' if feasible else 'REDISTRIBUIÇÃO COM μd POR VERIFICAR'),
        max_design_local_ratio=local,
        status=('LIMITE NECESSÁRIO EXCEDIDO' if h>rd+1e-6 or abs(mz)>tr+1e-6 else 'VERIFICAR — LIMITES NECESSÁRIOS SATISFEITOS'),
        translation_bound_exceeded=h>rd+1e-6,torque_bound_exceeded=abs(mz)>tr+1e-6,
        provenance=bool(provenance),reference='NP EN 1997-1:2010 §6.5.3(2),(8),(10), NA; drenado, Rp,d=0; μk/γφ; sem comprovação de torção ou DA1.')

    if combined:
        # The current traction field is a constructive witness when admissible
        # with design friction, provided H was not externally overridden.
        if feasible and hx is None and hy is None:
            result['combined_interaction']=dict(status='CAMPO ADMISSÍVEL — MODELO DISCRETO',lambda_upper=local)
        elif result['translation_bound_exceeded'] or result['torque_bound_exceeded']:
            result['combined_interaction']=dict(status='LIMITE NECESSÁRIO EXCEDIDO')
        elif active:
            from .geo_sliding_interaction import solve_friction_interaction
            field=[(r.get('x_m',0.)-cx,r.get('y_m',0.)-cy,r['mu']*r['soil_R_kN']/gamma_phi) for r in active]
            Fx=sum(r['soil_Rx_kN'] for r in rows) if hx is None else hx
            Fy=sum(r['soil_Ry_kN'] for r in rows) if hy is None else hy
            result['combined_interaction']=asdict(solve_friction_interaction(field,Fx,Fy,mz))
            lower=result['combined_interaction'].get('lambda_outer')
            if lower is not None and lower>1+1e-7:result['status']='LIMITE NECESSÁRIO EXCEDIDO'
        else:result['combined_interaction']=dict(status='SEM CONTACTO COMPRESSIVO — VERIFICAR')
    return result
