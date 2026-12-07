"""Whole discrete receiving plate free-body balance for D-region preparation.
Uses all applied nodal loads, soil reactions and incident beam end forces.
The MEF midsurface is the reference; this is not a physical 3D stress field.
"""
from math import isfinite
import numpy as np


def whole_pad_balance(raw,member,origin_xy,expected_ends):
    origin=np.r_[np.asarray(origin_xy,float),0.]
    if origin.shape!=(3,) or not np.isfinite(origin).all():raise ValueError('Origem inválida.')
    if raw['status']!='VERIFICAR' or raw['nodal_equilibrium']['status']!='EQUILIBRIO_NODAL_LIVRE_CONFORME':raise ValueError('Resposta nodal não aceite.')
    mesh=raw['horizontal_audit']['punching_mesh'][member];tags={n for el in mesh for n in el}
    if not tags:raise ValueError('Malha da placa indisponível.')
    soil=[v for v in raw['contact_points'] if v['pad']==member];loads=[v for v in raw['applied_loads'] if v['pad']==member];by_node={v['node']:v for v in soil}
    if not loads or len(by_node)!=len(soil) or set(by_node)!=tags:raise ValueError('Cobertura da malha/contacto incompleta.')
    if any(v['node'] not in tags or any(abs(v[k]-by_node[v['node']][k])>1e-8 for k in ('x_m','y_m')) for v in loads):raise ValueError('Carga fora do cadastro nodal da placa.')
    # Source transfers are stored at z=0 with internal positive downwards N
    # and clockwise Mx convention. Ground reactions are global at z=0.
    groups={};terms=[];ports=[]
    def add(label,xy,f,m):
        xyz=np.r_[xy,0.];f=np.asarray(f,float);m=np.asarray(m,float)
        if xyz.shape!=(3,) or f.shape!=(3,) or m.shape!=(3,) or not np.isfinite(np.r_[xyz,f,m]).all():raise ValueError('Torsor inválido.')
        v=np.r_[f,m+np.cross(xyz-origin,f)];groups[label]=groups.get(label,np.zeros(6))+v;terms.append(v)
        return v
    for v in loads:
        add(v['source'],[v['x_m'],v['y_m']],[v['Hx_kN'],v['Hy_kN'],-v['N_kN']],[-v['Mx_kNm'],v['My_kNm'],v['Mz_kNm']])
    for v in soil:
        if v['soil_R_kN']< -1e-8:raise ValueError('Tração de contacto não admissível.')
        add('CONTACTO_SOLO',[v['x_m'],v['y_m']],[v['soil_Rx_kN'],v['soil_Ry_kN'],v['soil_R_kN']],[0.,0.,0.])
    ends=[]
    for b in raw['beam_actions']:
        for side,key in [('A','start'),('B','end')]:
            if b[key]!=member:continue
            if b['internal_rib']:raise ValueError('Nervura composta sem ação de fronteira independente.')
            name=b['name']+'/'+side;ends.append(name);w=-np.asarray(b['global_force_'+side],float)
            if w.shape!=(6,):raise ValueError('Ação da viga incompleta.')
            val=add(name,b['global_'+side],w[:3],w[3:]);ports.append(dict(beam=b['name'],side=side,xy_m=b['global_'+side],force_moment_at_node=w.tolist(),at_origin=val.tolist()))
    if not expected_ends or len(set(ends))!=len(ends) or set(ends)!=set(expected_ends):raise ValueError('Ações das vigas incidentes incompletas.')
    summary=[p for p in raw['pads'] if p['name']==member]
    if len(summary)!=1:raise ValueError('Síntese física da placa indisponível.')
    p=summary[0]
    if abs(sum(v['N_kN'] for v in loads)-p['N_applied_kN'])>max(1e-5,1e-7*abs(p['N_applied_kN'])) or abs(groups['CONTACTO_SOLO'][2]-p['R_soil_kN'])>max(1e-5,1e-7*abs(p['R_soil_kN'])):raise ValueError('Somatórios independentes da placa incompatíveis.')
    a=np.asarray(terms);total=a.sum(axis=0);scale=np.maximum(1.,np.abs(a).sum(axis=0));tol=np.maximum(1e-5,1e-7*scale)
    return dict(member=member,origin_xyz_m=origin.tolist(),case=raw['case'],kind=raw['kind'],passed=bool(np.all(abs(total)<=tol)),residual_6d=total.tolist(),relative_residual_6d=(abs(total)/scale).tolist(),tolerance_6d=tol.tolist(),load_rows=len(loads),contact_nodes=len(soil),incident_beams=ports,source_wrenches={k:v.tolist() for k,v in groups.items()},scope='Equilíbrio discreto da placa física inteira no plano médio MEF; inclui todas as vigas incidentes, peso e reações. Sem prova de campo físico 3D, interfaces, armaduras, posições físicas de aplicação ou topologia STM.')


def rectangular_port_forces(centre_xy, axis_xy, width_m, height_m, wrench):
    """Statically equivalent four-point load on the nominal MEF end section.

    Points are the 2x2 Gauss points of the centred rectangle. The linear
    distribution minimises the sum of squared nodal forces; these forces
    are one representation of a wrench, not a concrete stress solution.
    """
    centre = np.asarray(centre_xy, float)
    axis = np.asarray(axis_xy, float)
    loads = np.asarray(wrench, float)
    if (centre.shape != (2,) or axis.shape != (2,) or loads.shape != (6,)
        or not np.isfinite(np.r_[centre,axis,width_m,height_m,loads]).all()
        or min(width_m,height_m) <= 0 or np.linalg.norm(axis) < 1e-10):
        raise ValueError('Secção ou ações de extremidade inválidas.')
    axis = axis/np.linalg.norm(axis)
    lateral = np.array([-axis[1],axis[0],0.])
    vertical = np.array([0.,0.,1.])
    offsets = np.array([(sy*width_m*lateral + sz*height_m*vertical)/(2*np.sqrt(3))
                        for sy,sz in [(-1,-1),(-1,1),(1,-1),(1,1)]])
    # Sum r x (omega x r) = J omega, with all moments about the section centre.
    inertia = np.eye(3)*np.sum(offsets**2) - offsets.T@offsets
    omega = np.linalg.solve(inertia, loads[3:])
    forces = loads[:3]/4 + np.cross(omega, offsets)
    recovered = np.r_[forces.sum(axis=0), np.cross(offsets, forces).sum(axis=0)]
    if not np.allclose(loads, recovered, rtol=1e-9, atol=1e-8):
        raise ArithmeticError('Resultante ou momento não recuperados na secção.')
    return dict(xyz_m=(offsets+np.r_[centre,0.]).tolist(), forces_kN=forces.tolist(),
                residual_6d=(recovered-loads).tolist(),
                scope='Quadratura equivalente na secção nominal centrada no nó MEF. '
                      'As forças não representam tensões reais, faces nodais ou capacidade resistente.')
