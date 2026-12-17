"""Independent EC2 6.5 equilibrium/resistance verifier for explicit STM data.
No automatic topology from shell peaks. Units: m, kN, mm², MPa.
Checks an engineer-specified pin-jointed model; boundary representation,
strut spreading, transverse splitting, spatial fit and detailing are separate.
"""
import numpy as np
from math import isfinite
from .foundation import concrete_properties
from .joint_d_regions import straight_bond_screen


def verify_stm(nodes, members, loads, materials, *, loaded_faces=None):
    """nodes: {id: (x,y,z)}; members with i,j,N_kN (+ tension), area_mm2,
    face_i_mm2/face_j_mm2 for compression, or phi_mm/lb_i_mm/lb_j_mm
    for tension. loads: {id: (Fx,Fy,Fz)}. No nodal moments admitted.
    Resistances use cracked-strut 6.56 and conservative nodal factors 6.60–62.
    """
    xyz={k:np.asarray(v,dtype=float) for k,v in nodes.items()}
    if len(xyz)<2 or any(v.shape!=(3,) or not np.isfinite(v).all() for v in xyz.values()):raise ValueError('Nós STM inválidos.')
    if not members or set(loads)-set(xyz):raise ValueError('Topologia ou cargas STM inválidas.')
    ext={k:np.asarray(loads.get(k,(0,0,0)),dtype=float) for k in xyz}
    if any(v.shape!=(3,) or not np.isfinite(v).all() for v in ext.values()):raise ValueError('Cargas STM inválidas (momentos não representados).')
    eq={k:v.copy() for k,v in ext.items()};ties={k:[] for k in xyz};rows=[];links=[];seen=set()
    cp=concrete_properties(materials);nu=1-materials.fck/250;fcd=cp['fcd'];fyd=cp['fyd']
    if min(nu,fcd,fyd)<=0:raise ValueError('Materiais STM inválidos.')
    def positive(v):
        x=float(v)
        if not isfinite(x) or x<=0:raise ValueError('Área/comprimento STM inválido.')
        return x
    def row(item,check,eff,res,unit,ref):
        rows.append(dict(element=item,check=check,effect=eff,limit=res,unit=unit,ratio=eff/res,status='OK COMPARAÇÃO' if eff<=res+1e-9 else 'NÃO OK',reference=ref))
    for m in members:
        i,j=m['i'],m['j'];key=frozenset((i,j));n=float(m['N_kN'])
        if i not in xyz or j not in xyz or i==j or key in seen or not isfinite(n):raise ValueError('Barra STM inválida/repetida.')
        seen.add(key);vec=xyz[j]-xyz[i];length=float(np.linalg.norm(vec))
        if length<=1e-9:raise ValueError('Barra STM de comprimento nulo.')
        direction=vec/length;eq[i]+=n*direction;eq[j]-=n*direction;area=positive(m['area_mm2']);name=f'{i}–{j}'
        if n>0:
            row(name,'Tirante',1000*n/area,fyd,'MPa','6.5.3')
            phi=positive(m['phi_mm']);_,_,lb=straight_bond_screen(phi,materials,sigma_sd_MPa=min(fyd,1000*n/area))
            for k,side in ((i,'i'),(j,'j')):
                avail=positive(m[f'lb_{side}_mm']);row(name+' / '+str(k),'Amarração reta',lb,avail,'mm','8.4.2–8.4.4; eta1=0,7; alfa=1')
                ties[k].append(direction)
        elif n<0:
            row(name,'Escora fendilhada',-1000*n/area,.6*nu*fcd,'MPa','6.56–6.57')
            links.append((i,j,n,m,name))
    for i,j,n,m,name in links:
        for k,side in ((i,'i'),(j,'j')):
            # Number of independent tie directions at a node; multiple parallel
            # ties count as one direction. No increase for confinement.
            rank=int(np.linalg.matrix_rank(np.asarray(ties[k]),tol=1e-8)) if ties[k] else 0
            factor=1. if rank==0 else .85 if rank==1 else .75
            row(name+' / '+str(k),'Face do nó',-1000*n/positive(m[f'face_{side}_mm2']),factor*nu*fcd,'MPa','6.60–6.62')
    if loaded_faces is not None:
        # External compressive load or support bearing face, not a fictional
        # projected area. Sum of supplied face forces must match external load.
        if set(loaded_faces)-set(xyz):raise ValueError('Face exterior sem nó.')
        for k in xyz:
            total=np.zeros(3)
            for f in loaded_faces.get(k,[]):
                force=np.asarray(f['force_kN'],dtype=float)
                if force.shape!=(3,) or not np.isfinite(force).all():raise ValueError('Força de face exterior inválida.')
                total+=force
                rank=int(np.linalg.matrix_rank(np.asarray(ties[k]),tol=1e-8)) if ties[k] else 0
                factor=1. if rank==0 else .85 if rank==1 else .75
                row(str(k),'Face exterior comprimida',1000*float(np.linalg.norm(force))/positive(f['area_mm2']),factor*nu*fcd,'MPa','6.60–6.62')
            if np.linalg.norm(total-ext[k])>1e-8*max(1.,np.linalg.norm(ext[k])):raise ValueError('Faces exteriores não reproduzem as cargas do nó.')
    scale=max(1.,sum(np.linalg.norm(v) for v in ext.values()),sum(abs(float(m['N_kN'])) for m in members));tol=1e-8*scale
    residual={str(k):[float(x) for x in v] for k,v in eq.items()};maxres=max(float(np.linalg.norm(v)) for v in eq.values())
    adverse=sum(r['status']=='NÃO OK' for r in rows)
    return dict(status='NÃO OK' if adverse or maxres>tol else 'POR VERIFICAR — FACES EXTERIORES EM FALTA' if loaded_faces is None else 'COMPARAÇÕES OK — MODELO E PORMENOR POR VALIDAR',checks=rows,residual_kN=residual,max_residual_kN=maxres,tolerance_kN=tol,
        equilibrium_ok=bool(maxres<=tol),adverse=adverse,external_faces_checked=loaded_faces is not None,external_force_kN=np.sum(list(ext.values()),axis=0).tolist(),external_moment_kNm=np.sum([np.cross(xyz[k],ext[k]) for k in xyz],axis=0).tolist(),reference='NP EN 1992-1-1 6.5.1–6.5.4; 8.4',
        limitations='Modelo fornecido pelo projetista. Conferir ações de fronteira, áreas reais dos nós e escoras, cargas externas nos nós, fendas transversais/armadura de dispersão, sobreposição, geometria e pormenorização. Não é uma aprovação global.')


def irregular_demand(detail):
    """Retain actual concomitant control volume resultants for D-region design."""
    g=detail.get('unqualified_contour') or detail['governing']
    if g is None:
        return dict(status='REGIÃO D — MODELO RESISTENTE POR DEFINIR',scope_status='FORA DO ÂMBITO DO MODELO SIMPLES — VERIFICAÇÃO LOCAL EXTERNA',design_eligible=False,reference='EC2 5.6.4; 6.5; 6.2',volume_wrench_6d_local=None,required_boundary_wrench_6d_local=None,reason='Sem volume de controlo elegível; não inferir ações nulas.')
    wrench=g.get('wrench_6d_local')
    return dict(a_m=g['a_m'],u_m=g['u_m'],N_red_kN=g.get('Vred_kN'),Mx_red_kNm=g.get('Mx_red_kNm'),My_red_kNm=g.get('My_red_kNm'),Rsoil_kN=g.get('Rsoil_kN'),
                volume_wrench_6d_local=wrench,required_boundary_wrench_6d_local=[-v for v in wrench] if wrench is not None else None,
                support_local_m=detail.get('support_local_m'),local_origin_m=detail.get('local_origin_m'),local_angle_deg=detail.get('local_angle_deg'),
                wrench_convention='Fx,Fy,Fz,Mx,My,Mz; Cartesian local, origin at support, z=0 shell plane. Continuous reconstruction; not a qualified boundary stress field.',
                status='REGIÃO D — MODELO RESISTENTE POR DEFINIR',scope_status='FORA DO ÂMBITO DO MODELO SIMPLES — VERIFICAÇÃO LOCAL EXTERNA',design_eligible=False,reference='EC2 5.6.4; 6.5; 6.2',
                reason='Resultantes concomitantes do volume; não são esforços de uma escora ou tirante. Verificar transferência, corte e mecanismo com modelo equilibrado e geometria/armaduras reais.')


def verify_control_volume_stm(detail, nodes, members, interior_loads, boundary_loads, materials, *, loaded_faces=None, physical_geometry=None):
    """Audit an explicit STM against both partitions of a recovered volume.

    Node coordinates in m are relative to the SUPPORT and shell plane. Loads
    and moments use the Cartesian local convention of irregular_demand.
    Interior and boundary force sets must each reproduce the corresponding
    six-component resultant. No geometry, force paths, or port areas inferred.
    """
    ref=detail.get('volume_wrench_6d_local')
    boundary_ref=detail.get('required_boundary_wrench_6d_local')
    if ref is None or boundary_ref is None:raise ValueError('Torsor 6D do volume indisponível; não presumir componentes nulas.')
    ref=np.asarray(ref,dtype=float);boundary_ref=np.asarray(boundary_ref,dtype=float)
    if ref.shape!=(6,) or boundary_ref.shape!=(6,) or not np.isfinite(np.r_[ref,boundary_ref]).all() or not np.allclose(ref,-boundary_ref,rtol=1e-10,atol=1e-10):raise ValueError('Torsor de referência inválido.')
    xyz={k:np.asarray(v,dtype=float) for k,v in nodes.items()}
    if not xyz or any(v.shape!=(3,) or not np.isfinite(v).all() for v in xyz.values()):raise ValueError('Nós STM inválidos.')
    def partition(values,target):
        if set(values)-set(xyz):raise ValueError('Força aplicada num nó inexistente.')
        forces={k:np.asarray(v,dtype=float) for k,v in values.items()}
        if any(v.shape!=(3,) or not np.isfinite(v).all() for v in forces.values()):raise ValueError('Força STM inválida.')
        w=np.zeros(6)
        for k,f in forces.items():w[:3]+=f;w[3:]+=np.cross(xyz[k],f)
        # Strict independent numerical balance; scale forces and moments separately.
        ftol=max(1e-7,1e-8*max(1.,np.max(np.abs(target[:3]))))
        mtol=max(1e-7,1e-8*max(1.,np.max(np.abs(target[3:]))))
        diff=w-target
        return dict(reference=target.tolist(),reconstructed=w.tolist(),residual=diff.tolist(),force_tol_kN=ftol,moment_tol_kNm=mtol,passed=bool(np.max(np.abs(diff[:3]))<=ftol and np.max(np.abs(diff[3:]))<=mtol))
    inside=partition(interior_loads,ref);outside=partition(boundary_loads,boundary_ref)
    combined={k:np.asarray(interior_loads.get(k,(0.,0.,0.)))+np.asarray(boundary_loads.get(k,(0.,0.,0.))) for k in xyz}
    if not (inside['passed'] and outside['passed']):
        return dict(status='NÃO OK — EQUIVALÊNCIA 6D NÃO DEMONSTRADA',interior=inside,boundary=outside,stm=None)
    geometry=None
    if physical_geometry is not None:
        from .d_region_geometry import audit_stm_geometry
        geometry=audit_stm_geometry(nodes,members,combined,materials,**physical_geometry)
        if geometry['blockers']:
            return dict(status='NÃO OK — GEOMETRIA RESISTENTE',interior=inside,boundary=outside,stm=None,physical_geometry=geometry)
        members=geometry['measured_members'];loaded_faces=geometry['measured_external_faces']
    stm=verify_stm(nodes,members,combined,materials,loaded_faces=loaded_faces)
    status=stm['status']
    if geometry is not None and geometry['dispersion_pending'] and stm['status']!='NÃO OK':
        status='POR VERIFICAR — DISPERSÃO TRANSVERSAL INCOMPLETA'
    elif geometry is not None and geometry.get('nodal_volumes_pending') and stm['status']!='NÃO OK':
        status='POR VERIFICAR — VOLUMES NODAIS EM FALTA'
    return dict(status=status,interior=inside,boundary=outside,stm=stm,physical_geometry=geometry,limitations='Correspondência de resultantes não demonstra distribuição de esforços, topologia, áreas, fendilhação transversal, ancoragens reais ou compatibilidade geométrica.')
