"""Nominal union and free-body accounting of isolated pad and incident beam stubs.

Equal-height, concentric-in-Z rectangular concrete prisms only. Never change
loads or certify a physical STM. A separate hypothetical no-overlap concrete
weight balance diagnoses double counting in the current beam/plate model.
"""
from math import isfinite
import numpy as np
from shapely.geometry import Polygon, LineString
from shapely.ops import unary_union
from shapely.affinity import translate
from .joint_pad_wrench import whole_pad_balance
from .joint_port_geometry import isolated_joint
from .joint_entry_actions import recover_entry_action


def wrench_at_origin(w, xyz, origin):
    w=np.asarray(w,float);xyz=np.asarray(xyz,float);origin=np.asarray(origin,float)
    if w.shape!=(6,) or xyz.shape!=(3,) or origin.shape!=(3,) or not np.isfinite(np.r_[w,xyz,origin]).all():
        raise ValueError('Torsor ou origem inválidos.')
    return np.r_[w[:3],w[3:]+np.cross(xyz-origin,w[:3])]


def union_geometry(base, stubs, h):
    """All footprints in the same local XY frame; common vertical extent.

    Weighted centroids and raw double-counted volume are independent of
    load discretisation. No assignment of physical traction to the cut.
    """
    if not isfinite(h) or h<=0 or base.geom_type!='Polygon' or not base.is_valid or base.area<=0 or not stubs:
        raise ValueError('Prisma recetor inválido.')
    polygons=[];cuts=[];seen=set()
    for r in stubs:
        name=r['id']; p=np.asarray(r['node_xy_m'],float);q=np.asarray(r['cut_xy_m'],float); b=float(r['width_m']);height=float(r['height_m'])
        if name in seen or p.shape!=(2,) or q.shape!=(2,) or not np.isfinite(np.r_[p,q,b,height]).all() or b<=0 or abs(height-h)>1e-8:
            raise ValueError('Prisma repetido/inválido ou sem cota vertical comum.')
        seen.add(name);s=np.linalg.norm(q-p)
        if s<=1e-8:raise ValueError('Troço de viga nulo.')
        d=(q-p)/s;v=np.array([-d[1],d[0]])*b/2
        poly=Polygon([p-v,q-v,q+v,p+v]);cut=LineString([q-v,q+v]);
        if not poly.is_valid or poly.intersection(base).area<=1e-10:raise ValueError('Troço sem interseção de área com sapata.')
        if abs(poly.area-b*s)>1e-8:raise ArithmeticError('Área nominal inconsistente.')
        polygons.append(poly);cuts.append(cut)
    union=unary_union([base,*polygons]);outside=union.difference(base)
    if union.geom_type!='Polygon' or not union.is_valid or union.interiors:
        raise ValueError('União nominal não constitui prisma simplesmente conexo.')
    def moment(p):return np.array([p.area,p.area*p.centroid.x,p.area*p.centroid.y]) if p.area>1e-12 else np.zeros(3)
    # First area moments of the overlapping volumes with multiplicity.
    sum_stubs=sum((moment(p) for p in polygons),np.zeros(3));outside_m=moment(outside);duplicate=sum_stubs-outside_m
    if duplicate[0]<-1e-9:raise ArithmeticError('Volume duplicado negativo.')
    rows=[]
    for i,(r,p,c) in enumerate(zip(stubs,polygons,cuts)):
        exposed=c.intersection(union.boundary.buffer(1e-8)).length
        # A cut coinciding with another exterior cut is also not a unique port.
        shared=sum(c.intersection(other.buffer(1e-8)).length for j,other in enumerate(cuts) if j!=i)
        rows.append(dict(id=r['id'],length_m=float(np.linalg.norm(np.asarray(r['cut_xy_m'])-r['node_xy_m'])),
            width_m=r['width_m'],gross_volume_m3=p.area*h,overlap_with_pad_m3=p.intersection(base).area*h,
            outside_pad_m3=p.difference(base).area*h,cut_exposed_length_m=exposed,cut_shared_length_m=shared,
            unique_exterior_cut=bool(abs(exposed-c.length)<=1e-7 and shared<=1e-7),
            polygon_xy_m=list(map(list,p.exterior.coords))))
    return dict(pad_volume_m3=base.area*h,gross_stub_volume_m3=float(sum_stubs[0]*h),
                gross_combined_volume_m3=float((base.area+sum_stubs[0])*h),union_volume_m3=union.area*h,
                outside_volume_m3=outside.area*h,duplicate_volume_m3=max(0.,float(duplicate[0]*h)),
                duplicate_first_moments_m4=(duplicate[1:]*h).tolist(),
                outside_first_moments_m4=(outside_m[1:]*h).tolist(),
                height_m=h,union_polygon_xy_m=list(map(list,union.exterior.coords)),ports=rows,
                all_ports_unique=all(r['unique_exterior_cut'] for r in rows))


def audit_joint_budget(raw, member, geometry, cfg_member, cfg_beams, *, allow_circular=False):
    """Replace nominal beam-end actions by cut + distributed weight exactly.

    Then report overlap-only hypothetical correction (no recalculation) and
    the moment change from moving tangential contact from z=0 to the base.
    No unphysical compensating soil couples are inserted.
    """
    if cfg_member['name']!=member:raise ValueError('Identificação de sapata incompatível.')
    expected={b['name']:('A' if b['start']==member else 'B') for b in cfg_beams.values() if member in (b['start'],b['end'])}
    if not expected:raise ValueError('Sem vigas incidentes.')
    xy=np.array([cfg_member['x'],cfg_member['y']],float);origin=np.r_[xy,0.];h=float(cfg_member['h']);
    balance=whole_pad_balance(raw,member,xy,[f'{n}/{s}' for n,s in expected.items()]);
    if not balance['passed']:raise ValueError('Equilíbrio nominal não satisfeito.')
    rows=[b for b in raw['beam_actions'] if member in (b['start'],b['end'])]
    if len(rows)!=len(expected) or {b['name'] for b in rows}!=set(expected):raise ValueError('Incidências incompletas.')
    # Keep absolute XY for entry recovery, then localise the union geometry.
    base=None;stubs=[];cuts={};weights={};densities=[]
    for b in rows:
        name=b['name'];side=expected[name];spec=cfg_beams[name]
        if (b['start'],b['end'])!=(spec['start'],spec['end']):raise ValueError('Extremidades físicas incompatíveis.')
        if any(spec.get(k) and str(b.get('node_'+label))!=str(spec[k]) for label,k in [('A','start_node'),('B','end_node')]):raise ValueError('Nó de extremidade incompatível.')
        base,face,_=isolated_joint(cfg_member,geometry,b['global_'+side],allow_circular=allow_circular);
        p=recover_entry_action(b,side,base,float(spec['b']));key=name+'/'+side
        cuts[key]=wrench_at_origin(p['action_cut_global_6d'],np.r_[p['cut_xy_m'],0.],origin)
        weights[key]=wrench_at_origin(p['stub_weight_global_6d_at_node'],np.r_[p['nominal_xy_m'],0.],origin)
        stubs.append(dict(id=key,node_xy_m=(np.asarray(p['nominal_xy_m'])-xy).tolist(),cut_xy_m=(np.asarray(p['cut_xy_m'])-xy).tolist(),width_m=float(spec['b']),height_m=float(spec['h'])))
        densities.append(float(p['weight_kN_m'])/(float(spec['b'])*float(spec['h'])))
    solid=union_geometry(translate(base,xoff=-xy[0],yoff=-xy[1]),stubs,h)
    terms={n:np.asarray(w,float) for n,w in balance['source_wrenches'].items() if n not in cuts}
    for name in cuts:
        terms['CORTE:'+name]=cuts[name];terms['PESO_TROCO:'+name]=weights[name]
        if not np.allclose(cuts[name]+weights[name],balance['source_wrenches'][name],rtol=1e-7,atol=1e-6):raise ArithmeticError('Substituição do torsor nominal não conservativa.')
    residual=sum(terms.values(),np.zeros(6));tol=np.asarray(balance['tolerance_6d']);closed=bool(np.all(abs(residual)<=tol))
    if not closed:raise ArithmeticError('Equilíbrio do domínio alargado não satisfeito.')
    # Same density in all beam stubs is required for a unique overlap-weight diagnostic.
    correction=None
    if np.allclose(densities,densities[0],rtol=1e-9,atol=1e-9):
        rho=densities[0];v=solid['duplicate_volume_m3'];sx,sy=solid['duplicate_first_moments_m4'];
        # Removing a duplicate vertical DOWNWARD weight adds upward force.
        delta=np.array([0.,0.,rho*v,rho*sy,-rho*sx,0.]);
        correction=dict(stub_design_density_kN_m3=rho,removed_duplicate_weight_kN=rho*v,
              correction_6d_at_origin=delta.tolist(),residual_if_only_overlap_weight_removed_6d=(residual+delta).tolist(),
              hypothesis='Prismas monolíticos de altura e densidade comuns; peso do betão da sapata já contabilizado. Não corrige aterro, água, rigidez nem distribuição de reações. Não é novo cálculo.')
    # Contact in the solver is applied at the reference plane. Moving the
    # tangential force to z=-h/2 changes moment; no compensating couple is assumed.
    ground=terms['CONTACTO_SOLO'];shift=np.cross([0.,0.,-h/2],ground[:3]);
    return dict(member=member,case=raw['case'],kind=raw['kind'],origin_xyz_m=origin.tolist(),
      geometry=solid,concomitant_source_wrenches={k:v.tolist() for k,v in terms.items()},
      enlarged_residual_6d=residual.tolist(),enlarged_tolerance_6d=tol.tolist(),discrete_balance_ok=closed,
      overlap_weight_diagnostic=correction,soil_reference_diagnostic=dict(base_z_m=-h/2,change_in_moment_kNm=shift.tolist(),
      compensating_moment_for_equivalence_kNm=(-shift).tolist(),residual_if_only_soil_moved_6d=(residual+np.r_[np.zeros(3),shift]).tolist(),
      hypothesis='Translação isolada do contacto tangencial para a base, restantes ações invariantes. Não introduz binário fictício no solo; exige referência física coerente de todas as ações.'),
      ec2_design_eligibility='NÃO',scope='União nominal sem duplicação geométrica e balanço discreto com pesos efetivamente modelados. Referências verticais e pesos físicos por validar antes de um STM 3D. Nenhuma carga/armadura alterada.')
