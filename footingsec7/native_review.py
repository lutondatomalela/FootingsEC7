"""Development adapter for native solver results; no project-specific I/O.
All candidate results remain outside the stable approval/UI workflow.
"""
import numpy as np
import shapely
from shapely.geometry import Polygon
from .native_postprocess import (_finite, native_fields, zone_plan, review_zone_cases,
                                rotate_resultants, virtual_wrench)
from .native_weak_flux import ramp
from .native_section_screen import crack_shell, shell_static
from .punching_beta import simplified_class, SIMPLIFIED_BETA
from .punching_reinforcement import propose


class NativeReviewCampaign:
    """Consume accepted native results through the existing on_result hook.
    Caller declares the complete case inventory; no merging independent maxima.
    """
    def __init__(self,xy,faces,thickness,cases,*,material_ids=None):
        self.xy=_finite(xy).copy(); self.faces=np.asarray(faces).copy(); self.thickness=_finite(thickness).copy(); self.cases=tuple(map(tuple,cases)); self.material_ids=None if material_ids is None else np.asarray(material_ids).copy(); self.fields={}
        if not self.cases or len(set(self.cases))!=len(self.cases) or any(len(v)!=2 for v in self.cases): raise ValueError('Inventário de variantes inválido.')

    def accept(self,index,result):
        if type(index) is not int or index<0 or index>=len(self.cases) or index in self.fields: raise ValueError('Variante não esperada ou duplicada.')
        raw,_=native_fields(result,self.faces); self.fields[index]=raw.copy()

    def review(self,polygon,*,theta=0.,project=None,strict_resolution=True):
        if set(self.fields)!=set(range(len(self.cases))): raise ValueError('Inventário de variantes incompleto.')
        plan=zone_plan(self.xy,self.faces,self.thickness,polygon,theta=theta,material_ids=self.material_ids)
        raw=(self.fields[i] for i in range(len(self.cases))); cases,kinds=zip(*self.cases)
        return plan,review_zone_cases(plan,raw,cases,kinds,project=project,strict_resolution=strict_resolution)

    def verify_layout(self,plan,index,rows,pitches,materials,*,cover_mm,mask=None):
        """One actual case and one homogeneous physical armature zone.
        Never assign resistance across an unqualified thickness transition.
        """
        if index not in self.fields: raise ValueError('Variante ausente.')
        sel=np.ones(len(plan.ids),bool) if mask is None else np.asarray(mask,dtype=bool)
        if sel.shape!=(len(plan.ids),) or not sel.any(): raise ValueError('Zona de armadura vazia/inválida.')
        ids=plan.ids[sel]; th=np.unique(self.thickness[ids])
        if len(th)!=1: raise ValueError('Transição de espessura: definir armaduras e níveis físicos separados.')
        h=float(th[0]*1000); raw=rotate_resultants(self.fields[index][ids],(plan.theta-plan.angles[sel])[:,None]).reshape(-1,8)
        case,kind=self.cases[index]
        if kind=='ELU': result=shell_static(raw[:,:6],h,rows,pitches,materials,cover_mm=cover_mm)
        elif kind=='ELS_QP': result=crack_shell(raw,h,rows,pitches,materials,cover_mm=cover_mm)
        else: raise ValueError('Verificação fora do âmbito deste adaptador: usar verificações de serviço existentes.')
        return dict(case=case,kind=kind,cells=ids,result=result,design_eligible=False)


def area_resultants(plan,raw):
    """Integrate the affine 3-midpoint-Gauss field over fixed clipped patches.
    Output is average resultant per metre. No shear correction is assumed;
    native V remains a diagnostic until element-specific qualification.
    """
    raw=_finite(raw)
    if raw.ndim!=3 or raw.shape[1:]!=(3,8) or plan.ids.max()>=len(raw): raise ValueError('Campo T3 inválido.')
    bw=np.asarray(plan.lump.sum(0)).ravel().reshape(-1,3)
    w=plan.area[:,None]-2*bw
    if not np.isclose(w.sum(),plan.area.sum()): raise ValueError('Integração de área incoerente.')
    local=rotate_resultants(raw[plan.ids],(plan.theta-plan.angles)[:,None]); return np.einsum('eg,egf->f',w,local)/plan.area.sum()


def band_wrench(xy,faces,thickness,forces,free_polygon,*,center,axis,width,length,height):
    """Full-width free prismatic band, native weighted nodal forces.
    No soil or other structural region may intersect the caller's free polygon.
    Result is [N,Vy,Vz,T,My,Mz] in the band axes, at its midsurface.
    """
    result, _ = _band_transfer(xy,faces,thickness,forces,free_polygon,
                               center=center,axis=axis,width=width,length=length,height=height)
    return result


def _band_transfer(xy,faces,thickness,forces,free_polygon,*,center,axis,width,length,height):
    xy, th, F, center, axis = map(_finite, (xy, thickness, forces, center, axis))
    fs = np.asarray(faces)
    if (center.shape != (2,) or axis.shape != (2,)
            or abs(np.linalg.norm(axis)-1.) > 1e-9
            or not np.isfinite([width, length, height]).all()
            or min(width, length, height) <= 0 or fs.ndim != 2
            or F.shape != (len(fs), 3, 6)
            or free_polygon.geom_type != 'Polygon' or not free_polygon.is_valid
            or free_polygon.is_empty):
        raise ValueError('Banda física inválida.')
    t = np.array([-axis[1], axis[0]])
    u, v = axis*length/2, t*width/2
    band = Polygon([center-u-v, center+u-v, center+u+v, center-u+v])
    free = free_polygon.buffer(1e-9)
    if not free.covers(band):
        raise ValueError('Banda não está em secção livre.')
    # Same T3 coverage audit as for physical zones, including gaps compensated
    # by overlapping cells. No FE force may be scaled by a clipped area.
    plan = zone_plan(xy, fs, th, band, theta=np.arctan2(axis[1],axis[0]))
    ids = plan.ids
    tri = xy[fs]
    if (np.any(abs(th[ids]-height) > 1e-8)
            or not np.all(shapely.covers(free, shapely.polygons(tri[ids])))):
        raise ValueError('Transição/ausência de elementos puros na banda.')
    if np.max(abs((tri[ids]-center)@t)) > width/2 + 1e-9:
        raise ValueError('A banda deve abranger a largura integral dos elementos.')
    # A strip along an interior mesh line can have perfect coverage and still
    # omit forces from directly adjacent material. Require both sides free.
    left, right = center-u, center+u
    edges = [shapely.LineString([left+d, right+d]) for d in (v, -v)]
    boundary = free_polygon.boundary.buffer(1e-9)
    if not all(boundary.covers(edge) for edge in edges):
        raise ValueError('A banda não abrange a largura livre da viga.')
    # A caller-supplied free polygon cannot certify a cut through an adjacent
    # shell. Both lateral lines must also lie on the physical mesh boundary.
    cells = shapely.polygons(tri)
    nearby = cells[shapely.intersects(cells, band.buffer(1e-9))]
    outline = shapely.union_all(nearby).boundary.buffer(1e-9)
    if not all(outline.covers(edge) for edge in edges):
        raise ValueError('Banda adjacente a outros elementos estruturais.')
    weights = ramp((tri[ids]-center)@axis, length, -1)
    pos = np.concatenate([tri[ids],np.full((*tri[ids].shape[:2],1),-height/2)],axis=2)
    result = -virtual_wrench(F[ids],pos,weights,np.r_[center,-height/2])
    return _local_wrench(result,axis), plan


def _local_wrench(result,axis):
    transverse = np.array([-axis[1],axis[0]])
    return np.r_[axis@result[:2],transverse@result[:2],result[2],
                 axis@result[3:5],transverse@result[3:5],result[5]]


def audit_band_balance(xy,faces,thickness,forces,free_polygon,*,center,axis,width,length,
                       height,raw,actions,contacts):
    """Check both sides of one isolated through-cut at the same physical datum.

    Actions are archived nodal loads at z=0. Contacts are the complete physical
    reaction rows of that variant. A band crossing another load path or support
    cannot be isolated by a single plane. Never adjust RAW using the residual.
    """
    xy,center,axis,A = map(_finite,(xy,center,axis,actions))
    result,plan = _band_transfer(xy,faces,thickness,forces,free_polygon,
                                 center=center,axis=axis,width=width,length=length,height=height)
    if A.shape != (len(xy),6) or np.shape(raw) != (len(faces),3,8) or not contacts:
        raise ValueError('Inventário de forças da banda incompleto.')
    weights = ramp((xy-center)@axis,length,-1)
    across = np.flatnonzero(np.ptp(weights[np.asarray(faces)],axis=1)>1e-10)
    if not np.array_equal(across,plan.ids):
        raise ValueError('O plano atravessa uma segunda região estrutural.')
    soil = _finite([[*r['point'],r['base_z_m']] for r in contacts])
    reactions = _finite([r['reaction_kN'] for r in contacts])
    cells = np.asarray([r['cell'] for r in contacts])
    if (soil.shape!=(len(contacts),3) or reactions.shape!=soil.shape
            or not np.issubdtype(cells.dtype,np.integer) or cells.min()<0 or cells.max()>=len(faces)):
        raise ValueError('Identificação dos contactos inválida.')
    side = ramp((soil[:,:2]-center)@axis,length,-1)
    if (np.any((side>0)&(side<1))
            or np.any(abs(weights[np.asarray(faces)[cells]]-side[:,None])>1e-10)):
        raise ValueError('Contacto na zona de transição da banda.')
    if (np.max(abs(soil[:,2]+np.asarray(thickness)[cells])) > 1e-9
            or np.any(shapely.distance(shapely.polygons(xy[np.asarray(faces)[cells]]),
                                       shapely.points(soil[:,:2])) > 1e-9)):
        raise ValueError('Posição do contacto incompatível com o elemento de base.')
    origin = np.r_[center,-height/2]
    positions = np.column_stack((xy,np.zeros(len(xy))))
    reactions6 = np.column_stack((reactions,np.zeros_like(reactions)))
    checks = []
    for sign,w,g in ((1,weights,side),(-1,1-weights,1-side)):
        top = virtual_wrench(A,positions,w,origin)
        base = virtual_wrench(reactions6,soil,g,origin)
        checks.append(control_volume_balance([sign*result],
            [_local_wrench(top,axis),_local_wrench(base,axis)]))
    raw_vz = float(width*area_resultants(plan,raw)[6])
    return dict(wrench=result,raw_vz_kN=raw_vz,delta_vz_kN=raw_vz-float(result[2]),
                left=checks[0],right=checks[1],equilibrium=all(c['equilibrium'] for c in checks),
                design_eligible=False)


def control_volume_balance(internal,external,*,tol=1e-7):
    """Independent wrenches about the same physical origin and sign.
    Equilibrium is not an EC2 strut/node resistance check.
    """
    I,E=_finite(internal),_finite(external)
    if I.ndim!=2 or E.ndim!=2 or I.shape[1]!=6 or E.shape[1]!=6 or not len(I) or not len(E) or not np.isfinite(tol) or tol<=0: raise ValueError('Volume de controlo inválido.')
    res=I.sum(0)+E.sum(0); limit=tol*np.maximum(1.,np.abs(I).sum(0)+np.abs(E).sum(0)); return dict(residual=res,within=abs(res)<=limit,equilibrium=bool((abs(res)<=limit).all()),strut_nodes_verified=False,design_eligible=False)


def punching_candidate(p,support,results,materials,cover_mm,face_shape,*,hit_sides,conditions_verified=False):
    """Use the existing EC2 catalogue, not a second punching algorithm.
    Opposite or multiple free edges are a residual-transfer problem.
    """
    cls=simplified_class(hit_sides)
    if cls is None: return dict(status='CORTE RESIDUAL / REGIÃO D',design_eligible=False)
    if not conditions_verified: return dict(status='CONDIÇÕES β / MOMENTOS POR DEMONSTRAR',beta=SIMPLIFIED_BETA[cls],design_eligible=False)
    if not results: raise ValueError('Sem combinações de punçoamento.')
    result=propose(p,support,results,materials,cover_mm,face_shape)
    return dict(result,design_eligible=False)


def report_entry(zone,review):
    """Serializable summary for mesh_audit['native_review']; no raw fields copied."""
    if not isinstance(zone,str) or not zone.strip() or review.get('design_eligible') is not False: raise ValueError('Revisão sem âmbito explícito.')
    return dict(zone=zone,rows=review['adopted'],nodal_status=review['nodal_status'],selected_area=review['gauss']['selected_area'],strict_resolution=review['gauss']['strict_resolution'],design_eligible=False)


def report_tables(result):
    entries=result.mesh_audit.get('native_review',[])
    campaign=result.mesh_audit.get('native_campaign')
    if campaign is not None:
        if campaign.get('design_eligible') is not False: raise ValueError('Campanha nativa sem âmbito explícito.')
        yield 'Campanha T3 — âmbito', ['Parâmetro','Valor'], [['Identidade',campaign['identity']],['Contacto OpenSees',campaign.get('contact_method','ASDimplex')],['Variantes resolvidas numericamente',len(campaign['variants'])],['Recuperação',campaign['projection']['method']],['Versão OPSTOOL',campaign['projection']['version']],['Adoção resistente','Não demonstrada']]
        yield 'Campanha T3 — variantes', ['Caso','Estado limite','SHA-256 das ações','Pressão máxima (kPa)','Assentamento máximo (mm)','Resíduo nodal máx.','Resíduo global 6D','Âmbito'], [[v['case'],v['kind'],v['action_sha256'],v['qmax_kPa'],v['wmax_mm'],v['max_nodal_residual'],v['global_residual'],'Aceite numericamente; resistência por demonstrar'] for v in campaign['variants']]
    if not entries: return
    if any(v.get('design_eligible') is not False for v in entries): raise ValueError('Auditoria nativa sem qualificação explícita.')
    yield 'Pós-processamento T3 — diagnóstico', ['Zona','Face','Estado limite','RAW Gauss (kNm/m)','P95 (kNm/m)','P99 (kNm/m)','Distribuído Gauss (kNm/m)','Distribuído nodal (kNm/m)','Distribuído candidato (kNm/m)','Caso RAW','Caso candidato','RAW local (kNm/m)','Área local (m²)','Elemento RAW','Elemento candidato','Chave nodal candidata','Âmbito'], [[v['zone'],r['face'],r['kind'],r['raw'],r['p95'],r['p99'],r['distributed'],r['nodal_distributed'],r['adopted'],r['case_raw'],r['adopted_case'],r['local'],v['selected_area'],r.get('raw_element'),r.get('adopted_element'),r.get('adopted_node_key'),'Triagem; '+v['nodal_status']] for v in entries for r in v['rows']]
    yield 'Pós-processamento T3 — âmbito', ['Zona','Resolução efetiva exigida','Recuperação nodal','Adoção resistente'], [[v['zone'],v['strict_resolution'],v['nodal_status'],'Não demonstrada'] for v in entries]


def audit_joint_volume(xy, faces, thickness, forces, *, actions, contacts, quadrature,
                       center, axis, start, end, transition):
    """Full transverse slab between two smoothed planes, common top at z=0.

    Use only with a complete matching archive. All paths across either plane
    contribute. These are not individual member forces or local stresses.
    """
    xy, h, F, A, c, u = map(_finite, (xy, thickness, forces, actions, center, axis))
    fs = np.asarray(faces)
    if (xy.ndim != 2 or xy.shape[1] != 2 or fs.shape != (len(fs), 3)
            or not len(fs) or fs.dtype.kind not in 'iu' or fs.min() < 0 or fs.max() >= len(xy)
            or h.shape != (len(fs),) or h.min() <= 0 or F.shape != (len(fs), 3, 6)
            or A.shape != (len(xy), 6) or c.shape != (2,) or u.shape != (2,)
            or abs(np.linalg.norm(u)-1) > 1e-9 or not np.isfinite([start,end,transition]).all()
            or transition <= 0 or end-start < transition or not contacts
            or len(contacts) != len(quadrature)):
        raise ValueError('Volume ou inventário inválido.')
    n = len(contacts)
    cells = np.asarray([q[1] for q in quadrature])
    shape = _finite([q[4] for q in quadrature])
    pts = _finite([q[2] for q in quadrature])
    areas = _finite([q[3] for q in quadrature])
    R = _finite([r['reaction_kN'] for r in contacts])
    if (cells.dtype.kind not in 'iu' or cells.min() < 0 or cells.max() >= len(fs)
            or shape.shape != (n,3) or shape.min() < -1e-10 or pts.shape != (n,2)
            or R.shape != (n,3) or areas.min() <= 0
            or not np.array_equal(cells, [r['cell'] for r in contacts])
            or not np.array_equal(pts, [r['point'] for r in contacts])
            or not np.array_equal(areas, [r['area_m2'] for r in contacts])
            or not np.allclose(-h[cells], [r['base_z_m'] for r in contacts], atol=1e-9, rtol=0)
            or np.max(abs(shape.sum(1)-1)) > 1e-10
            or np.max(abs(np.einsum('ij,ijk->ik',shape,xy[fs[cells]])-pts)) > 1e-9):
        raise ValueError('Quadratura incompatível com os contactos.')
    origin = np.r_[c,0.]
    def local(f, p, w):
        return _local_wrench(virtual_wrench(f,p,w,origin),u)

    mid = np.dstack((xy[fs], np.broadcast_to(-h[:,None]/2,fs.shape)))
    d = (xy-c)@u
    def cut(s):
        w = ramp(d-s,transition,-1)
        active = np.ptp(w[fs],axis=1) > 1e-10
        if not active.any() or w.min() > 0 or w.max() < 1:
            raise ValueError('Plano fora da malha.')
        return w, -local(F[active],mid[active],w[fs[active]])

    a, entry = cut(start)
    b, exit_force = cut(end)
    top = local(A,np.c_[xy,np.zeros(len(xy))],b-a)
    # Interpolate virtual motion through the same base T3 as the contact.
    base = mid[cells].copy()
    base[:,:,2] = -h[cells,None]
    nodal = np.zeros((n,3,6))
    nodal[:,:,:3] = shape[:,:,None]*R[:,None,:]
    soil = local(nodal,base,(b-a)[fs[cells]])
    dp = (pts-c)@u
    point = local(np.c_[R,np.zeros_like(R)],np.c_[pts,-h[cells]],
                  ramp(dp-end,transition,-1)-ramp(dp-start,transition,-1))
    check = control_volume_balance([exit_force,-entry],[top,soil])
    return dict(check, entry=entry, exit=exit_force, top=top, soil=soil,
                point_soil=point, point_delta=point-soil)
