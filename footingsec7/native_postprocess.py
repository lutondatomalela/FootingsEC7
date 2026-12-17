"""Native T3 candidate post-processing. No modification of native forces.
Units: m, kN, kNm; section resultants per metre. RAW is always retained.
This module is a development checkpoint, not a normative approval gate.
"""
from dataclasses import dataclass
import numpy as np
import shapely
from scipy.sparse import coo_matrix

FACES = ('x_inf', 'x_sup', 'y_inf', 'y_sup')
KINDS = ('ELU', 'ELS_QP', 'ELS_C', 'ELS_F')


def _finite(x):
    a = np.asarray(x, dtype=float)
    if not np.isfinite(a).all():
        raise ValueError('Campo não finito.')
    return a


def rotate_resultants(v, theta):
    """Rotate native local tensor/vector components into target axes."""
    v = _finite(v); theta = _finite(theta)
    if v.shape[-1] != 8:
        raise ValueError('Oito componentes N/M/V necessárias.')
    c, s = np.cos(theta), np.sin(theta)
    out = np.empty_like(v)
    for i in (0, 3):
        a, b, t = np.moveaxis(v[..., i:i+3], -1, 0)
        out[..., i] = c*c*a+s*s*b+2*c*s*t
        out[..., i+1] = s*s*a+c*c*b-2*c*s*t
        out[..., i+2] = (b-a)*c*s+(c*c-s*s)*t
    out[..., 6] = c*v[..., 6]+s*v[..., 7]
    out[..., 7] = -s*v[..., 6]+c*v[..., 7]
    return out


def wood_armer(v):
    v = _finite(v)
    if v.shape[-1] != 8:
        raise ValueError('Oito componentes N/M/V necessárias.')
    def branch(a, b, t):
        x, y = a+abs(t), b+abs(t)
        lo, hi = x < 0, (y < 0) & (x >= 0)
        return (np.where(lo, 0, np.where(hi, np.maximum(0, a-np.divide(t*t,b,out=np.zeros_like(b),where=hi)),x)),
                np.where(lo, np.maximum(0,b-np.divide(t*t,a,out=np.zeros_like(a),where=lo)),np.where(hi,0,y)))
    a,b,t = np.moveaxis(v[...,3:6],-1,0)
    xi,yi = branch(-a,-b,t); xs,ys = branch(a,b,t)
    return np.stack((xi,xs,yi,ys),axis=-1)


def weighted_stats(values, weights):
    v,w = _finite(values),_finite(weights)
    if v.ndim != 1 or v.shape != w.shape or not len(v) or np.any(v < 0) or np.any(w <= 0):
        raise ValueError('Valores ou áreas inválidos.')
    order = np.argsort(v,kind='stable'); c = np.cumsum(w[order]); area = c[-1]
    q = lambda p: float(v[order[min(np.searchsorted(c,p*area),len(v)-1)]])
    raw,p95,p99 = float(v.max()),q(.95),q(.99)
    ratio = lambda p: raw/p if p>1e-9 else (999. if raw>1e-9 else 1.)
    return dict(raw=raw,p95=p95,p99=p99,r95=ratio(p95),r99=ratio(p99),
                f90=float(w[v>=.9*raw-1e-9].sum()/area) if raw>1e-9 else 0.,
                area=float(area),effective=float(area**2/(w@w)),max_fraction=float(w.max()/area))


def peak_envelope(values,weights,cases,kinds,*,strict_resolution=True):
    """Separate ELU-derived local cells; reuse the mask for every limit state.
    No cut of forces: max(distributed,local)==RAW. All four faces share mask.
    strict_resolution adds the existing fixed-P99 effective-area safeguard.
    """
    a,w = _finite(values),_finite(weights); cases,kinds = tuple(cases),tuple(kinds)
    if a.ndim!=3 or a.shape!=(len(cases),len(w),4) or len(kinds)!=len(cases) or len(set(zip(cases,kinds)))!=len(cases) or not set(kinds)<=set(KINDS) or np.any(a<0):
        raise ValueError('Inventário ou campo de momentos inválido.')
    elu=np.flatnonzero(np.asarray(kinds)=='ELU')
    if not len(elu): raise ValueError('Sem ELU; não qualificar P99.')
    env=a[elu].max(0); mask=np.zeros(len(w),bool); flags=[]
    for f in range(4):
        s=weighted_stats(env[:,f],w)
        resolution=len(w)>=100 and (not strict_resolution or (s['effective']>=100-1e-8 and s['max_fraction']<=.01+1e-10))
        eligible=resolution and s['raw']>1e-6 and s['r95']>1.5 and s['r99']>=1.2 and s['f90']<=.01+1e-12
        flags.append(bool(eligible))
        if eligible: mask |= env[:,f]>s['p99']+max(1e-9,1e-9*abs(s['p99']))
    rejected=bool(mask.all() or w[mask].sum()>.05*w.sum()+1e-10*w.sum())
    if rejected: mask[:]=False
    rows=[]; per_case=[]
    for kind in KINDS:
        ids=np.flatnonzero(np.asarray(kinds)==kind)
        if not len(ids): continue
        for f,face in enumerate(FACES):
            v=a[ids,:,f]; s=weighted_stats(v.max(0),w); keep=np.flatnonzero(~mask)
            i,j=np.unravel_index(v.argmax(),v.shape); k,l=np.unravel_index(v[:,keep].argmax(),(len(ids),len(keep)))
            dist=float(v[k,keep[l]]); local=float(v[:,mask].max()) if mask.any() else None
            if not np.isclose(max(dist,local or 0.),s['raw'],rtol=1e-12,atol=1e-9): raise ValueError('Partição RAW incoerente.')
            rows.append(dict(kind=kind,face=face,**s,distributed=dist,local=local,case_raw=cases[ids[i]],raw_cell=int(j),case_distributed=cases[ids[k]],distributed_cell=int(keep[l])))
            for i0 in ids:
                x=a[i0,:,f]; per_case.append(dict(case=cases[i0],kind=kind,face=face,**weighted_stats(x,w),distributed=float(x[~mask].max()),local=float(x[mask].max()) if mask.any() else None))
    return dict(mask=mask,rows=rows,per_case=per_case,eligible=flags,rejected=rejected,selected_area=float(w[mask].sum()),strict_resolution=bool(strict_resolution),design_eligible=False)


def projection_audit(project):
    """Audit the supplied OPSTOOL callable, not a copied implementation."""
    G=(1-np.eye(3))/2; out={}
    for method in ('average','copy','extrapolate'):
        W=_finite(project(method,np.eye(3)))
        if W.shape!=(3,3): raise ValueError('Projeção T3 incompatível.')
        out[method]=dict(constant=float(abs(W.sum(1)-1).max()),affine=float(abs(W@G-np.eye(3)).max()),integral=float(abs(W.mean(0)-1/3).max()))
    return out


def opstool_projection():
    """Optional dependency; absence is explicit. No vendoring GPL code."""
    try:
        from opstool.utils.ele_shape_func import get_shell_gp2node_func
    except ImportError as exc:
        raise RuntimeError('OPSTOOL indisponível: recuperação nodal não executada.') from exc
    project=get_shell_gp2node_func('tri',3,3)
    if project is None: raise RuntimeError('OPSTOOL sem projeção ASDShellT3/3GP.')
    audit=projection_audit(project)
    if max(audit['average']['constant'],audit['average']['integral'])>1e-10:
        raise RuntimeError('OPSTOOL average não qualificado.')
    return project,audit


@dataclass(frozen=True)
class ZonePlan:
    ids: np.ndarray
    area: np.ndarray
    angles: np.ndarray
    mass: np.ndarray
    node_keys: np.ndarray
    lump: object
    theta: float


def zone_plan(xy,faces,thickness,polygon,*,theta=0.,material_ids=None):
    """Exact clipped T3 areas and barycentric lumped nodal masses.
    Separate physical zones, materials and thicknesses; axes in radians.
    """
    xy,th=_finite(xy),_finite(thickness); fs=np.asarray(faces)
    if xy.ndim!=2 or xy.shape[1]!=2 or fs.ndim!=2 or fs.shape[1]!=3 or not np.issubdtype(fs.dtype,np.integer) or th.shape!=(len(fs),) or not len(fs) or np.any(fs<0) or np.any(fs>=len(xy)) or np.any(th<=0) or not np.isfinite(theta): raise ValueError('Malha T3 inválida.')
    if polygon.geom_type not in ('Polygon','MultiPolygon') or not polygon.is_valid or polygon.is_empty or polygon.area<=0: raise ValueError('Zona física inválida.')
    tri=xy[fs]; e=tri[:,1]-tri[:,0]; f=tri[:,2]-tri[:,0]; det=e[:,0]*f[:,1]-e[:,1]*f[:,0]
    if np.any(det<=1e-14): raise ValueError('T3 degenerado ou não orientado CCW.')
    cells = shapely.polygons(tri)
    tol = max(1e-8, 1e-8 * polygon.area)
    # Nearly coincident oblique edges can collapse a full T3 to a MultiPoint
    # in floating precision. Retry the overlay only, never change the FE mesh.
    # Both attempts must pass the same area, union and actual coverage checks.
    for grid in (None, 1e-12):
        clip = shapely.intersection(cells, polygon, grid_size=grid)
        areas = shapely.area(clip)
        ids = np.flatnonzero(areas > 1e-12)
        area = areas[ids]
        if not len(ids) or abs(area.sum() - polygon.area) > tol:
            continue
        covered = shapely.union_all(clip[ids])
        if abs(area.sum() - covered.area) <= tol and polygon.difference(covered).area <= tol:
            break
    else:
        raise ValueError('Cobertura física incompleta ou sobreposta.')
    cen=shapely.get_coordinates(shapely.centroid(clip[ids])); uv=np.linalg.solve(np.stack([e[ids],f[ids]],axis=-1),(cen-tri[ids,0])[...,None]).squeeze(-1)
    bw=np.c_[1-uv.sum(1),uv]*area[:,None]
    if bw.min()<-1e-9: raise ValueError('Pesos baricêntricos negativos.')
    bw=np.maximum(bw,0.); mat=np.zeros(len(fs),int) if material_ids is None else np.asarray(material_ids)
    if mat.shape!=(len(fs),): raise ValueError('Inventário de materiais inválido.')
    _,mi=np.unique(mat,return_inverse=True); _,ti=np.unique(th,return_inverse=True)
    keys=np.c_[fs[ids].ravel(),np.repeat(ti[ids],3),np.repeat(mi[ids],3)]
    unique,idx=np.unique(keys,axis=0,return_inverse=True); mass=np.bincount(idx,weights=bw.ravel()); lump=coo_matrix((bw.ravel(),(idx,np.arange(len(idx)))),shape=(len(unique),len(idx))).tocsr()
    if mass.min()<=0 or abs(mass.sum()-polygon.area)>max(1e-8,1e-8*polygon.area): raise ValueError('Massa nodal incoerente.')
    return ZonePlan(ids,area,np.arctan2(e[ids,1],e[ids,0]),mass,unique,lump,float(theta))


def native_fields(result,faces):
    """Read the exact contract of solve_base_contact_batch, without MEF replay."""
    fs=np.asarray(faces); rows=result.get('element_fields',[])
    if result.get('policy')!='NATIVE_BASE_CONTACT_DEV43' or result.get('alignment')!='common_top' or len(rows)!=len(fs): raise ValueError('Campo nativo ou alinhamento incompatível.')
    for i,r in enumerate(rows):
        if r['element']!=i+1 or not np.array_equal(r['nodes'],fs[i]): raise ValueError('Identidade dos elementos alterada.')
    raw=_finite([r['raw_local_section_resultants'] for r in rows]); force=_finite([r['global_nodal_forces'] for r in rows])
    if raw.shape!=(len(fs),3,8) or force.shape!=(len(fs),3,6): raise ValueError('Campo nativo incompleto.')
    return raw,force


def review_zone_cases(plan,fields,cases,kinds,*,project=None,strict_resolution=True,
                      max_working_bytes=None):
    """Consume one native field at a time; keep only WA arrays for this zone.

    ``fields`` yields full native (element,3,8) arrays, possibly memory mapped.
    Raw fields remain in the caller's archive. The optional budget bounds a
    conservative numerical-array estimate, not the solver/process RSS.
    The complete ordered case inventory is mandatory; no partial envelope.
    """
    cases,kinds=tuple(cases),tuple(kinds)
    nc,ne,nn=len(cases),len(plan.ids),len(plan.mass)
    if not nc or len(kinds)!=nc or len(set(zip(cases,kinds)))!=nc or not set(kinds)<=set(KINDS) or 'ELU' not in kinds:
        raise ValueError('Inventário de variantes inválido.')
    # WA retained arrays and scratch during rotation, projection and envelope.
    # Scratch includes advanced indexing and copies during peak_envelope.
    nwork=nn if project is not None else 0
    estimate=8*(16*nc*(ne+nwork)+192*ne+64*nwork)
    if max_working_bytes is not None:
        if type(max_working_bytes) is not int or max_working_bytes<=0:
            raise ValueError('Orçamento de pós-processamento inválido.')
        if estimate>max_working_bytes:
            raise MemoryError(f'Pós-processamento T3: estimativa {estimate} bytes supera orçamento {max_working_bytes}.')
    cell=np.empty((nc,ne,4)); nodal_values=None; audit=None; W=None
    if project is not None:
        audit=projection_audit(project)
        if max(audit['average']['constant'],audit['average']['integral'])>1e-10:
            raise ValueError('Projeção média não qualificada.')
        W=_finite(project('average',np.eye(3))); nodal_values=np.empty((nc,nn,4))
        weights=np.asarray(plan.lump.sum(0)).ravel()
    count=0
    for i,raw in enumerate(fields):
        if i>=nc: raise ValueError('Inventário de variantes excedido.')
        raw=np.asarray(raw)
        if raw.ndim!=3 or raw.shape[1:]!=(3,8) or plan.ids.max()>=raw.shape[0]:
            raise ValueError('Campo T3 inválido.')
        local=rotate_resultants(raw[plan.ids],(plan.theta-plan.angles)[:,None]); cell[i]=wood_armer(local).max(1)
        if W is not None:
            mapped=np.einsum('ng,egf->enf',W,local).reshape(-1,8)
            vals=(plan.lump@mapped)/plan.mass[:,None]
            err=float(abs(plan.mass@vals-weights@mapped).max())
            if err>1e-7*max(1.,float(abs(mapped).max())*plan.area.sum()):
                raise ValueError('Integral nodal incoerente.')
            nodal_values[i]=wood_armer(vals)
        count+=1
    if count!=nc: raise ValueError('Inventário de variantes incompleto.')
    gauss=peak_envelope(cell,plan.area,cases,kinds,strict_resolution=strict_resolution)
    nodal=peak_envelope(nodal_values,plan.mass,cases,kinds,strict_resolution=strict_resolution) if nodal_values is not None else None
    adopted=[]; other={(r['kind'],r['face']):r for r in nodal['rows']} if nodal else {}
    for r in gauss['rows']:
        n=other.get((r['kind'],r['face'])); d=n is not None and n['distributed']>r['distributed']
        # Element tags are one based, matching the native solver. Nodal keys
        # contain zero-based mesh node, thickness group and material group.
        adopted.append(dict(**r,raw_element=int(plan.ids[r['raw_cell']])+1,
            distributed_element=int(plan.ids[r['distributed_cell']])+1,
            adopted=n['distributed'] if d else r['distributed'],
            adopted_case=n['case_distributed'] if d else r['case_distributed'],
            source='OPSTOOL average' if d else 'Gauss',
            adopted_element=None if d else int(plan.ids[r['distributed_cell']])+1,
            adopted_node_key=plan.node_keys[n['distributed_cell']].tolist() if d else None,
            nodal_distributed=n['distributed'] if n else None))
    return dict(gauss=gauss,nodal=nodal,projection=audit,adopted=adopted,
        nodal_status='DIAGNÓSTICO' if nodal else 'NÃO EXECUTADO — RAW/P99 Gauss',
        working_array_estimate_bytes=estimate,design_eligible=False)


def review_zone(plan,raw,cases,kinds,*,project=None,strict_resolution=True):
    """Compatibility wrapper for an in-memory field; same numerical policy."""
    raw=_finite(raw)
    if raw.ndim!=4 or raw.shape[2:]!=(3,8) or plan.ids.max()>=raw.shape[1]:
        raise ValueError('Campo T3 inválido.')
    return review_zone_cases(plan,raw,cases,kinds,project=project,strict_resolution=strict_resolution)

def virtual_wrench(forces,positions,weights,origin):
    """Weighted native nodal virtual work in a common 6D reference.
    Caller must qualify the physical free strip and use actual elevations.
    """
    f,p,w,o=map(_finite,(forces,positions,weights,origin))
    if f.shape[-1]!=6 or p.shape!=f.shape[:-1]+(3,) or w.shape!=f.shape[:-1] or o.shape!=(3,) or np.any(w<0) or np.any(w>1): raise ValueError('Geometria/forças virtuais inválidas.')
    q=p-o; F=f[...,:3]; M=f[...,3:]+np.cross(q,F); return np.sum(w[...,None]*np.concatenate((F,M),axis=-1).reshape(f.shape),axis=tuple(range(w.ndim)))


def convergence_three(coarse,medium,fine,*,tol=.05,floor=.01):
    a,b,c=map(_finite,(coarse,medium,fine))
    if a.shape!=b.shape or b.shape!=c.shape or not a.size or not np.isfinite([tol,floor]).all() or tol<=0 or floor<=0: raise ValueError('Comparação de malhas inválida.')
    within=lambda x,y: abs(x-y)<=tol*np.maximum(np.maximum(abs(x),abs(y)),floor)
    first,second=within(a,b),within(b,c)
    return dict(first=first,second=second,both=first&second,all_pass=bool((first&second).all()),design_eligible=False)
