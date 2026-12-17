"""Development gate 4A: OpenSeesPy block2D Q4 geometry adapter.

Only rectangular and orthogonal polygon domains with physical Cartesian
macroblocks are presently supported. No legacy fallback, no triangulation in
Python. Native blocks are generated in a scratch domain and recovered through
getNodeTags/nodeCoord/getEleTags/eleNodes. Stitching identical physical macro
boundary nodes is necessary because block2D creates a separate tag range.
Soil quadrature and independent checks remain application responsibilities.
Not qualified for design; this is a raw-analysis validation path only.
"""
from collections import Counter, defaultdict
from math import ceil, cos, sin, radians, hypot
import hashlib
import numpy as np
from shapely.geometry import Polygon, Point, LineString, box
from shapely.ops import unary_union
from .foundation_network import NetworkError
from .network_footprint import footprint_vertices, footprint_area, footprint_centroid
from .network_adaptive_mesh import tributaries, shape  # integration, NOT generation
from .opensees_runtime import OPENSEES_LOCK, load_opensees

ENGINE='OPENSEES_BLOCK2D_Q4_DEV35_1'


def _stations(values):
    out=[]
    for x in sorted(values):
        if not out or x-out[-1]>1e-8:out.append(float(x))
    if any(b-a<.01-1e-8 for a,b in zip(out,out[1:])):
        raise NetworkError('OpenSees nativo: estações físicas separadas por menos de 10 mm; macroblocos não qualificados.')
    return out


def _plan(p, positions, nx,ny, cx=(),cy=()):
    pts=footprint_vertices(p.footprint_local,p.B,p.L)
    if pts is None:pts=((-p.B/2,-p.L/2),(p.B/2,-p.L/2),(p.B/2,p.L/2),(-p.B/2,p.L/2))
    if any(abs(a[0]-b[0])>1e-8 and abs(a[1]-b[1])>1e-8 for a,b in zip(pts,pts[1:]+pts[:1])):
        raise NetworkError(f'{p.name}: OpenSees nativo Q4: contorno oblíquo não qualificado; nenhum fallback.')
    poly=Polygon(pts)
    if not poly.is_valid or poly.interiors or poly.area<=0:raise NetworkError(f'{p.name}: domínio inválido.')
    anchor=(0.,0.) if poly.covers(Point(0,0)) else tuple(poly.representative_point().coords[0])
    anchors=[anchor,*[v[2:] for v in positions]]
    if any(not poly.buffer(1e-8).covers(Point(a)) for a in anchors):raise NetworkError(f'{p.name}: ligação fora do domínio.')
    xs=_stations([a[0] for a in pts]+[a[0] for a in anchors]+list(cx))
    ys=_stations([a[1] for a in pts]+[a[1] for a in anchors]+list(cy))
    blocks=[]
    for x0,x1 in zip(xs,xs[1:]):
        for y0,y1 in zip(ys,ys[1:]):
            b=box(x0,y0,x1,y1)
            if not poly.covers(b.representative_point()):continue
            if b.difference(poly).area>1e-9:raise NetworkError(f'{p.name}: macrobloco fora do domínio.')
            # Equal subdivisions along shared macroblock edges by construction.
            n=max(1,ceil((x1-x0)*nx/p.B-1e-10));m=max(1,ceil((y1-y0)*ny/p.L-1e-10))
            blocks.append((x0,y0,x1,y1,n,m))
    if not blocks or abs(sum((x1-x0)*(y1-y0) for x0,y0,x1,y1,_,_ in blocks)-poly.area)>max(1e-8,poly.area*1e-8):
        raise NetworkError(f'{p.name}: partição física incompleta.')
    return poly,anchor,blocks


def _native_plate(ops,p,plan,max_nodes):
    poly,anchor,blocks=plan
    # Bound native allocation BEFORE invoking the engine. Conservative count
    # includes separate native nodes along boundaries prior to stitching.
    raw_count=sum((n+1)*(m+1) for *_,n,m in blocks)
    if raw_count>max_nodes:raise NetworkError(f'{p.name}: orçamento nativo excedido ({raw_count}>{max_nodes} nós brutos).')
    ops.wipe();ops.model('basic','-ndm',3,'-ndf',6)
    ops.section('ElasticMembranePlateSection',1,p.Ecm_MPa*1000,p.nu,p.h,0.)
    node_tag=ele_tag=1
    for x0,y0,x1,y1,n,m in blocks:
        ops.block2D(n,m,node_tag,ele_tag,'ShellMITC4',1,
                    1,x0,y0,0.,2,x1,y0,0.,3,x1,y1,0.,4,x0,y1,0.)
        node_tag+=(n+1)*(m+1);ele_tag+=n*m
    raw_nodes=sorted(ops.getNodeTags());raw_elements=sorted(ops.getEleTags())
    if len(raw_nodes)!=raw_count or len(raw_elements)!=ele_tag-1:raise NetworkError(f'{p.name}: população nativa incompleta.')
    points=[];index={};mapping={}
    for t in raw_nodes:
        x,y,z=map(float,ops.nodeCoord(t));key=(round(x,9),round(y,9))
        if abs(z)>1e-9 or not np.isfinite([x,y,z]).all():raise NetworkError('OpenSees nativo: coordenadas inválidas.')
        if key not in index:index[key]=len(points);points.append((x,y))
        else:
            if hypot(x-points[index[key]][0],y-points[index[key]][1])>2e-9:raise NetworkError('Colisão de coordenadas no adaptador nativo.')
        mapping[t]=index[key]
    faces=[];cells=[];weights=np.zeros(len(points));min_jac=float('inf');max_aspect=0.
    for e in raw_elements:
        ids=tuple(mapping[t] for t in ops.eleNodes(e))
        if len(ids)!=4 or len(set(ids))!=4:raise NetworkError('OpenSees nativo: conectividade Q4 inválida.')
        xy=np.asarray([points[t] for t in ids]);cell=Polygon(xy)
        if not cell.is_valid or cell.area<=1e-8:raise NetworkError('OpenSees nativo: célula degenerada.')
        for u,v in ((0,0),(1,0),(1,1),(0,1),(.5,.5)):
            J=xy.T@shape(u,v)[1];det=float(np.linalg.det(J));s=np.linalg.svd(J,compute_uv=False)
            if det<=1e-9 or s[-1]<=0:raise NetworkError('OpenSees nativo: Jacobiano não positivo.')
            min_jac=min(min_jac,det);max_aspect=max(max_aspect,float(s[0]/s[-1]))
        # Reject severe shape distortion; threshold is a provisional numerical
        # gate, not a normative limit or a claim of mesh convergence.
        if max_aspect>25:raise NetworkError(f'{p.name}: macrobloco nativo com razão de Jacobiano >25 ({max_aspect:.3g}).')
        faces.append(ids);cells.append(cell);weights[list(ids)]+=tributaries(xy)
    tol=max(1e-8,poly.area*1e-8);union=unary_union(cells)
    area_error=union.symmetric_difference(poly).area;overlap=sum(c.area for c in cells)-union.area
    if area_error>tol or overlap>tol or abs(sum(weights)-poly.area)>tol or min(weights)<=0:
        raise NetworkError(f'{p.name}: cobertura, sobreposição ou integração de área inválida.')
    edges=Counter(tuple(sorted((a,b))) for ids in faces for a,b in zip(ids,ids[1:]+ids[:1]));boundary=poly.boundary.buffer(1e-8)
    if any(n not in (1,2) for n in edges.values()) or any(LineString([points[a],points[b]]).difference(boundary).length>1e-7 for (a,b),n in edges.items() if n==1):
        raise NetworkError(f'{p.name}: interface interna não conforme.')
    moments=np.asarray(points).T@weights
    if max(abs(moments-np.array([poly.centroid.x,poly.centroid.y])*poly.area))>max(1e-7,poly.area*1e-8):raise NetworkError(f'{p.name}: primeiro momento da área não conservado.')
    def lookup(x,y):
        q=index.get((round(x,9),round(y,9)))
        if q is None:
            near=[i for i,(a,b) in enumerate(points) if hypot(x-a,y-b)<1e-8]
            if len(near)!=1:raise NetworkError(f'{p.name}: âncora física sem nó nativo único.')
            q=near[0]
        return q
    return points,faces,weights,lookup(*anchor),lookup,dict(native_nodes=len(raw_nodes),nodes=len(points),elements=len(faces),blocks=len(blocks),area_m2=poly.area,coverage_error_m2=area_error,overlap_m2=overlap,min_jacobian=min_jac,max_jacobian_condition=max_aspect,design_eligible=False)


def select_native_mesh(pads,nx,ny,beams,*,max_nodes=15000,conforming_cut_x_m=(),conforming_cut_y_m=(),continuity_pairs=(),strip_specs_by_pad=None):
    """Explicit scratch-domain meshing, never a fallback to the legacy path."""
    from .network_opensees3d import _Node
    if type(max_nodes) is not int or not 1<=max_nodes<=60000:raise NetworkError('Orçamento nativo: inteiro 1–60000.')
    if strip_specs_by_pad:raise NetworkError('Faixas conformes ainda não qualificadas no motor nativo.')
    if continuity_pairs:raise NetworkError('Interfaces entre placas distintas ainda não qualificadas no motor nativo; união de macroblocos internos não equivale a esta ligação.')
    connections=defaultdict(list);pad_index={p.name:k for k,p in enumerate(pads)}
    for i,b in enumerate(beams):
        if b.start_node:
            for name,side,x,y in ((b.start,'A',b.start_x,b.start_y),(b.end,'B',b.end_x,b.end_y)):
                p=pads[pad_index[name]];c,s=cos(radians(p.angle_deg)),sin(radians(p.angle_deg));dx,dy=x-p.x,y-p.y
                connections[name].append((i,side,c*dx+s*dy,-s*dx+c*dy))
    plans=[]
    for p in pads:
        if (conforming_cut_x_m or conforming_cut_y_m) and abs(p.angle_deg)>1e-8:raise NetworkError('Cortes globais em placa rodada não qualificados.')
        plans.append(_plan(p,connections[p.name],nx,ny,[x-p.x for x in conforming_cut_x_m if abs(x-p.x)<p.B/2-1e-8],[y-p.y for y in conforming_cut_y_m if abs(y-p.y)<p.L/2-1e-8]))
    budget=sum(sum((n+1)*(m+1) for *_,n,m in plan[2]) for plan in plans)
    if budget>max_nodes:raise NetworkError(f'Orçamento nativo excedido antes da geração: {budget}>{max_nodes} nós brutos.')
    nodes=[];quads=[];centers=[];junctions={};per_pad={}
    ops=load_opensees()
    if str(ops.version())!='3.8.0':raise NetworkError('Motor nativo: versão ainda não ensaiada.')
    with OPENSEES_LOCK:
        try:
            for k,(p,plan) in enumerate(zip(pads,plans)):
                pts,faces,areas,center,lookup,audit=_native_plate(ops,p,plan,max_nodes)
                base=len(nodes)+1;c,s=cos(radians(p.angle_deg)),sin(radians(p.angle_deg))
                nodes.extend(_Node(base+i,p.x+c*x-s*y,p.y+s*x+c*y,float(areas[i]),k) for i,(x,y) in enumerate(pts))
                quads.extend((k,*(base+t for t in f)) for f in faces)
                centers.append(base+center)
                for i,side,x,y in connections[p.name]:junctions[i,side]=base+lookup(x,y)
                per_pad[p.name]=audit
        finally:ops.wipe()
    for i,b in enumerate(beams):
        if not b.start_node:junctions[i,'A']=centers[pad_index[b.start]];junctions[i,'B']=centers[pad_index[b.end]]
    return (nodes,quads,centers,junctions),dict(generator=ENGINE,formulation='ShellMITC4',requested=[nx,ny],used=[nx,ny],automatic=False,recovered=False,attempts=[dict(status='ACEITE GEOMETRICAMENTE',nodes=len(nodes),elements=len(quads))],native_budget=max_nodes,native_raw_node_budget=budget,per_pad=per_pad,design_eligible=False,scope='Gate 4A — apenas malha Q4 nativa; não qualificação física nem autorização resistente.')

TRI_ENGINE='OPENSEES_LINE_TRI_2D_ASDSHELLT3_DEV37_1'
MIXED_ENGINE='OPENSEES_NATIVE_Q4_T3_2D_DEV37_1'


def _tri_domain(p,positions,h):
    """Prepare only physical boundary lines and exact anchor points; no cells."""
    from shapely.geometry.polygon import orient
    from math import isfinite,dist
    if not isfinite(h) or h<=0:raise NetworkError('OpenSees nativo T3: passo inválido.')
    raw=footprint_vertices(p.footprint_local,p.B,p.L) or ((-p.B/2,-p.L/2),(p.B/2,-p.L/2),(p.B/2,p.L/2),(-p.B/2,p.L/2))
    poly=orient(Polygon(raw),1.);pts=list(poly.exterior.coords)[:-1]
    anchor=(0.,0.) if poly.covers(Point(0,0)) else tuple(poly.representative_point().coords[0])
    anchors=[]
    for q in [anchor,*[v[2:] for v in positions]]:
        if not poly.buffer(1e-8).covers(Point(q)):raise NetworkError(f'{p.name}: âncora física fora do domínio.')
        if not any(dist(a,q)<1e-8 for a in anchors):anchors.append(tuple(q))
    # Distinct physical points are never snapped or silently moved.
    if any(1e-8<dist(a,b)<.01 for i,a in enumerate(anchors) for b in anchors[i+1:]):raise NetworkError(f'{p.name}: âncoras físicas distintas a menos de 10 mm.')
    ring=[]
    for a,b in zip(pts,pts[1:]+pts[:1]):
        seg=LineString([a,b]);inter=sorted((seg.project(Point(q)),q) for q in anchors if seg.distance(Point(q))<1e-8 and dist(q,a)>1e-8 and dist(q,b)>1e-8)
        ring.extend([a]+[q for _,q in inter])
    # Geometric stations on native line boundaries adjacent to short edges.
    # This grades native line meshes; no user-side triangulation.
    original=ring;ring=[]
    for i,(a,b) in enumerate(zip(original,original[1:]+original[:1])):
        L=dist(a,b);prev=dist(original[i-1],a);nex=dist(b,original[(i+2)%len(original)])
        if min(L,prev,nex)<1e-8:raise NetworkError(f'{p.name}: aresta degenerada.')
        stations={0.}
        for sign,near in ((1,prev),(-1,nex)):
            d=min(h,near)
            while d<min(h,L/2):
                stations.add(d/L if sign==1 else 1-d/L);d*=2
        for t in sorted(stations):ring.append(tuple((1-t)*np.asarray(a)+t*np.asarray(b)))
    inner=[q for q in anchors if min(dist(q,a) for a in ring)>1e-8]
    steps=[min(h,dist(a,b)/2) for a,b in zip(ring,ring[1:]+ring[:1])]
    if min(steps)<1e-8:raise NetworkError(f'{p.name}: linha nativa degenerada.')
    # Native mesher can exceed estimates. Conservative preflight bound is not
    # a hard bound on its internal memory; check actual population again after.
    estimated=int(ceil(3*poly.area/h**2+sum(ceil(dist(a,b)/s)+1 for a,b,s in zip(ring,ring[1:]+ring[:1],steps))+len(inner)+100))
    return poly,anchor,ring,inner,steps,estimated


def _native_tri_plate(ops,p,plan,h,max_nodes):
    poly,anchor,ring,inner,steps,estimated=plan
    if estimated>max_nodes:raise NetworkError(f'{p.name}: orçamento preventivo T3 excedido ({estimated}>{max_nodes}).')
    # Geometry only: native planar meshing avoids the 3D TriMesh plane
    # basis constructed from potentially collinear boundary nodes.
    ops.wipe();ops.model('basic','-ndm',2,'-ndf',2)
    ops.nDMaterial('ElasticIsotropic',1,p.Ecm_MPa*1000,p.nu)
    allp=ring+inner;nl=len(ring)
    for i,(x,y) in enumerate(allp,1):ops.node(i,x,y)
    tags=[]
    for i,step in enumerate(steps):
        tag=100+i;tags.append(tag);ops.mesh('line',tag,2,i+1,(i+1)%nl+1,0,2,step)
    for i in range(len(inner)):
        tag=100+nl+i;tags.append(tag);ops.mesh('line',tag,1,nl+i+1,0,2,h)
    # tri31 is a temporary connectivity carrier. No temporary stiffness
    # or material response is used in the actual 3D ASDShellT3 analysis.
    ops.mesh('tri',100+len(tags),len(tags),*tags,0,2,h,'tri31',p.h,'PlaneStress',1)
    result=_recover_native_tri_domain(ops,p,poly,anchor,allp,h,max_nodes,estimated)
    result[-1].update(scratch_ndm=2,scratch_element='tri31')
    return result

def _recover_native_tri_domain(ops,p,poly,anchor,allp,h,max_nodes,estimated):
    """Recover and independently audit native T3 geometry, without remeshing."""
    rt=sorted(ops.getNodeTags());et=sorted(ops.getEleTags())
    if not rt or not et:raise NetworkError(f'{p.name}: mesh tri devolveu zero elementos; sem fallback.')
    if len(rt)>max_nodes:raise NetworkError(f'{p.name}: população nativa excedeu orçamento.')
    xy=np.asarray([ops.nodeCoord(t)[:2] for t in rt],float);remap={t:i for i,t in enumerate(rt)}
    if not np.isfinite(xy).all() or len({tuple(np.round(a,9)) for a in xy})!=len(xy):raise NetworkError(f'{p.name}: coordenadas nativas inválidas/duplicadas.')
    faces=[];cells=[];weights=np.zeros(len(rt));clockwise=0;min_angle=180.;max_cond=0.;min_area=float('inf');worst_angle_cell=None;worst_condition_cell=None
    for e in et:
        f=[remap[t] for t in ops.eleNodes(e)]
        if len(f)!=3 or len(set(f))!=3:raise NetworkError('T3: conectividade inválida.')
        a,b,c=xy[f];J=np.column_stack([b-a,c-a]);det=float(np.linalg.det(J))
        if abs(det)<=2e-10:raise NetworkError(f'{p.name}: triângulo degenerado.')
        if det<0:f[1],f[2]=f[2],f[1];clockwise+=1;a,b,c=xy[f];J=np.column_stack([b-a,c-a]);det=-det
        cond=float(np.linalg.cond(J))
        if cond>max_cond:max_cond=cond;worst_condition_cell=xy[f].tolist()
        ls=[np.linalg.norm(b-a),np.linalg.norm(c-b),np.linalg.norm(a-c)]
        angle=min(float(np.degrees(np.arccos(np.clip((ls[(i+1)%3]**2+ls[(i+2)%3]**2-ls[i]**2)/(2*ls[(i+1)%3]*ls[(i+2)%3]),-1,1)))) for i in range(3))
        if angle<min_angle:min_angle=angle;worst_angle_cell=xy[f].tolist()
        ar=det/2;min_area=min(min_area,ar);weights[f]+=ar/3;faces.append(tuple(f));cells.append(Polygon(xy[f]))
    # Declared a priori numerical qualification screen, not an EC2 criterion.
    if min_angle<10 or max_cond>25:raise NetworkError(f'{p.name}: qualidade T3 insuficiente (ângulo mínimo {min_angle:.3f}°, cond. {max_cond:.3f}; triângulo ângulo={worst_angle_cell}; triângulo condição={worst_condition_cell}).')
    tol=max(1e-8,poly.area*1e-8);u=unary_union(cells);err=u.symmetric_difference(poly).area;overlap=sum(c.area for c in cells)-u.area
    if err>tol or overlap>tol or min(weights)<=0 or abs(sum(weights)-poly.area)>tol:raise NetworkError(f'{p.name}: T3 sem cobertura integral/nós livres/sobreposição.')
    edges=Counter(tuple(sorted((a,b))) for ids in faces for a,b in zip(ids,ids[1:]+ids[:1]));bd=poly.boundary.buffer(1e-8)
    if any(n not in (1,2) for n in edges.values()) or any(LineString(xy[list(e)]).difference(bd).length>1e-7 for e,n in edges.items() if n==1):raise NetworkError(f'{p.name}: T3 não conforme.')
    if max(abs(xy.T@weights-poly.area*np.asarray(poly.centroid.coords[0])))>max(1e-7,poly.area*1e-8):raise NetworkError(f'{p.name}: T3 momento da área inválido.')
    def lookup(x,y):
        a=np.flatnonzero(np.linalg.norm(xy-[x,y],axis=1)<1e-8)
        if len(a)!=1:raise NetworkError(f'{p.name}: âncora T3 sem nó nativo único.')
        return int(a[0])
    for q in allp:lookup(*q)
    return xy.tolist(),faces,weights,lookup(*anchor),lookup,dict(generator=TRI_ENGINE,formulation='ASDShellT3',nodes=len(rt),elements=len(et),estimated_node_budget=estimated,step_m=h,orientation_reversed=clockwise,area_m2=poly.area,coverage_error_m2=err,overlap_m2=overlap,min_area_m2=min_area,min_angle_deg=min_angle,max_jacobian_condition=max_cond,design_eligible=False)


def select_native_mixed(pads,nx,ny,beams,*,max_nodes=15000,triangle_step_m=.4,diagnostic_conforming_planes=None,diagnostic_feature_factors=None,diagnostic_pad_resolution=None,diagnostic_joint_points=None):
    """Deterministic preselection by topology; never fall back on mesh errors.
    Q4 for orthogonal domains with separated anchor stations; otherwise T3.
    Distinct formulation is explicit, never equivalent to pure Q4 validation.
    """
    from .network_opensees3d import _Node
    from .network_polygon_mesh import is_oblique
    if type(max_nodes) is not int or not 1<=max_nodes<=60000:raise NetworkError('Orçamento nativo: inteiro 1–60000.')
    if not np.isfinite(triangle_step_m) or not .025<=triangle_step_m<=2.:raise NetworkError('Passo nativo T3: 0.025–2 m.')
    if any(b.internal_rib for b in beams):raise NetworkError('Motor misto: nervuras internas não qualificadas.')
    by={p.name:p for p in pads};pi={p.name:i for i,p in enumerate(pads)};connections=defaultdict(list)
    for i,b in enumerate(beams):
        if b.start_node:
            for name,side,x,y in ((b.start,'A',b.start_x,b.start_y),(b.end,'B',b.end_x,b.end_y)):
                p=by[name];c,s=cos(radians(p.angle_deg)),sin(radians(p.angle_deg));dx,dy=x-p.x,y-p.y;connections[name].append((i,side,c*dx+s*dy,-s*dx+c*dy))
    # Private isolated validation only: no universal termination guarantee
    # for the native library. Never expose in runtime/UI or silently retry.
    conform=diagnostic_conforming_planes or {}
    features=diagnostic_feature_factors or {}
    if set(features)-set(conform):raise NetworkError('Feature grading: requires explicit physical conforming planes.')
    if set(conform)-set(by):raise NetworkError('Planos de diagnóstico: placa desconhecida.')
    resolution=diagnostic_pad_resolution or {}
    if set(resolution)-set(by):raise NetworkError('Resolução de diagnóstico: placa desconhecida.')
    for key,v in resolution.items():
        if (not isinstance(v,(list,tuple)) or len(v)!=3 or type(v[0]) is not int or type(v[1]) is not int
                or not 1<=v[0]<=120 or not 1<=v[1]<=120 or not np.isfinite(v[2]) or not .025<=v[2]<=2.):
            raise NetworkError('Resolução de diagnóstico inválida.')
    joint_points=diagnostic_joint_points or {}
    if set(joint_points)-set(by):raise NetworkError('Pontos de ligação de diagnóstico: placa desconhecida.')
    plans=[];budget=0
    for p in pads:
        pnx,pny,ph=resolution.get(p.name,(nx,ny,triangle_step_m))
        ps=list(connections[p.name]);c,s=cos(radians(p.angle_deg)),sin(radians(p.angle_deg))
        for j,q in enumerate(joint_points.get(p.name,())):
            if np.asarray(q).shape!=(2,) or not np.isfinite(q).all():raise NetworkError('Ponto de diagnóstico inválido.')
            dx,dy=q[0]-p.x,q[1]-p.y;ps.append((-1-j,'DIAG',c*dx+s*dy,-s*dx+c*dy))
        poly=footprint_vertices(p.footprint_local,p.B,p.L)
        coords=list(poly or ((-p.B/2,-p.L/2),(p.B/2,p.L/2)))+[(0.,0.)]+[a[2:] for a in ps]
        close=any(1e-8<b-a<.01-1e-8 for dim in (0,1) for a,b in zip(sorted(q[dim] for q in coords),sorted(q[dim] for q in coords)[1:]))
        if p.name in conform:
            from .network_native_conforming import prepare_conforming
            step=min(float(ph),p.B/pnx,p.L/pny)
            plan=prepare_conforming(p,ps,step,conform[p.name])
            # Keep Q4 for orthogonal domains with exact Cartesian cut axes
            # and separated stations. Otherwise explicit native T3 selection.
            # Never switch formulation after a failed mesher/quality audit.
            cx=[];cy=[];axis_aligned=True
            for _,_,o,n in plan['cut_meta']:
                if abs(n[1])<=1e-10:cx.append(float(o[0]))
                elif abs(n[0])<=1e-10:cy.append(float(o[1]))
                else:axis_aligned=False
            xs=sorted(q[0] for q in coords)+cx;ys=sorted(q[1] for q in coords)+cy
            near=any(1e-8<b-a<.01-1e-8 for values in (xs,ys) for a,b in zip(sorted(values),sorted(values)[1:]))
            if axis_aligned and not is_oblique(poly) and not close and not near:
                if p.name in features:raise NetworkError('Feature grading: not applicable to native Cartesian Q4.')
                qplan=_plan(p,ps,pnx,pny,cx,cy);cost=sum((n+1)*(m+1) for *_,n,m in qplan[2]);plans.append(('CONFORM_Q4',(qplan,plan['cut_meta']),None,'secções físicas cartesianas exatas',cost))
            else:
                if p.name in features:
                    from .native_feature_grading import grade_by_features
                    plan=grade_by_features(plan,step,max_nodes,factor=features[p.name])
                cost=plan['estimated'];plans.append(('CONFORM_T3',plan,step,'interface física nativa de diagnóstico',cost))
        elif is_oblique(poly) or close:
            step=min(float(ph),p.B/pnx,p.L/pny);plan=_tri_domain(p,ps,step);cost=plan[-1];why='contorno oblíquo' if is_oblique(poly) else 'estações físicas próximas em projeção'
            plans.append(('T3',plan,step,why,cost))
        else:
            plan=_plan(p,ps,pnx,pny);cost=sum((n+1)*(m+1) for *_,n,m in plan[2]);plans.append(('Q4',plan,None,'domínio ortogonal e estações separadas',cost))
        budget+=cost
    if budget>max_nodes:raise NetworkError(f'Orçamento preventivo nativo excedido ({budget}>{max_nodes}).')
    ops=load_opensees()
    if str(ops.version())!='3.8.0':raise NetworkError('Motor nativo: versão ainda não ensaiada.')
    nodes=[];faces=[];centers=[];joins={};per_pad={}
    with OPENSEES_LOCK:
        try:
            for k,(p,(typ,plan,step,why,cost)) in enumerate(zip(pads,plans)):
                if typ=='Q4':pts,fs,areas,center,lookup,a=_native_plate(ops,p,plan,max_nodes);a.update(generator=ENGINE,formulation='ShellMITC4')
                elif typ=='CONFORM_Q4':
                    from .network_native_conforming import audit_physical_interfaces
                    qplan,cut_meta=plan;pts,fs,areas,center,lookup,a=_native_plate(ops,p,qplan,max_nodes);a.update(generator=ENGINE,formulation='ShellMITC4',conforming_cuts=audit_physical_interfaces(pts,fs,cut_meta))
                elif typ=='CONFORM_T3':
                    from .network_native_conforming import native_conforming_plate
                    pts,fs,areas,center,lookup,a=native_conforming_plate(ops,p,plan,step,max_nodes)
                else:pts,fs,areas,center,lookup,a=_native_tri_plate(ops,p,plan,step,max_nodes)
                base=len(nodes)+1;c,s=cos(radians(p.angle_deg)),sin(radians(p.angle_deg))
                nodes.extend(_Node(base+i,p.x+c*x-s*y,p.y+s*x+c*y,float(areas[i]),k) for i,(x,y) in enumerate(pts));faces.extend((k,*(base+t for t in f)) for f in fs);centers.append(base+center)
                for i,side,x,y in connections[p.name]:joins[i,side]=base+lookup(x,y)
                a['selection_reason']=why
                if p.name in joint_points:
                    a['diagnostic_joint_points']=[list(q) for q in joint_points[p.name]]
                    for q in joint_points[p.name]:
                        dx,dy=q[0]-p.x,q[1]-p.y;lookup(c*dx+s*dy,-s*dx+c*dy)
                if resolution:a['diagnostic_resolution']=list(resolution.get(p.name,(nx,ny,triangle_step_m)))
                per_pad[p.name]=a
                if len(nodes)>max_nodes:raise NetworkError('População nativa total excede orçamento.')
        finally:ops.wipe()
    for i,b in enumerate(beams):
        if not b.start_node:joins[i,'A']=centers[pi[b.start]];joins[i,'B']=centers[pi[b.end]]
    if len(faces)>=100000:raise NetworkError('População de elementos excede faixa segura de tags do solver.')
    return (nodes,faces,centers,joins),dict(generator='OPENSEES_MIXED_SELECTIVE_RESOLUTION_DEV38_1' if resolution else ('OPENSEES_MIXED_CONFORMING_2D_FEATURE_DIAGNOSTIC_DEV37_1' if features else 'OPENSEES_MIXED_CONFORMING_2D_DIAGNOSTIC_DEV37_1') if conform else MIXED_ENGINE,requested=[nx,ny],used=[nx,ny],automatic=False,recovered=False,native_budget=max_nodes,native_raw_node_budget=budget,triangle_step_m=triangle_step_m,diagnostic_feature_factors=dict(features),diagnostic_pad_resolution={k:list(v) for k,v in resolution.items()},diagnostic_joint_points={k:[list(q) for q in v] for k,v in joint_points.items()},per_pad=per_pad,attempts=[dict(status='ACEITE GEOMETRICAMENTE',nodes=len(nodes),elements=len(faces))],design_eligible=False,scope='Gate 4A — modelo misto Q4/T3, alteração explícita de formulação, sem autorização resistente.')
