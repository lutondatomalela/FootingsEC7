"""Rede espacial experimental: placas ShellMITC4 + vigas 3D + Winkler unilateral.

Execução com OpenSeesPy REAL, com contacto vertical ENT ou opção tangencial experimental.
Exige revisão profissional da geometria, rigidez ks, cargas e refinamento de malha.
Não representa ação sísmica, verificação GEO ou dimensionamento EC2.
A nervura opcional acrescenta apenas a secção abaixo da placa (v1.79).

Referência física: Z positivo para cima; N positiva para baixo.
Uma mola vertical suporta apenas w = -uz > 0. As vigas ligam nós físicos
inseridos na malha quando fornecidos; caso contrário usa centros (legado).
"""
from __future__ import annotations
from dataclasses import dataclass, field
from math import ceil, cos, sin, radians, hypot, isfinite, sqrt
from typing import Sequence
import numpy as np
from .foundation_network import (
    NetworkPad, NetworkBeam, NetworkLoad, NetworkPadResult, NetworkCaseResult,
    NetworkResult, NetworkError, _validate, _soil_points, _preflight_global,
)
from .opensees_runtime import OPENSEES_LOCK, load_opensees
from .calculation_progress import report, checkpoint, CalculationCancelled
from .network_footprint import footprint_vertices, footprint_area, footprint_centroid, in_footprint, segment_in_footprint


@dataclass(frozen=True)
class _Node:
    tag: int
    x: float
    y: float
    area: float
    pad: int



@dataclass(frozen=True)
class NetworkSpatialAction:
    """Carga vertical auditável: ponto, troço de parede ou pressão uniforme.

    N > 0: compressão para baixo. Mx/My são momentos intrínsecos no ponto,
    na convenção das resultantes do FootingsEC7 (Mx->RX negativo, My->RY positivo).
    x1/y1 e x2/y2 são coordenadas globais em metros; nas cargas de área
    as coordenadas não são utilizadas. Nunca construir estas acções a partir
    de envelopes ou de coordenadas inferidas de uma resultante.
    """
    pad: str
    case: str
    kind: str
    source: str
    shape: str
    N_kN: float
    Mx_kNm: float = 0.
    My_kNm: float = 0.
    x1: float = 0.
    y1: float = 0.
    x2: float = 0.
    y2: float = 0.
    Hx_kN: float = 0.
    Hy_kN: float = 0.
    Mz_kNm: float = 0.


@dataclass(frozen=True)
class NetworkFriction3D:
    """Contacto acoplado, sem coesão. Parâmetros medidos/declarados pelo projectista."""
    mu: float
    kt_kN_m3: float
    reference: str
    by_pad: dict = field(default_factory=dict)

    def for_pad(self, name):
        row=self.by_pad.get(name)
        if self.by_pad and row is None:raise NetworkError(f"{name}: contacto por sapata não definido.")
        return NetworkFriction3D(float(row["mu"]),float(row["kt_kN_m3"]),str(row["reference"])) if row is not None else NetworkFriction3D(self.mu,self.kt_kN_m3,self.reference)

    def validate(self):
        if not (isfinite(self.mu) and 0. < self.mu <= 2.
                and isfinite(self.kt_kN_m3) and self.kt_kN_m3 > 0.):
            raise NetworkError("Interface 3D: exigir 0<mu<=2 e kt>0 documentados.")
        if not self.reference.strip():
            raise NetworkError("Interface 3D: indicar referência geotécnica para mu e kt.")
        if not isinstance(self.by_pad,dict):raise NetworkError("Contacto por sapata inválido.")
        for n in self.by_pad:self.for_pad(n).validate()


def _install_friction_contact(ops, method, tag, ground, moving, kn, kt, mu):
    """Native friction elements have opposite node order. Normal axis is +Z."""
    if method == 'Contact3D':
        ops.element('zeroLengthContact3D', tag, moving, ground, kn, kt, mu, 0., 3)
    elif method == 'ASDimplex':
        ops.element('zeroLengthContactASDimplex', tag, ground, moving, kn, kt, mu,
                    '-orient', 0., 0., 1., '-intType', 1)
    else:
        raise NetworkError('Elemento de contacto com atrito desconhecido.')


def _prepare_spatial_geometry(pads,nodes,quads):
    """Only geometry and interpolation weights; no load or material state."""
    by_name={p.name:i for i,p in enumerate(pads)}
    by_tag={n.tag:n for n in nodes}
    elements={k:[] for k in range(len(pads))}
    for qi,(k,*tags) in enumerate(quads):
        # Local projection accommodates rotated rectangular pad geometries.
        pad=pads[k];theta=radians(pad.angle_deg);ct,st=cos(theta),sin(theta)
        def local(node):
            dx=node.x-pad.x;dy=node.y-pad.y
            return (ct*dx+st*dy, -st*dx+ct*dy)
        corners=[local(by_tag[t]) for t in tags]
        xs=[v[0] for v in corners];ys=[v[1] for v in corners]
        elements[k].append((min(xs),max(xs),min(ys),max(ys),tuple(tags),corners,400000+qi))
    nodes_by_pad={k:[] for k in range(len(pads))}
    for n in nodes:nodes_by_pad[n.pad].append(n)
    real_areas={k:sum(n.area for n in rows) for k,rows in nodes_by_pad.items()}
    return by_name,by_tag,elements,real_areas,{}, {},nodes_by_pad


def _spatial_nodal_equivalents(pads, nodes, quads, sources, *, prepared=None):
    """Consistent nodal loads with reusable geometric interpolation.
    No reuse of nonlinear material state or superposition of solutions.
    """
    by_name,by_tag,elements,real_areas,trees,weights_cache,nodes_by_pad=prepared if prepared is not None else _prepare_spatial_geometry(pads,nodes,quads)
    commands={};audit=[]
    def add(tag,N,Mx,My,src,fraction,shell_tag=None):
        old=commands.get(tag,(0.,)*6)
        commands[tag]=tuple(old[i]+v for i,v in enumerate((N,Mx,My,src.Hx_kN*fraction,src.Hy_kN*fraction,src.Mz_kNm*fraction)))
        audit.append(dict(source_index=source_index,source=src.source,shape=src.shape,pad=src.pad,shell_tag=shell_tag,
             node=tag,x_m=by_tag[tag].x,y_m=by_tag[tag].y,N_kN=N,
             Mx_kNm=Mx,My_kNm=My,Hx_kN=src.Hx_kN*fraction,
             Hy_kN=src.Hy_kN*fraction,Mz_kNm=src.Mz_kNm*fraction))
    for source_index,src in enumerate(sources):
        if src.pad not in by_name:
            raise NetworkError(f'Carga espacial com fundação desconhecida: {src.pad}')
        if src.shape not in ('point','line','area'):
            raise NetworkError(f'Forma de carga espacial desconhecida: {src.shape}')
        if any(not isfinite(v) for v in (src.N_kN,src.Mx_kNm,src.My_kNm,
                 src.x1,src.y1,src.x2,src.y2,src.Hx_kN,src.Hy_kN,src.Mz_kNm)):
            raise NetworkError(f'{src.source}: carga espacial não finita.')
        k=by_name[src.pad];pad=pads[k]
        polygon=footprint_vertices(pad.footprint_local,pad.B,pad.L)
        if polygon is not None and src.shape=='line':
            angle=radians(pad.angle_deg);ct,st=cos(angle),sin(angle)
            def local(x,y):
                dx=x-pad.x;dy=y-pad.y
                return ct*dx+st*dy,-st*dx+ct*dy
            if not segment_in_footprint(polygon,local(src.x1,src.y1),local(src.x2,src.y2)):
                raise NetworkError(f'{src.pad}: {src.source}: troço atravessa região fora da base real.')
        if src.shape=='area':
            if abs(src.Mx_kNm)+abs(src.My_kNm)>1e-10:
                raise NetworkError(f'{src.source}: carga de área sem mapa de momentos; não distribuir.')
            for n in nodes_by_pad[k]:
                add(n.tag,src.N_kN*n.area/real_areas[k],0.,0.,src,n.area/real_areas[k])
            continue
        theta=radians(pad.angle_deg);ct,st=cos(theta),sin(theta)
        if src.shape=='line':
            from .line_load_integration import line_mesh
            from shapely.geometry import Polygon
            from shapely.strtree import STRtree
            corners=[e[5] for e in elements[k]]
            if k not in trees:trees[k]=STRtree([Polygon(c) for c in corners])
            def local(x,y):
                dx=x-pad.x;dy=y-pad.y
                return ct*dx+st*dy,-st*dx+ct*dy
            key=('line',k,src.x1,src.y1,src.x2,src.y2)
            contributions=weights_cache.get(key)
            if contributions is None:
                samples=line_mesh(local(src.x1,src.y1),local(src.x2,src.y2),corners,trees[k])
                # Preserve quadrature order and source/element provenance.
                integrated={}
                for i,weights,w in samples:
                    integrated.setdefault(i,np.zeros(len(corners[i])))[:] += weights*w
                contributions=[]
                for i,weights in integrated.items():
                    tags,shell=elements[k][i][4],elements[k][i][6]
                    contributions.extend((tag,fraction,shell) for tag,fraction in zip(tags,weights) if fraction>1e-14)
                weights_cache[key]=contributions
            for tag,fraction,shell in contributions:
                add(tag,src.N_kN*fraction,src.Mx_kNm*fraction,src.My_kNm*fraction,src,fraction,shell)
            continue
        samples=[(src.x1,src.y1,1.)]
        for x,y,w in samples:
            dx=x-pad.x;dy=y-pad.y
            lx=ct*dx+st*dy;ly=-st*dx+ct*dy
            key=('point',k,x,y)
            chosen=weights_cache.get(key)
            for xmin,xmax,ymin,ymax,tags,corners,shell in (() if chosen is not None else elements[k]):
                if xmin-1e-9<=lx<=xmax+1e-9 and ymin-1e-9<=ly<=ymax+1e-9:
                    if len(corners)==3:
                        from .line_load_integration import triangle_weights
                        weights=triangle_weights(corners,(lx,ly))
                    elif all(hypot(x-a,y-b)<1e-8 for (x,y),(a,b) in zip(corners,((xmin,ymin),(xmax,ymin),(xmax,ymax),(xmin,ymax)))):
                        u=max(0.,min(1.,(lx-xmin)/(xmax-xmin)));v=max(0.,min(1.,(ly-ymin)/(ymax-ymin)))
                        weights=((1-u)*(1-v),u*(1-v),u*v,(1-u)*v)
                    else:
                        from .network_adaptive_mesh import quad_weights
                        weights=quad_weights(corners,(lx,ly))
                    if weights is not None:
                        chosen=(tags,weights,shell);break
            if chosen is None:
                raise NetworkError(f'{src.pad}: {src.source}: aplicação fora da base '
                                   f'({x:.4f}, {y:.4f}) m. Confirme a implantação local/global.')
            weights_cache[key]=chosen
            tags,weights,shell=chosen
            for tag,shape in zip(tags,weights):
                if shape>1e-14:
                    add(tag,src.N_kN*w*shape,src.Mx_kNm*w*shape,
                        src.My_kNm*w*shape,src,w*shape,shell)
    return commands,audit


def _verify_spatial_resultants(pads, sources, expected):
    """Independent source-level static check before OpenSees assembly."""
    grouped={p.name:[0.]*6 for p in pads}
    centers={p.name:p for p in pads}
    for src in sources:
        if src.pad not in grouped:raise NetworkError(f'{src.source}: fundação desconhecida.')
        p=centers[src.pad]
        if src.shape=='area':x,y=footprint_centroid(p)
        elif src.shape=='point':x,y=src.x1,src.y1
        elif src.shape=='line':x,y=(src.x1+src.x2)*.5,(src.y1+src.y2)*.5
        else:raise NetworkError(f'{src.source}: tipo de carga inválido.')
        acc=grouped[src.pad]
        acc[0]+=src.N_kN
        acc[1]+=src.Mx_kNm+src.N_kN*(y-p.y)
        acc[2]+=src.My_kNm+src.N_kN*(x-p.x)
        acc[3]+=src.Hx_kN
        acc[4]+=src.Hy_kN
        acc[5]+=src.Mz_kNm+(x-p.x)*src.Hy_kN-(y-p.y)*src.Hx_kN
    for pad,values in grouped.items():
        N,Mx,My=values[:3]
        ref=expected[pad]
        for label,a,b in zip(('N','Mx','My','Hx','Hy','Mz'),values,ref):
            tol=max(1e-5,1e-7*max(abs(a),abs(b),1.))
            if abs(a-b)>tol:
                raise NetworkError(f'{pad}: carga espacial não reproduz {label} '
                                   f'({a:.6f} vs. {b:.6f}). Não completar com carga fictícia no centro.')
    return grouped


def _verify_source_nodal_transfer(pads, sources, nodal_audit):
    """Audit each physical source against its actual nodal discretisation in 6D.

    The existing pad-level audit can miss two transfers whose opposite errors
    cancel. This source-level check uses the same FootingsEC7 compression and
    moment sign conventions as _verify_spatial_resultants. It does NOT certify
    the imported action reference or resistant capacity (EC7 / EC2).
    """
    from collections import defaultdict
    by_pad = {p.name: p for p in pads}
    if len(by_pad) != len(pads):
        raise NetworkError('Transferência espacial: nomes de fundação repetidos.')

    def append(acc, n, mx, my, hx, hy, mz, x, y, pad):
        v = (n, mx, my, hx, hy, mz, x, y)
        if not all(isfinite(float(z)) for z in v):
            raise NetworkError('Transferência espacial: grandezas não finitas.')
        acc[0] += n
        acc[1] += mx + n * (y - pad.y)
        acc[2] += my + n * (x - pad.x)
        acc[3] += hx
        acc[4] += hy
        acc[5] += mz + (x - pad.x) * hy - (y - pad.y) * hx

    expected = defaultdict(lambda: [0.] * 6)
    actual = defaultdict(lambda: [0.] * 6)
    for source_index,src in enumerate(sources):
        if src.pad not in by_pad:
            raise NetworkError(f'{src.source}: fundação desconhecida na auditoria por fonte.')
        pad = by_pad[src.pad]
        if src.shape == 'point':
            x, y = src.x1, src.y1
        elif src.shape == 'line':
            x, y = (src.x1 + src.x2) / 2., (src.y1 + src.y2) / 2.
        elif src.shape == 'area':
            x, y = footprint_centroid(pad)
        else:
            raise NetworkError(f'{src.source}: forma de carga desconhecida na auditoria.')
        append(expected[src.pad, source_index], src.N_kN, src.Mx_kNm,
               src.My_kNm, src.Hx_kN, src.Hy_kN, src.Mz_kNm, x, y, pad)
    for row in nodal_audit:
        key = (str(row['pad']), row.get('source_index'))
        if key not in expected or row['source']!=sources[key[1]].source:
            raise NetworkError(f'{key}: carga nodal sem fonte física correspondente.')
        pad = by_pad[key[0]]
        append(actual[key], *(float(row[k]) for k in
               ('N_kN','Mx_kNm','My_kNm','Hx_kN','Hy_kN','Mz_kNm',
                'x_m','y_m')), pad)
    for key, expected_components in expected.items():
        applied_components = actual.get(key, [0.] * 6)
        for label, applied, original in zip(('N','Mx','My','Hx','Hy','Mz'),
                                            applied_components, expected_components):
            tolerance = max(1e-5, 1e-7 * max(abs(applied), abs(original), 1.))
            if abs(applied - original) > tolerance:
                raise NetworkError(
                    f'{key[0]} / {sources[key[1]].source} [{key[1]}]: transferência nodal inconsistente em '
                    f'{label} ({applied:.6f} vs {original:.6f}); '
                    'possível perda/duplicação de ação mascarada pelo equilíbrio global.')
    return {f'{pad}/{sources[index].source}[{index}]': list(values)
            for (pad, index), values in actual.items()}

def _rect_mesh(pads, nx, ny, beams=(), *, conforming_cut_x_m=(), conforming_cut_y_m=(), continuity_pairs=(), adaptive=False, _seam_points=None, _seam_pass=0, strip_specs_by_pad=None, strip_mesh_audit=None, polygon_floor_divisions=32, polygon_mesh_audit=None):
    """Malha QUAD de cada base, com centros e pontas das vigas como nós reais.

    As linhas de grelha são inseridas nas coordenadas locais dos nós de ligação.
    Não são usadas ligações rígidas fictícias nem o nó de referência aproximado.
    A área tributária provém exactamente dos quatro rectângulos adjacentes.
    """
    connections={k:[] for k in range(len(pads))}
    lookup={p.name:k for k,p in enumerate(pads)}
    for i,b in enumerate(beams):
        if b.start_node:
            connections[lookup[b.start]].append((i,'A',b.start_x,b.start_y))
            connections[lookup[b.end]].append((i,'B',b.end_x,b.end_y))
    nodes=[];elements=[];centers=[];junctions={};areas=[]
    if strip_mesh_audit is not None:strip_mesh_audit.clear()
    if polygon_mesh_audit is not None:polygon_mesh_audit.clear()
    strip_specs_by_pad=strip_specs_by_pad or {}
    for k,p in enumerate(pads):
        rot=radians(p.angle_deg);c,s=cos(rot),sin(rot)
        xs=[(i/nx-.5)*p.B for i in range(nx+1)]
        ys=[(j/ny-.5)*p.L for j in range(ny+1)]
        positions=[]
        for i,side,gx,gy in connections[k]:
            tx=gx-p.x;ty=gy-p.y
            lx=c*tx+s*ty;ly=-s*tx+c*ty
            if abs(lx)>p.B/2+1e-7 or abs(ly)>p.L/2+1e-7:
                raise NetworkError(f'{p.name}: nó extremo da viga {i+1} fora da base física '
                                   f'(x_local={lx:.3f}, y_local={ly:.3f} m). Confirme implantação/rotação.')
            lx=max(-p.B/2,min(p.B/2,lx));ly=max(-p.L/2,min(p.L/2,ly))
            positions.append((i,side,lx,ly))
        for gx,gy in (_seam_points or {}).get(p.name,[]):
            tx,ty=gx-p.x,gy-p.y
            positions.append((-1,'seam',c*tx+s*ty,-s*tx+c*ty))
        polygon=footprint_vertices(p.footprint_local,p.B,p.L)
        from .network_polygon_mesh import is_oblique,polygon_quads
        specs=strip_specs_by_pad.get(p.name,[])
        fitted=None; fitted_polygon=None
        if specs:
            from .strip_conforming_mesh import plan_grid
            if continuity_pairs or conforming_cut_x_m or conforming_cut_y_m:
                rows=[dict(member=v['member'],id=v['id'],physical_element=p.name,status='NÃO CONFORMADA',reason='Interfaces ou planos globais adicionais: combinação ainda não qualificada.') for v in specs]
            else:
                if is_oblique(polygon):
                    from .oblique_strip_mesh import plan_oblique
                    fitted_polygon,rows=plan_oblique(p,nx,ny,positions,specs)
                else:
                    fitted,rows=plan_grid(p,nx,ny,positions,specs)
            if strip_mesh_audit is not None:strip_mesh_audit.extend(rows)
        if is_oblique(polygon):
            if not adaptive or conforming_cut_x_m or conforming_cut_y_m or any(p.name in pair for pair in continuity_pairs) or any(b.internal_rib for b in beams):
                raise NetworkError('Malha poligonal oblíqua: cortes conformes, nervuras e interfaces adicionais não qualificados.')
            points,faces,weights,center,joins=fitted_polygon if fitted_polygon is not None else polygon_quads(polygon,p.B,p.L,nx,ny,positions,floor_divisions=polygon_floor_divisions,audit=polygon_mesh_audit.setdefault(p.name,{}) if polygon_mesh_audit is not None else None)
            ids={}
            for i,area in sorted(weights.items()):
                x,y=points[i];tag=len(nodes)+1;ids[i]=tag
                nodes.append(_Node(tag,p.x+c*x-s*y,p.y+s*x+c*y,area,k))
            centers.append(ids[center]);junctions.update({j:ids[t] for j,t in joins.items()})
            elements.extend((k,*(ids[i] for i in q)) for q in faces)
            areas.append(footprint_area(p));continue
        if polygon is not None:
            # Incluir cada mudança de contorno na malha estruturada. Só são
            # aceites arestas ortogonais: cada célula fica IN ou OUT.
            for vx,vy in polygon:
                positions.append((-1,'boundary',vx,vy))
        # Near-coincident *stations* need not mean near-coincident physical points.
        critical_x=sorted(set([-p.B/2,0.,p.B/2]+[v[2] for v in positions]))
        critical_y=sorted(set([-p.L/2,0.,p.L/2]+[v[3] for v in positions]))
        close=any(1e-7<b-a<.01 for seq in (critical_x,critical_y) for a,b in zip(seq,seq[1:]))
        if fitted is None and close and adaptive and polygon is None and not (conforming_cut_x_m or conforming_cut_y_m) and not any(p.name in pair for pair in continuity_pairs) and not any(b.internal_rib for b in beams):
            from .network_adaptive_mesh import adaptive_rectangle
            points,faces,weights,center,joins=adaptive_rectangle(p.B,p.L,nx,ny,positions)
            ids={}
            for i,area in sorted(weights.items()):
                x,y=points[i];tag=len(nodes)+1;ids[i]=tag
                nodes.append(_Node(tag,p.x+c*x-s*y,p.y+s*x+c*y,area,k))
            centers.append(ids[center]);junctions.update({j:ids[t] for j,t in joins.items()})
            elements.extend((k,*(ids[i] for i in q)) for q in faces)
            areas.append(p.B*p.L)
            continue
        # Priorizar as coordenadas medidas sobre as linhas regulares de malha.
        # Quando um ponto de ligação está perto de uma linha regular interior,
        # substituir essa linha em vez de criar um elemento de 2-5 mm.
        def stations(baseline, anchors):
            critical=sorted(anchors)
            for i in range(len(critical)-1):
                if 1e-7 < critical[i+1]-critical[i] < .01:
                    raise NetworkError(f'{p.name}: dois pontos físicos/centro/limite demasiado próximos '
                                       '(<10 mm) para a malha estruturada. Exige outra discretização.')
            return [v for v in baseline if all(abs(v-a)>=.015 for a in critical)] + critical
        # Opt-in: place the physical x-cuts on element edges. Only axes
        # parallel to the global XY grid are supported, never assume a
        # global vertical plane equals a local grid line in a rotated pad.
        cuts_local=[]
        for cut_x in conforming_cut_x_m:
            if abs(cut_x-p.x)<p.B/2-1e-7:
                if abs(s)>1e-8 or c<1-1e-8:
                    raise NetworkError('Corte conforme x: fundação rodada não suportada.')
                cuts_local.append(cut_x-p.x)
        cuts_y_local=[]
        for cut_y in conforming_cut_y_m:
            if abs(cut_y-p.y)<p.L/2-1e-7:
                if abs(s)>1e-8 or c<1-1e-8:
                    raise NetworkError('Corte conforme y: fundação rodada não suportada.')
                cuts_y_local.append(cut_y-p.y)
        if fitted is not None:
            xs,ys=fitted
        else:
            xs=stations(xs,[-p.B/2,0.,p.B/2]+[pt[2] for pt in positions]+cuts_local)
            ys=stations(ys,[-p.L/2,0.,p.L/2]+[pt[3] for pt in positions]+cuts_y_local)
        def distinct(values):
            out=[]
            for v in sorted(values):
                if not out or v-out[-1]>1e-7:out.append(v)
            if any(b-a<(.01-1e-7 if fitted is not None else .01) for a,b in zip(out,out[1:])):
                raise NetworkError(f'{p.name}: nó de ligação a menos de 10 mm de outra linha de malha; '
                                   'refine/reposicione a grelha antes da análise.')
            return out
        xs=distinct(xs);ys=distinct(ys)
        # Somente células inteiramente contidas no contorno, uma vez que todas
        # as fronteiras ortogonais coincidem com linhas de malha.
        active=[]
        for i in range(len(xs)-1):
            for j in range(len(ys)-1):
                if polygon is None or in_footprint(polygon,(xs[i]+xs[i+1])/2,
                                                   (ys[j]+ys[j+1])/2,include_edge=False):
                    active.append((i,j))
        area_by_grid={}
        for i,j in active:
            a=(xs[i+1]-xs[i])*(ys[j+1]-ys[j])
            if a<1e-6:raise NetworkError(f'{p.name}: célula excessivamente estreita.')
            for ii,jj in ((i,j),(i+1,j),(i+1,j+1),(i,j+1)):
                area_by_grid[ii,jj]=area_by_grid.get((ii,jj),0.)+a/4.
        expected_area=footprint_area(p)
        if abs(sum(area_by_grid.values())-expected_area)>1e-8*max(1,expected_area):
            raise NetworkError(f'{p.name}: grelha não reproduz área poligonal; análise bloqueada.')
        index={}
        for i,j in sorted(area_by_grid):
            x,y=xs[i],ys[j]
            tag=len(nodes)+1
            nodes.append(_Node(tag,p.x+c*x-s*y,p.y+s*x+c*y,area_by_grid[i,j],k))
            index[i,j]=tag
        ix=min(range(len(xs)),key=lambda i:abs(xs[i]));iy=min(range(len(ys)),key=lambda j:abs(ys[j]))
        if abs(xs[ix])>1e-7 or abs(ys[iy])>1e-7 or (ix,iy) not in index:
            raise NetworkError(f'{p.name}: centro fora do contorno físico; este modo exige '
                               'um nó central válido. Defina uma placa compatível.')
        centers.append(index[ix,iy])
        for i,side,x,y in positions:
            if i<0:continue
            ix=min(range(len(xs)),key=lambda j:abs(xs[j]-x))
            iy=min(range(len(ys)),key=lambda j:abs(ys[j]-y))
            if (ix,iy) not in index:
                raise NetworkError(f'{p.name}: extremidade física de viga fora do contorno real.')
            junctions[i,side]=index[ix,iy]
        for i,j in active:
            elements.append((k,index[i,j],index[i+1,j],index[i+1,j+1],index[i,j+1]))
        areas.append(expected_area)
    for i,b in enumerate(beams):
        if not b.start_node:
            junctions[i,'A']=centers[lookup[b.start]]
            junctions[i,'B']=centers[lookup[b.end]]
    if continuity_pairs:
        from .network_interfaces import common_edge_segments
        seam_points={k:list(v) for k,v in (_seam_points or {}).items()}
        changed=False
        for a,b in continuity_pairs:
            if a not in lookup or b not in lookup:raise NetworkError('Continuidade: fundação inexistente.')
            ia,ib=lookup[a],lookup[b]
            for start,end in common_edge_segments(pads[ia],pads[ib]):
                vx,vy=end[0]-start[0],end[1]-start[1];L=hypot(vx,vy);ux,uy=vx/L,vy/L
                def on(n):
                    dx,dy=n.x-start[0],n.y-start[1]
                    return abs(-uy*dx+ux*dy)<1e-7 and -1e-7<=ux*dx+uy*dy<=L+1e-7
                na=[n for n in nodes if n.pad==ia and on(n)];nb=[n for n in nodes if n.pad==ib and on(n)]
                points=[start,end]+[(n.x,n.y) for n in na+nb]
                for name,existing in ((a,na),(b,nb)):
                    dest=seam_points.setdefault(name,[])
                    for x,y in points:
                        if not any(hypot(n.x-x,n.y-y)<1e-7 for n in existing) and not any(hypot(px-x,py-y)<1e-7 for px,py in dest):
                            dest.append((x,y));changed=True
        if changed:
            if _seam_pass>=10:raise NetworkError('Malha de continuidade não estabilizou; rever estações físicas.')
            return _rect_mesh(pads,nx,ny,beams,conforming_cut_x_m=conforming_cut_x_m,conforming_cut_y_m=conforming_cut_y_m,continuity_pairs=continuity_pairs,adaptive=adaptive,_seam_points=seam_points,_seam_pass=_seam_pass+1,strip_specs_by_pad=strip_specs_by_pad,strip_mesh_audit=strip_mesh_audit,polygon_floor_divisions=polygon_floor_divisions,polygon_mesh_audit=polygon_mesh_audit)
    return nodes,elements,centers,junctions


def _select_network_mesh(pads, nx, ny, beams, *, automatic=False, **kwargs):
    """Try the requested grid first, then a bounded list of finer neighbours.

    Retry ONLY subdivision-quality failures. Keep physical geometry, anchors,
    tolerances and loads unchanged. Never select by favorable stresses.
    """
    from .network_polygon_mesh import PolygonMeshQualityError, is_oblique, polygon_seed_spacing
    if type(automatic) is not bool:
        raise NetworkError('Recuperação automática de malha: opção booleana obrigatória.')
    grids=[(nx,ny)]
    if automatic:
        for dx,dy in ((0,2),(2,0),(2,2),(0,4),(4,0),(4,4)):
            if nx+dx<=24 and ny+dy<=24:grids.append((nx+dx,ny+dy))
    attempts=[]
    for index,(gx,gy) in enumerate(grids):
        report('Discretização',index,len(grids),f'Malha nominal {gx} × {gy}')
        try:
            polygon_mesh_audit={}
            mesh=_rect_mesh(pads,gx,gy,beams,polygon_mesh_audit=polygon_mesh_audit,**kwargs)
        except PolygonMeshQualityError as exc:
            attempts.append(dict(nx=gx,ny=gy,status='REJEITADA',reason=str(exc)))
            if not automatic:raise
            continue
        nodes,quads,_,_=mesh
        if len(nodes)>8000:
            message='OpenSeesPy: excedido limite experimental de 8000 nós com as linhas de ligação; reduza a malha.'
            attempts.append(dict(nx=gx,ny=gy,status='REJEITADA',reason=message,nodes=len(nodes)))
            if (gx,gy)==(nx,ny):raise NetworkError(message)
            continue
        attempts.append(dict(nx=gx,ny=gy,status='ACEITE GEOMETRICAMENTE',nodes=len(nodes),elements=len(quads)))
        audit=dict(requested=[nx,ny],used=[gx,gy],automatic=automatic,
                   recovered=(gx,gy)!=(nx,ny),attempts=attempts,
                   scope='Admissibilidade geométrica; não demonstra convergência dos esforços.')
        # For ordinary polygon generation only. Conforming strips can use a
        # different spacing/override, so never report an inferred seed there.
        specs=kwargs.get('strip_specs_by_pad') or {}
        polygon_seeds={p.name:polygon_seed_spacing(p.B,p.L,gx,gy,floor_divisions=kwargs.get("polygon_floor_divisions",32)) for p in pads
                       if not specs.get(p.name) and is_oblique(footprint_vertices(p.footprint_local,p.B,p.L))}
        polygon_seeds.update(polygon_mesh_audit)
        if polygon_seeds:audit['polygon_seed_spacing']=polygon_seeds
        return mesh,audit
    raise PolygonMeshQualityError('Não foi encontrada malha poligonal admissível. Tentativas: '+
        '; '.join(f'{v["nx"]}×{v["ny"]}: {v["reason"]}' for v in attempts))


def _beam_geometry(beam, p0,p1):
    x0,y0=(beam.start_x,beam.start_y) if beam.start_node else (p0.x,p0.y)
    x1,y1=(beam.end_x,beam.end_y) if beam.end_node else (p1.x,p1.y)
    length=hypot(x1-x0,y1-y0)
    E=beam.Ecm_MPa*1000.
    G=E/(2*(1+beam.nu))
    height=beam.h-p0.h if beam.internal_rib else beam.h
    if height < -1e-8:
        raise NetworkError(f'Nervura {beam.name}: altura total inferior à placa.')
    height=max(0.,height)
    A=beam.b*height
    Iz=height*beam.b**3/12.
    Iy=beam.b*height**3/12.
    short,long=sorted((beam.b,height))
    if short<=0:return length,0.,E,G,0.,0.,0.
    J=long*short**3*(1/3-.21*short/long*(1-short**4/(12*long**4)))
    return length,A,E,G,J,Iy,Iz


def _contact_attempts(friction_contact,interface_ties,policy='auto'):
    if policy not in ('auto','ASDimplex','Contact3D','ENT'):
        raise NetworkError('Formulação de contacto desconhecida: '+str(policy))
    if friction_contact is None:
        if policy not in ('auto','ENT'):raise NetworkError('Contacto 3D exige parâmetros tangenciais explícitos.')
        return [('ENT',10)]
    if policy=='ENT':raise NetworkError('ENT não representa o contacto tangencial configurado.')
    if policy=='Contact3D':
        if interface_ties:raise NetworkError('Contact3D não permitido com juntas MPC em cadeia.')
        return [('Contact3D',10),('Contact3D',40),('Contact3D',100)]
    if policy=='ASDimplex':return [('ASDimplex',10),('ASDimplex',40),('ASDimplex',100)]
    attempts=[('ASDimplex',10)]
    # No chained Transformation constraints on non-fused seams.
    if not interface_ties:attempts.extend([('Contact3D',10),('Contact3D',40)])
    attempts.extend([('ASDimplex',40),('ASDimplex',100)])
    return attempts


def solve_network_opensees(name: str, pads: Sequence[NetworkPad], beams: Sequence[NetworkBeam],
                            loads: Sequence[NetworkLoad], *, nx: int=8, ny: int=4,
                            self_weight_factor:float=1., max_iterations:int=80,
                            beam_dead_factors=None,
                            spatial_actions: Sequence[NetworkSpatialAction] | None=None,
                            friction_contact: NetworkFriction3D | None=None,
                            recover_plate_sections: bool=False,
                            continuity_pairs: Sequence[tuple[str,str]] = (),
                            merged_plate_groups: Sequence[Sequence[str]] = (),
                            embedded_beam_names: Sequence[str] = (),
                            conforming_cut_x_m: Sequence[float] = (),
                            conforming_cut_y_m: Sequence[float] = (),
                            physical_section_options = None,
                            local_control_volumes = (),
                            auto_mesh_recovery: bool=False, allow_independent: bool=False, discrete_strip_plans=(), conform_local_strips: bool=False, contact_policy: str='auto', response_checkpoint_dir=None, experimental_union_weight: bool=False, experimental_continuous_shell_step=None, experimental_continuous_shell_coplanar: bool=False, experimental_continuous_workers: int=1, asd_ground_dofs: int=3, case_workers: int=1, polygon_floor_divisions: int=32,experimental_continuous_joint_extension_m=None,experimental_continuous_joint_conforming=False,experimental_continuous_joint_conforming_members=None, mesh_engine="legacy_reference", native_max_nodes=15000, native_triangle_step_m=.4, diagnostic_embedded_joints=None) -> NetworkResult:
    """Analisa 2-20 fundações em 3D com placas elásticas e vigas, contacto sem tração.

    Hx/Hy/Mz só no modo opt-in ASDimplex, com parâmetros explícitos e auditoria 6D.
    Sem parâmetro tangencial, mantém-se ENT e bloqueio horizontal.
    Os rácios GEO/EC2 não são calculados; saída permanece VERIFICAR.
    """
    from .network_polygon_mesh import validate_polygon_floor_divisions
    validate_polygon_floor_divisions(polygon_floor_divisions)
    if polygon_floor_divisions!=32 and (auto_mesh_recovery or conform_local_strips or experimental_continuous_shell_step is not None):
        raise NetworkError('Refinamento poligonal explícito incompatível com recuperação automática, malhas de faixas conformes ou domínio contínuo experimental.')
    if experimental_continuous_joint_conforming_members is not None and not experimental_continuous_joint_conforming:raise NetworkError("Rede T3: seleção conforme exige auditoria explícita.")
    if experimental_continuous_joint_conforming and experimental_continuous_joint_extension_m is None:raise NetworkError("Rede T3: secções conformes exigem auditoria de ligações.")
    if experimental_continuous_joint_extension_m is not None and experimental_continuous_shell_step is None:
        raise NetworkError('Auditoria das ligações T3 exige modelo contínuo experimental.')
    union_audit=[]
    from .network_local_volumes import LocalVolumeSpec
    local_control_volumes=tuple(local_control_volumes)
    if local_control_volumes:
        if not recover_plate_sections or not spatial_actions:
            raise NetworkError('Volumes fechados exigem recover_plate_sections=True e ações espaciais rastreadas.')
        if any(not isinstance(v,LocalVolumeSpec) for v in local_control_volumes):
            raise NetworkError('Volumes fechados exigem LocalVolumeSpec explícitos.')
        for v in local_control_volumes:v.validate()
        if len({v.name for v in local_control_volumes})!=len(local_control_volumes):
            raise NetworkError('Volumes fechados com nomes duplicados.')
    from .network_physical_sections import plan_physical_sections, PhysicalSectionOptions
    if physical_section_options is not None:
        if not isinstance(physical_section_options,PhysicalSectionOptions):
            raise NetworkError('Secções físicas: configurações inválidas.')
        if not spatial_actions or not recover_plate_sections:
            raise NetworkError('Secções físicas exigem ações espaciais rastreadas e recover_plate_sections=True.')
    if (conforming_cut_x_m or conforming_cut_y_m) and not recover_plate_sections:
        raise NetworkError('Cortes conformes exigem recover_plate_sections=True.')
    if (conforming_cut_x_m or conforming_cut_y_m) and not spatial_actions:
        raise NetworkError('Cortes conformes exigem proveniência de ações espaciais.')
    if (conforming_cut_x_m or conforming_cut_y_m) and any(abs(p.angle_deg)>1e-8 for p in pads):
        raise NetworkError('Cortes globais x apenas implementados para placas sem rotação.')
    if embedded_beam_names and not merged_plate_groups:
        raise NetworkError('Nervuras internas exigem união explícita de placas.')
    if merged_plate_groups:
        from .network_plate_union import merge_physical_pads
        pads,beams,loads,spatial_actions,union_audit=merge_physical_pads(
            pads,beams,loads,spatial_actions,merged_plate_groups,
            self_weight_factor=self_weight_factor,continuity_pairs=continuity_pairs,
            embedded_beam_names=embedded_beam_names)
    if (conforming_cut_x_m or conforming_cut_y_m) and any(abs(p.angle_deg)>1e-8 for p in pads):
        raise NetworkError('Cortes globais x apenas implementados para placas sem rotação.')
    if experimental_continuous_shell_step is not None:
        if mesh_engine!="legacy_reference":raise NetworkError("Rede contínua legada incompatível com a seleção nativa.")
        # Opt-in raw research path only. Never fall back to overlapping beams or
        # imply old section extraction applies to the all-shell domain.
        if (experimental_continuous_shell_coplanar is not True or not experimental_union_weight or not spatial_actions or self_weight_factor!=0.
                or beam_dead_factors is None or friction_contact is None or recover_plate_sections
                or continuity_pairs or embedded_beam_names or conforming_cut_x_m or conforming_cut_y_m
                or physical_section_options is not None or local_control_volumes or discrete_strip_plans
                or conform_local_strips
                or contact_policy not in ('auto','ASDimplex')):
            raise NetworkError('Rede contínua: confirmar cota comum; auditoria bruta espacial, peso por união, contacto explícito; sem cortes, nervuras ou recuperação de secções legadas.')
        from .network_continuous_solver import solve_network_continuous
        result=solve_network_continuous(name,pads,beams,loads,sources=spatial_actions,
            beam_dead_factors=beam_dead_factors,friction_contact=friction_contact,
            step=experimental_continuous_shell_step,workers=experimental_continuous_workers,contact_dofs=asd_ground_dofs,response_checkpoint_dir=response_checkpoint_dir,joint_extension_m=experimental_continuous_joint_extension_m,joint_conforming=experimental_continuous_joint_conforming,joint_conforming_members=experimental_continuous_joint_conforming_members)
        result.union_audit=union_audit
        return result
    embedded_groups=[];joint_points={}
    if diagnostic_embedded_joints is not None:
        if (mesh_engine!='native_mixed' or not recover_plate_sections or not spatial_actions or friction_contact is None
                or contact_policy!='ASDimplex' or case_workers!=1 or response_checkpoint_dir is not None
                or experimental_union_weight or continuity_pairs or discrete_strip_plans or physical_section_options is not None
                or local_control_volumes or conforming_cut_x_m or conforming_cut_y_m or conform_local_strips):
            raise NetworkError('Ligações interpoladas: diagnóstico nativo bruto explícito, serial, ASDimplex, sem cache ou outras restrições.')
        from .native_joint_wrench import plan_embedded
        embedded_groups,joint_points=plan_embedded(pads,beams,diagnostic_embedded_joints)
    weight_plan={}; weight_audit=None
    if experimental_union_weight:
        if not spatial_actions or not recover_plate_sections or self_weight_factor or local_control_volumes or physical_section_options or discrete_strip_plans or conforming_cut_x_m or conforming_cut_y_m:
            raise NetworkError("Peso união: variante bruta espacial, sem cortes/volumes locais, peso das placas aplicado por área.")
        from .network_concrete_weight import plan_weight
        weight_plan,weight_audit=plan_weight(pads,beams)
    _validate(pads,beams,loads,grid=8,
              allow_single_merged=(bool(merged_plate_groups) or allow_independent) and len(pads)==1 and
                  all(b.internal_rib for b in beams),continuity_pairs=continuity_pairs)
    interfaces={};mu_upper=0.
    if friction_contact is not None:
        friction_contact.validate()
        if merged_plate_groups and friction_contact.by_pad:raise NetworkError("União de áreas: contacto heterogéneo exige modelo por subdomínios; não homogeneizar.")
        interfaces={p.name:friction_contact.for_pad(p.name) for p in pads}
        mu_upper=max(f.mu for f in interfaces.values())
    if len(pads)>20:
        raise NetworkError('OpenSeesPy: máximo experimental de 20 sapatas por rede; subdivida e valide a interligação.')
    if any(type(v) is not int or v<2 or v>24 or v%2 for v in (nx,ny)):
        raise NetworkError('OpenSeesPy: malhas nx/ny devem ser números pares entre 2 e 24.')
    if not (isfinite(self_weight_factor) and self_weight_factor>=0):
        raise NetworkError('Peso próprio inválido.')
    try:
        ops = load_opensees()
    except RuntimeError as exc:
        raise NetworkError(str(exc)) from exc
    if any(not isfinite(float(x)) for x in (*conforming_cut_x_m,*conforming_cut_y_m)):
        raise NetworkError('Corte conforme: estação não finita.')
    physical_plan=[]
    if physical_section_options is not None:
        physical_plan,physical_x,physical_y=plan_physical_sections(
            pads,beams,spatial_actions,physical_section_options)
        conforming_cut_x_m=tuple(sorted(set((*conforming_cut_x_m,*physical_x))))
        conforming_cut_y_m=tuple(sorted(set((*conforming_cut_y_m,*physical_y))))
    requested_conforming_x=conforming_cut_x_m
    requested_conforming_y=conforming_cut_y_m
    if local_control_volumes:
        if any(abs(p.angle_deg)>1e-8 for p in pads):
            raise NetworkError('Volumes fechados: placas rodadas não suportadas.')
        conforming_cut_x_m=tuple(sorted(set((*conforming_cut_x_m, *(z for v in local_control_volumes for z in (v.x_min_m,v.x_max_m))))))
        conforming_cut_y_m=tuple(sorted(set((*conforming_cut_y_m, *(z for v in local_control_volumes for z in (v.y_min_m,v.y_max_m))))))
    strip_mesh_audit=[];strip_specs_by_pad={}
    if conform_local_strips:
        if not discrete_strip_plans:raise NetworkError("Malha de faixas: exige planos físicos explícitos.")
        if not spatial_actions or not recover_plate_sections:raise NetworkError("Malha de faixas: exige ações espaciais e recuperação de secções.")
        owners={m:u["name"] for u in union_audit for m in u.get("members",[])}
        for spec in discrete_strip_plans:strip_specs_by_pad.setdefault(owners.get(spec["member"],spec["member"]),[]).append(spec)
    if mesh_engine not in ("legacy_reference", "native_block2d", "native_mixed"):
        raise NetworkError("Gerador de malha desconhecido; não há fallback.")
    if mesh_engine in ("native_block2d","native_mixed"):
        from .network_native_mesh import select_native_mesh, select_native_mixed
        if auto_mesh_recovery or conform_local_strips or polygon_floor_divisions!=32:
            raise NetworkError("Motor nativo: desativar recuperação legada e modos de malha não qualificados.")
        if mesh_engine=="native_mixed":
            if continuity_pairs or conforming_cut_x_m or conforming_cut_y_m or strip_specs_by_pad or local_control_volumes or physical_section_options or discrete_strip_plans or experimental_union_weight:
                raise NetworkError("Motor misto: cortes, interfaces distintas e peso alternativo não qualificados; resultados brutos apenas.")
            if not spatial_actions or not recover_plate_sections:raise NetworkError("Motor misto: exige ações espaciais e recuperação bruta de campos.")
            mesh,mesh_audit=select_native_mixed(pads,nx,ny,beams,max_nodes=native_max_nodes,triangle_step_m=native_triangle_step_m,**({"diagnostic_joint_points":joint_points} if embedded_groups else {}))
        else:
            mesh,mesh_audit=select_native_mesh(pads,nx,ny,beams,max_nodes=native_max_nodes,conforming_cut_x_m=conforming_cut_x_m,conforming_cut_y_m=conforming_cut_y_m,continuity_pairs=continuity_pairs,strip_specs_by_pad=strip_specs_by_pad)
    else:
        mesh,mesh_audit=_select_network_mesh(
        pads,nx,ny,beams,automatic=auto_mesh_recovery,conforming_cut_x_m=conforming_cut_x_m,
        conforming_cut_y_m=conforming_cut_y_m,continuity_pairs=continuity_pairs,adaptive=True,strip_specs_by_pad=strip_specs_by_pad,strip_mesh_audit=strip_mesh_audit,polygon_floor_divisions=polygon_floor_divisions)
    if conform_local_strips:mesh_audit["strip_conformity_plan"]=strip_mesh_audit
    nodes,quads,centers,junctions=mesh
    if embedded_groups:
        from .native_joint_wrench import resolve_embedded
        embedded_groups,junctions=resolve_embedded(embedded_groups,pads,nodes,junctions)
        mesh_audit['diagnostic_embedded_joints']=embedded_groups
        mesh_audit['generator']+='__EMBEDDED_JOINT_DEV39_DIAGNOSTIC'
        mesh_audit['design_eligible']=False
    from .convergence_audit import mesh_fingerprint
    mesh_audit['physical_plates']=mesh_fingerprint(pads,nodes,quads)
    if conform_local_strips:
        from .local_mesh_evidence import audit_normal_patches
        patches=audit_normal_patches(pads,nodes,quads,strip_specs_by_pad)
        if patches:mesh_audit['normal_patch_audit']=patches
    nx,ny=mesh_audit['used']
    report('Preparação MEF',detail=f'Malha {nx} × {ny}: {len(nodes)} nós, {len(quads)} elementos')
    from .network_interfaces import validated_continuity_pairs
    def is_rect(q):
        if len(q)!=5:return False
        a,b,c,d=[nodes[t-1] for t in q[1:]]
        return abs((b.x-a.x)*(d.x-a.x)+(b.y-a.y)*(d.y-a.y))<1e-9 and hypot(a.x+c.x-b.x-d.x,a.y+c.y-b.y-d.y)<1e-8
    triangle_pads={q[0] for q in quads if len(q)==4}
    adaptive_pads={q[0] for q in quads if len(q)==5 and not is_rect(q)}
    from .network_polygon_mesh import is_oblique
    for p in pads:
        if is_oblique(p.footprint_local) and spatial_actions is None:
            raise NetworkError('Malha poligonal: exige aplicação espacial das ações.')
    interface_ties=validated_continuity_pairs(pads,nodes,continuity_pairs)
    if type(asd_ground_dofs) is not int or asd_ground_dofs not in (3,6):raise NetworkError('GDL do terreno ASDimplex: exige 3 ou 6.')
    contact_attempts=_contact_attempts(friction_contact,interface_ties,contact_policy)
    if weight_audit is not None:mesh_audit['experimental_union_weight']=weight_audit
    # Geometry audit only: never alter loads, stiffness or numerical acceptance.
    from .model_overlap import audit_model_overlap
    from shapely.errors import ShapelyError
    try:
        mesh_audit['concrete_overlap']=audit_model_overlap(pads,beams)
    except (NetworkError,ValueError,ArithmeticError,ShapelyError) as exc:
        mesh_audit['concrete_overlap']=dict(status='POR VERIFICAR',scope=str(exc),volume_available=False)
    mesh_audit['contact_policy']=contact_policy
    mesh_audit['asd_ground_dofs']=asd_ground_dofs
    mesh_audit['contact_attempt_schedule']=[list(v) for v in contact_attempts]
    if len(nodes)>(native_max_nodes if mesh_engine in ("native_block2d","native_mixed") else 8000):
        raise NetworkError("OpenSeesPy: excedido orçamento de nós definido para o gerador selecionado.")
    lookup={p.name:i for i,p in enumerate(pads)}
    rows={}
    for a in loads:
        key=(a.case,a.kind)
        if a.pad in rows.setdefault(key,{}):
            raise NetworkError(f'Reação duplicada de {a.pad} na combinação {a.case}.')
        rows[key][a.pad]=a
    # Segmentar nervuras incrementais em TODOS os nós ShellMITC4 do eixo.
    # Uma viga de ponta a ponta não transfere a rigidez à placa ao longo do vão.
    rib_segments={}
    for ii,b in enumerate(beams):
        if not b.internal_rib:continue
        p=pads[lookup[b.start]]
        x0,y0=b.start_x,b.start_y;x1,y1=b.end_x,b.end_y
        length=hypot(x1-x0,y1-y0)
        if length<.2 or min(abs(x1-x0),abs(y1-y0))>1e-8:
            raise NetworkError(f'Nervura {b.name}: eixo inválido ou não ortogonal.')
        dx=(x1-x0)/length;dy=(y1-y0)/length
        path=[]
        for n in nodes:
            if n.pad!=lookup[b.start]:continue
            t=(n.x-x0)*dx+(n.y-y0)*dy
            dev=abs((n.x-x0)*dy-(n.y-y0)*dx)
            if dev<1e-7 and -1e-7<=t<=length+1e-7:
                path.append((max(0.,min(length,t)),n.tag))
        path.sort()
        if len(path)<2 or abs(path[0][0])>1e-7 or abs(path[-1][0]-length)>1e-7:
            raise NetworkError(f'Nervura {b.name}: malha sem nós físicos nas extremidades.')
        if any(t1-t0<.01 for (t0,_),(t1,_) in zip(path,path[1:])):
            raise NetworkError(f'Nervura {b.name}: segmento excessivamente curto na malha.')
        rib_segments[ii]=[(a[1],z[1]) for a,z in zip(path,path[1:])]
    active_beams=sum(not b.internal_rib or b.h>pads[lookup[b.start]].h+1e-8 for b in beams)
    nominal_strips=len(beams)-active_beams
    beam_lengths={}
    for ii,b in enumerate(beams):
        beam_lengths[ii]=_beam_geometry(b,pads[lookup[b.start]],pads[lookup[b.end]])[0]
    spatial_by_case={}
    if spatial_actions is not None:
        for src in spatial_actions:
            spatial_by_case.setdefault((src.case,src.kind),[]).append(src)
        if set(spatial_by_case)!=set(rows):
            missing=set(rows)-set(spatial_by_case)
            extra=set(spatial_by_case)-set(rows)
            raise NetworkError(f'Acções espaciais incompletas / combinações extra: {missing} / {extra}.')
    store=None
    if response_checkpoint_dir is not None:
        from .response_checkpoint import ResponseStore
        store=ResponseStore(response_checkpoint_dir,ops_version=ops.version(),model=dict(
            name=name,pads=pads,beams=beams,mesh_audit=mesh_audit,nodes=nodes,quads=quads,
            friction_contact=friction_contact,self_weight_factor=self_weight_factor,max_iterations=max_iterations,
            recover_plate_sections=recover_plate_sections,continuity_pairs=continuity_pairs,union_audit=union_audit,
            physical_plan=physical_plan,local_control_volumes=local_control_volumes,
            discrete_strip_plans=discrete_strip_plans,conform_local_strips=conform_local_strips,
            spatial_mode=spatial_actions is not None,contact_policy=contact_policy,
            asd_ground_dofs=asd_ground_dofs,experimental_union_weight=experimental_union_weight,
            conforming_cut_x_m=conforming_cut_x_m,conforming_cut_y_m=conforming_cut_y_m,
            physical_section_options=physical_section_options))
    if type(case_workers) is not int or not 1<=case_workers<=4:
        raise NetworkError('Processos MEF por conjunto: exigir inteiro entre 1 e 4.')
    context=dict(
        adaptive_pads=adaptive_pads,
        triangle_pads=triangle_pads,
        asd_ground_dofs=asd_ground_dofs,
        beam_lengths=beam_lengths,
        beams=beams,
        centers=centers,
        conform_local_strips=conform_local_strips,
        contact_attempts=contact_attempts,
        discrete_strip_plans=discrete_strip_plans,
        experimental_union_weight=experimental_union_weight,
        friction_contact=friction_contact,
        interface_ties=interface_ties,
        interfaces=interfaces,
        junctions=junctions,
        diagnostic_embedded_joints=embedded_groups,
        local_control_volumes=local_control_volumes,
        lookup=lookup,
        max_iterations=max_iterations,
        mu_upper=mu_upper,
        nodes=nodes,
        pads=pads,
        physical_plan=physical_plan,
        physical_section_options=physical_section_options,
        quads=quads,
        recover_plate_sections=recover_plate_sections,
        requested_conforming_x=requested_conforming_x,
        requested_conforming_y=requested_conforming_y,
        rib_segments=rib_segments,
        self_weight_factor=self_weight_factor,
        union_audit=union_audit,
        weight_plan=weight_plan,
    )
    from .case_parallel import evaluate_cases
    def tasks():
        for index,(key,by_pad) in enumerate(sorted(rows.items())):
            sources=spatial_by_case.get(key,[]) if spatial_actions is not None else None
            factor=self_weight_factor if beam_dead_factors is None else beam_dead_factors[key]
            yield (index,len(rows),key,by_pad,sources,factor)
    answers=[]
    report('Análise MEF',0,len(rows),'A preparar execução das variantes')
    for answer in evaluate_cases(context,tasks(),min(case_workers,max(1,len(rows))),store):
        answers.append(answer)
    mesh_audit['case_execution']={'requested_workers':case_workers,'workers':min(case_workers,max(1,len(rows))),
        'variants':len(rows),'mode':'serial' if min(case_workers,len(rows))<=1 else 'processos spawn independentes',
        'scope':'Só respostas brutas; verificações e envolventes permanecem conjuntas.'}
    if store is not None:mesh_audit['response_checkpoint']=store.audit()
    if experimental_union_weight:
        from .model_overlap import audit_union_energy
        mesh_audit['overlap_energy']=audit_union_energy(answers,beams,weight_plan)
    report('Análise MEF',len(rows),len(rows),'Resolução de todas as variantes terminada')
    # Um caso bloqueado invalida a conformidade GLOBAL, mesmo que outros casos
    # tenham convergido numericamente. Nunca reduzir o estado a VERIFICAR.
    overall=('NÃO OK' if any(c.status=='NÃO OK' for c in answers)
             else 'BLOQUEADO' if any(c.status=='BLOQUEADO' for c in answers)
             else 'VERIFICAR')
    res=NetworkResult(name,answers,status=overall,mesh_audit=mesh_audit,
        method=f'OpenSeesPy 3.8 / ShellMITC4 {nx}×{ny} + vigas 3D + '+('ENT vertical' if friction_contact is None else 'ASDimplex / Contact3D normal+tangencial (refinamento incremental)')+'; análise REAL',
        warnings=[
          ('Contacto vertical ENT: Hx/Hy/Mz BLOQUEADOS.' if friction_contact is None else
           'Contacto 3D acoplado ASDimplex / Contact3D sem coesão — NUMÉRICO e EXPERIMENTAL, sem aprovação GEO; '+friction_contact.reference),
          'As sapatas são placas elásticas lineares não fendilhadas, com Ecm e nu por sapata; conferir propriedades reais e rigidez.',
          'Ligações a nós físicos quando definidos, com linhas de malha locais; legado usa centros geométricos.',
          ('Modo legado: resultantes aplicadas no centro da sapata.' if spatial_actions is None else
           'Modo espacial auditado: acções de origem aplicadas ao longo dos troços/nós físicos, equivalentes estáticas verificadas.'),
          'Regiões D, offsets verticais, juntas, rigidez de ligação e ancoragens não dimensionados.',
          ('EXPERIMENTAL: peso de betão por união geométrica, cargas nodais consistentes, sem validação de rigidez ou dimensionamento.' if experimental_union_weight else 'Vigas exteriores: peso próprio uniforme aplicado por eleLoad; N aplicado por sapata exclui peso distribuído das vigas. Nervuras internas conservam aproximação nodal.'),
          'A área de contacto depende da malha. Exigir estudo de sensibilidade de malha e ks.',
          'Contacto: política '+contact_policy+'; tentativas '+str(contact_attempts)+'. Cada tentativa parte de estado inicial; mesmos parâmetros e tolerâncias de aceitação.',
          'Contorno físico opcional: sem furos ou arestas curvas; malha oblíqua experimental, placa elástica isotrópica, GEO/EC2 pendentes.',
          'Pressões efectivas de Winkler, não resistência GEO nem assentamento geotécnico validado.',
          'Não constitui dimensionamento EC2 completo: flexão, corte, punçoamento, ancoragens, ligações, fissuração e ELS pendentes.',
          ('Recuperação opcional ShellMITC4: cortes de triagem com médias de Gauss; não equivalem a esforços EC2 convergidos.'
           if recover_plate_sections else 'Recuperação de esforços das placas não solicitada; executar auditoria local específica.'),
          'Conferir convenção de eixos XYZ das reacções de origem e combinações simultâneas antes de interpretar tracções.'
        ])
    overlap=mesh_audit['concrete_overlap']
    if overlap.get('nominal_duplicate_volume_m3',0.) and not experimental_union_weight:
        res.warnings.append('Sobreposição nominal viga–placa/viga–viga: '
            f"{overlap['nominal_duplicate_volume_m3']:.3f} m³, sob hipótese de cotas comuns. "
            'Rever peso próprio, rigidez e geometria física; nenhum ajuste aplicado.')
    elif overlap.get('status')=='POR VERIFICAR':
        res.warnings.append('Diagnóstico de sobreposição geométrica indisponível: '+overlap.get('scope',''))
    if mesh_audit['recovered']:
        res.warnings.insert(0,'RECUPERAÇÃO DE MALHA: solicitada '+ '×'.join(map(str,mesh_audit['requested']))+
            '; usada '+'×'.join(map(str,mesh_audit['used']))+'. Geometria e critérios preservados; não equivale a estudo de convergência.')
    if any(b.internal_rib for b in beams):
        res.warnings.insert(0,'VIGAS INTERNAS: perfis elásticos dos segmentos e amostras fixas a 25/50/75% recuperados; cortes de placa coincidentes publicados SEPARADAMENTE quando solicitado. Viga+placa não somados sem transformação e transporte de momentos. '
            'Faixa com h=placa não acrescenta rigidez; nervura inferior h>placa '
            'é APENAS volume incremental discretizado em barras excêntricas, com interface perfeita à casca. '
            'A torção, o esforço transverso, a deformação por corte, os esforços locais, a ligação e EC2 '
            'carecem de validação. Peso extra aplicado em pontos extremos pelo adaptador (aproximação).')
    if union_audit:
        res.warnings.insert(0,'UNIÃO MONOLÍTICA EXPLÍCITA: '+str(len(union_audit))+
                            ' placa(s) física(s), sem dupla contagem de solo/betão; '+
                            'rever detalhe das ligações e regiões D conforme EC2.')
        res.union_audit=union_audit
        if any(is_oblique(p.footprint_local) for p in pads):
            res.warnings.append('União oblíqua experimental: assentamento = máximo descendente nodal; rotações no nó de referência interior. Cortes EC2 não qualificados; exigir convergência da malha.')
    if mesh_engine in ("native_block2d","native_mixed"):
        res.status="BLOQUEADO"
        res.method=("OpenSeesPy 3.8 / malha nativa Q4/T3 + vigas 3D; Gate 4A experimental" if mesh_engine=="native_mixed" else res.method+"; malha nativa block2D (Gate 4A experimental)")
        res.warnings.insert(0,"Malha nativa em qualificação: resultados brutos, sem crédito resistente ou aprovação estrutural.")
    return res



def _solve_prepared_case(context, task, ops, spatial_geometry):
    """One virgin native domain; geometry prepared for the full case set."""
    adaptive_pads=context['adaptive_pads']
    triangle_pads=context.get("triangle_pads",set())
    asd_ground_dofs=context['asd_ground_dofs']
    beam_lengths=context['beam_lengths']
    beams=context['beams']
    centers=context['centers']
    conform_local_strips=context['conform_local_strips']
    contact_attempts=context['contact_attempts']
    discrete_strip_plans=context['discrete_strip_plans']
    experimental_union_weight=context['experimental_union_weight']
    friction_contact=context['friction_contact']
    interface_ties=context['interface_ties']
    interfaces=context['interfaces']
    junctions=context['junctions']
    embedded_groups=context.get('diagnostic_embedded_joints',[])
    local_control_volumes=context['local_control_volumes']
    lookup=context['lookup']
    max_iterations=context['max_iterations']
    mu_upper=context['mu_upper']
    nodes=context['nodes']
    pads=context['pads']
    physical_plan=context['physical_plan']
    physical_section_options=context['physical_section_options']
    quads=context['quads']
    recover_plate_sections=context['recover_plate_sections']
    requested_conforming_x=context['requested_conforming_x']
    requested_conforming_y=context['requested_conforming_y']
    rib_segments=context['rib_segments']
    self_weight_factor=context['self_weight_factor']
    union_audit=context['union_audit']
    weight_plan=context['weight_plan']
    case_index, case_count, (case,kind), by_pad, sources, dead_factor=task
    answers=[]
    # Single iteration preserves all early rejection paths.
    for _case in (None,):
        if len(by_pad)!=len(pads):
            missing=[p.name for p in pads if p.name not in by_pad]
            answers.append(NetworkCaseResult(case,kind,'BLOQUEADO',
                'Combinação concomitante incompleta: '+', '.join(missing)))
            continue
        if friction_contact is None and any(abs(a.Hx_kN)+abs(a.Hy_kN)+abs(a.Mz_kNm)>1e-7 for a in by_pad.values()):
            descriptions='; '.join(f'{a.pad}: Hx={a.Hx_kN:+.3f}, Hy={a.Hy_kN:+.3f} kN, '
                f'Mz={a.Mz_kNm:+.3f} kNm' for a in by_pad.values()
                if abs(a.Hx_kN)+abs(a.Hy_kN)+abs(a.Mz_kNm)>1e-7)
            answers.append(NetworkCaseResult(case,kind,'BLOQUEADO',
                'OpenSeesPy vertical 3D sem atrito/deslizamento/torção: '+descriptions))
            continue
        applied={}
        for p in pads:
            a=by_pad[p.name]
            own=self_weight_factor*footprint_area(p)*p.h*p.gamma_kN_m3
            gcx,gcy=footprint_centroid(p)
            applied[p.name]=[a.N_kN+own,
                             a.Mx_kNm+own*(gcy-p.y),a.My_kNm+own*(gcx-p.x),
                             a.Hx_kN,a.Hy_kN,a.Mz_kNm]
        distributed_weights={}; equivalent_weights={}
        factor=float(dead_factor)
        if not isfinite(factor) or factor<0:raise NetworkError("Factor do peso da viga inválido.")
        for ib,b in enumerate(beams):
            if not b.internal_rib:
                if experimental_union_weight:
                    from .network_concrete_weight import equivalent_load
                    equivalent_weights[ib]=equivalent_load(weight_plan[ib],factor)
                else:distributed_weights[ib]=factor*b.b*b.h*b.gamma_kN_m3
                continue
            weight=self_weight_factor*b.b*(max(0.,b.h-pads[lookup[b.start]].h) if b.internal_rib else b.h)*b.gamma_kN_m3*beam_lengths[ib]/2
            applied[b.start][0]+=weight
            applied[b.end][0]+=weight
        total=sum(v[0] for v in applied.values())
        mx=sum(applied[p.name][0]*p.y+applied[p.name][1] for p in pads)
        my=sum(applied[p.name][0]*p.x+applied[p.name][2] for p in pads)
        physical_sources=sources
        physical_commands={};physical_audit=[]
        if physical_sources is not None:
            try:
                _verify_spatial_resultants(pads,physical_sources,applied)
                physical_commands,physical_audit=_spatial_nodal_equivalents(
                    pads,nodes,quads,physical_sources,prepared=spatial_geometry)
                _verify_source_nodal_transfer(pads,physical_sources,physical_audit)
                # Auditar novamente os momentos após interpolação na malha.
                nodal={p.name:[0.]*6 for p in pads}
                for node in nodes:
                    if node.tag not in physical_commands:continue
                    aN,aMx,aMy,aHx,aHy,aMz=physical_commands[node.tag]
                    p=pads[node.pad];acc=nodal[p.name]
                    acc[0]+=aN
                    acc[1]+=aMx+aN*(node.y-p.y)
                    acc[2]+=aMy+aN*(node.x-p.x)
                    acc[3]+=aHx;acc[4]+=aHy
                    acc[5]+=aMz+(node.x-p.x)*aHy-(node.y-p.y)*aHx
                for pad in nodal:
                    ref=applied[pad]
                    for label,a,b in zip(('N','Mx','My','Hx','Hy','Mz'),
                                          nodal[pad],ref):
                        if abs(a-b)>max(1e-5,1e-7*max(abs(a),abs(b),1.)):
                            raise NetworkError(f'{pad}: erro de consistência nodal em {label}: '
                                               f'{a:.6f} vs {b:.6f}.')
            except NetworkError as exc:
                answers.append(NetworkCaseResult(case,kind,'BLOQUEADO',str(exc)))
                continue
        # Element loads are separate from pad nodal loads and physical sources.
        # Account for their true centroid in the independent global balance.
        for ib,q in distributed_weights.items():
            b=beams[ib]; pa,pb=pads[lookup[b.start]],pads[lookup[b.end]]
            ax,ay=(b.start_x,b.start_y) if b.start_node else (pa.x,pa.y)
            bx,by=(b.end_x,b.end_y) if b.end_node else (pb.x,pb.y)
            W=q*beam_lengths[ib];total+=W;mx+=W*(ay+by)/2;my+=W*(ax+bx)/2
        for ib,(_,_,ga,gb) in equivalent_weights.items():
            b=beams[ib]; pa,pb=pads[lookup[b.start]],pads[lookup[b.end]]
            ax,ay=(b.start_x,b.start_y) if b.start_node else (pa.x,pa.y)
            bx,by=(b.end_x,b.end_y) if b.end_node else (pb.x,pb.y)
            for x,y,g in ((ax,ay,ga),(bx,by,gb)):
                total-=g[2];mx-=g[2]*y+g[3];my+=-g[2]*x+g[4]
        # Necessary global Coulomb bounds; never interpret them as a
        # sufficient GEO/sliding verification. No cohesion or anchor.
        if friction_contact is not None:
            htx=sum(a.Hx_kN for a in by_pad.values())
            hty=sum(a.Hy_kN for a in by_pad.values())
            if hypot(htx,hty)>mu_upper*max(0.,total)+1e-7:
                answers.append(NetworkCaseResult(case,kind,'NÃO OK',
                    'Limite NECESSÁRIO de atrito global excedido: '
                    f'|H|={hypot(htx,hty):.3f} kN > mu*Nef='
                    f'{mu_upper*max(0.,total):.3f} kN. '
                    'Não existe equilíbrio sem outro mecanismo resistente demonstrado.',
                    total_down_kN=total))
                continue
            mtz=sum(a.Mz_kNm+p.x*a.Hy_kN-p.y*a.Hx_kN
                    for p in pads for a in (by_pad[p.name],))
            from .network_interfaces import boundary
            max_radius=max(hypot(x,y) for p in pads for x,y in boundary(p))
            if abs(mtz)>mu_upper*max(0.,total)*max_radius+1e-7:
                answers.append(NetworkCaseResult(case,kind,'NÃO OK',
                    'Limite NECESSÁRIO torsor global excedido, sem '
                    'mecanismo resistente demonstrado.',total_down_kN=total))
                continue
        reason=_preflight_global(pads,total,mx,my)
        if reason:
            answers.append(NetworkCaseResult(case,kind,'NÃO OK',reason,total_down_kN=total))
            continue
        # IMPL-EX can leave a residual shear on newly opened contact nodes.
        # Retry a rejected contact/convergence case from a virgin model,
        # refining the load path; do not project or clip its reactions.
        for attempt,(contact_method,steps) in enumerate(contact_attempts):
            if attempt:
                previous=answers[-1]
                if previous.status=='VERIFICAR' or not any(marker in previous.reason for marker in ('Lei de atrito excedida','não convergiu no incremento','Tracção fictícia','Equilíbrio das equações nodais livres falhou','Contacto3D: lei normal incompatível')):break
                answers.pop()
            report('Análise MEF',case_index,case_count,f'{case} · {kind} — tentativa {attempt+1}: {contact_method}, {steps} incrementos')
            ops.wipe()
            provisional_case_index=None
            try:
                ops.model('basic','-ndm',3,'-ndf',6)
                for k,p in enumerate(pads):
                    ops.section('ElasticMembranePlateSection',100+k,p.Ecm_MPa*1000.,p.nu,p.h,0.)
                for n in nodes:
                    ops.node(n.tag,n.x,n.y,0.)
                    gtag=100000+n.tag
                    if contact_method!='Contact3D':
                        # ASDimplex transmits only three translations. ENT
                        # retains equal 6-GDL nodes; Contact3D unchanged.
                        ground_dofs=asd_ground_dofs if contact_method=='ASDimplex' else 6
                        if ground_dofs==3:ops.model('basic','-ndm',3,'-ndf',3)
                        ops.node(gtag,n.x,n.y,0.)
                        ops.fix(gtag,*([1]*ground_dofs))
                        if ground_dofs==3:ops.model('basic','-ndm',3,'-ndf',6)
                    # Ground->plate: ENT resisting only negative Z displacement.
                    if friction_contact is None:
                        ops.uniaxialMaterial('ENT',200000+n.tag,pads[n.pad].ks_kN_m3*n.area)
                        ops.element('zeroLength',300000+n.tag,gtag,n.tag,
                                    '-mat',200000+n.tag,'-dir',3)
                    elif contact_method=='Contact3D':
                        ops.model('basic','-ndm',3,'-ndf',3)
                        ops.node(gtag,n.x,n.y,0.)
                        ops.fix(gtag,1,1,1)
                        aux=700000+n.tag
                        ops.node(aux,n.x,n.y,0.)
                        ops.equalDOF(n.tag,aux,1,2,3)
                        interface = interfaces[pads[n.pad].name]
                        _install_friction_contact(ops, 'Contact3D', 300000+n.tag, gtag, aux,
                            pads[n.pad].ks_kN_m3*n.area, interface.kt_kN_m3*n.area, interface.mu)
                        ops.model('basic','-ndm',3,'-ndf',6)
                    else:
                        interface = interfaces[pads[n.pad].name]
                        _install_friction_contact(ops, 'ASDimplex', 300000+n.tag, gtag, n.tag,
                            pads[n.pad].ks_kN_m3*n.area, interface.kt_kN_m3*n.area, interface.mu)
                # Only expressly declared monolithic seams, with identical
                # physical boundary coordinates and conforming ShellMITC4 nodes.
                # Both shell patches keep their own soil tributary areas;
                # springs at coincident positions are in parallel, not doubled.
                for master,slave,foundation_a,foundation_b in interface_ties:
                    ops.equalDOF(master,slave,1,2,3,4,5,6)
                for ii, (k,*tags) in enumerate(quads):
                    if len(tags)==4:ops.element("ShellMITC4",400000+ii,*tags,100+k)
                    elif len(tags)==3:ops.element("ASDShellT3",400000+ii,*tags,100+k)
                    else:raise NetworkError("Topologia de casca não suportada.")
                # Merely numerical in-plane restraints; horizontal loads are rejected.
                if friction_contact is None:
                    for center in centers:
                        ops.fix(center,1,1,0,0,0,1)
                ops.geomTransf('Linear',10,0.,0.,1.)
                for g in embedded_groups:
                    ops.node(g['master'],*g['anchor'],0.)
                    ops.element('ASDEmbeddedNodeElement',g['element'],g['master'],*g['retained'],'-rot','-K',g['penalty'])
                rib_tags={}
                for ii,b in enumerate(beams):
                    L,A,E,G,J,Iy,Iz=_beam_geometry(b,pads[lookup[b.start]],pads[lookup[b.end]])
                    if not b.internal_rib:
                        ops.element('elasticBeamColumn',500000+ii,junctions[ii,'A'],
                                   junctions[ii,'B'],A,E,G,J,Iy,Iz,10)
                        continue
                    if A<1e-10:
                        rib_tags[ii]=[] # Faixa de placa com espessura igual: sem betão extra.
                        continue
                    # A ligação à membrana da placa é imposta via offset rígido
                    # ao centróide da secção adicional; não acrescentar a faixa
                    # de betão já representada por ShellMITC4.
                    offset=-b.h/2.
                    transformation=1000+ii
                    ops.geomTransf('Linear',transformation,0.,0.,1.,'-jntOffset',
                                  0.,0.,offset,0.,0.,offset)
                    rib_tags[ii]=[]
                    for seg,(a,z) in enumerate(rib_segments[ii]):
                        tag=600000+1000*ii+seg
                        ops.element('elasticBeamColumn',tag,a,z,A,E,G,J,Iy,Iz,transformation)
                        rib_tags[ii].append(tag)
                ops.timeSeries('Linear',1)
                ops.pattern('Plain',1,1)
                for ib,q in distributed_weights.items():
                    if q:ops.eleLoad('-ele',500000+ib,'-type','-beamUniform',0.,-q,0.)
                for ib,(_,_,ga,gb) in equivalent_weights.items():
                    for side,g in (("A",ga),("B",gb)):ops.load(junctions[ib,side],*g.tolist())
                if physical_sources is None:
                    for k,p in enumerate(pads):
                        N,Mx,My,Hx,Hy,Mz=applied[p.name]
                        # Legado: resultante aplicada no centro da fundação.
                        ops.load(centers[k],Hx,Hy,-N,-Mx,My,Mz)
                else:
                    for tag,(N,Mx,My,Hx,Hy,Mz) in physical_commands.items():
                        ops.load(tag,Hx,Hy,-N,-Mx,My,Mz)
                ops.constraints('Transformation')
                ops.numberer('RCM')
                try: ops.system('UmfPack')
                except Exception: ops.system('SparseGeneral','-piv')
                norm_tol=max(1e-7,1e-8*max(1.,abs(total),
                    sum(abs(a.Hx_kN)+abs(a.Hy_kN) for a in by_pad.values())))
                ops.test('NormUnbalance',norm_tol,max_iterations)
                ops.algorithm('Newton')
                ops.integrator('LoadControl',1./steps)
                ops.analysis('Static')
                success=0
                iterations=0
                failed_step=0
                for step in range(1,steps+1):
                    report('Análise MEF',case_index,case_count,f'{case} · {kind} — {contact_method}, incremento {step}/{steps}')
                    success=ops.analyze(1)
                    iterations+=int(ops.testIter())
                    if success:
                        failed_step=step
                        break
                # Contact3D updates its sliding history at commit. Re-equilibrate
                # at unchanged load after the last commit; acceptance still
                # requires the independent normal, friction and nodal audits.
                hold_steps=0
                if not success and contact_method=='Contact3D':
                    ops.integrator('LoadControl',0.)
                    for hold_index in range(3):
                        report('Análise MEF',case_index,case_count,f'{case} · reequilíbrio {hold_index+1}/3')
                        success=ops.analyze(1);iterations+=int(ops.testIter());hold_steps+=1
                        if success:
                            failed_step=steps+hold_steps
                            break
                if success:
                    answers.append(NetworkCaseResult(case,kind,'NÃO OK',
                        f'OpenSeesPy real não convergiu no incremento {failed_step}/{steps} '
                        f'(code={success}); não publicar pressões.',
                        total_down_kN=total,iterations=iterations))
                    continue
                report('Análise MEF',case_index,case_count,f'{case} · {kind} — recuperação e auditoria de esforços')
                if friction_contact is not None: ops.reactions()
                per_pad=[]
                contact_map=[]
                rn=rmx=rmy=0.
                for k,p in enumerate(pads):
                    pnodes=[n for n in nodes if n.pad==k]
                    ps=[];r=0.
                    for n in pnodes:
                        dz=float(ops.nodeDisp(n.tag,3))
                        if not isfinite(dz):raise ArithmeticError('Deslocamento não finito no contacto.')
                        if friction_contact is None:
                            pressure=p.ks_kN_m3*max(0.,-dz)
                            reaction=pressure*n.area
                            rx=ry=0.
                        else:
                            ground=100000+n.tag
                            rr=ops.nodeReaction(ground)
                            if rr is None or len(rr)<3 or not all(isfinite(float(x)) for x in rr[:3]):
                                raise ArithmeticError(f'Contacto sem reacção 3D no nó {n.tag}.')
                            rx,ry,reaction=(float(rr[0]),float(rr[1]),float(rr[2]))
                            # Contacto transmite forças, nunca binários resistentes.
                            if len(rr)>=6 and any(abs(float(v))>max(1e-6,1e-8*max(1.,abs(total)))
                                                     for v in rr[3:6]):
                                raise ArithmeticError(f'Momento de contacto espúrio no nó {n.tag}.')
                            ftol=max(1e-6,1e-8*max(1.,abs(total)))
                            if reaction < -ftol:
                                raise ArithmeticError(f'Tracção fictícia de {reaction:.6g} kN no nó {n.tag}.')
                            reaction=max(0.,reaction)
                            if hypot(rx,ry)>interfaces[p.name].mu*reaction+ftol:
                                raise ArithmeticError(f'Lei de atrito excedida no nó {n.tag} ({p.name}): T={hypot(rx,ry):.6g} kN; μRz={interfaces[p.name].mu*reaction:.6g} kN; excesso={hypot(rx,ry)-interfaces[p.name].mu*reaction:.6g} kN; tolerância={ftol:.3g} kN. Resposta constitutiva rejeitada, não é prova de rotura global.')
                            if contact_method=='Contact3D':
                                expected=p.ks_kN_m3*n.area*max(0.,-dz)
                                if abs(reaction-expected)>ftol:
                                    raise ArithmeticError(f'Contacto3D: lei normal incompatível no nó {n.tag}: Rz={reaction:.6g}, Kn·max(-uz,0)={expected:.6g} kN.')
                            pressure=reaction/n.area
                        ps.append((pressure,reaction,n.area))
                        contact_map.append(dict(pad=p.name,node=n.tag,x_m=n.x,y_m=n.y,
                                                q_effective_kPa=pressure,soil_R_kN=reaction,
                                                soil_Rx_kN=rx,soil_Ry_kN=ry,
                                                friction_ratio=(hypot(rx,ry)/(interfaces[p.name].mu*reaction)
                                                    if friction_contact and reaction>1e-9 else 0.),
                                                displacement_Z_mm=1000.*dz,area_m2=n.area,
                                                displacement_X_mm=1000.*float(ops.nodeDisp(n.tag,1)),
                                                displacement_Y_mm=1000.*float(ops.nodeDisp(n.tag,2)),
                                                mu=interfaces[p.name].mu if friction_contact else 0.,
                                                kt_kN_m3=interfaces[p.name].kt_kN_m3 if friction_contact else 0.))
                        r+=reaction
                        rn+=reaction;rmx+=reaction*n.y;rmy+=reaction*n.x
                    area_contact=sum(area for q,_,area in ps if q>1e-7)
                    cf=area_contact/footprint_area(p)
                    from .network_polygon_mesh import is_oblique
                    dx=(min(float(ops.nodeDisp(n.tag,3)) for n in nodes if n.pad==k)
                        if is_oblique(p.footprint_local) else float(ops.nodeDisp(centers[k],3)))
                    rot_x=float(ops.nodeDisp(centers[k],4))
                    rot_y=float(ops.nodeDisp(centers[k],5))
                    status=('SEM CONTACTO — LEVANTAMENTO LOCAL' if cf<1e-8
                            else 'CONTACTO PARCIAL' if cf<1-1e-7 else 'CONTACTO TOTAL')
                    per_pad.append(NetworkPadResult(p.name,applied[p.name][0],r,
                        r-applied[p.name][0],max(q for q,_,_ in ps),cf,-1000*dx,
                        1000*rot_y,-1000*rot_x,status))
                errors=(rn-total,rmx-mx,rmy-my)
                expected_hx=sum(a.Hx_kN for a in by_pad.values())
                expected_hy=sum(a.Hy_kN for a in by_pad.values())
                expected_mz=sum(a.Mz_kNm+p.x*a.Hy_kN-p.y*a.Hx_kN
                                for p in pads for a in (by_pad[p.name],))
                ground_hx=sum(v['soil_Rx_kN'] for v in contact_map)
                ground_hy=sum(v['soil_Ry_kN'] for v in contact_map)
                ground_mz=sum(v['x_m']*v['soil_Ry_kN']-v['y_m']*v['soil_Rx_kN']
                              for v in contact_map)
                h_errors=(ground_hx+expected_hx,ground_hy+expected_hy,ground_mz+expected_mz)
                tolF=max(.02,.005*max(abs(total),1.))
                tolM=max(.03,.005*max(abs(mx),abs(my),abs(total)*max(hypot(p.x,p.y) for p in pads),1.))
                if (abs(errors[0])>tolF or max(abs(errors[1]),abs(errors[2]))>tolM
                    or (friction_contact is not None and (max(abs(h_errors[0]),abs(h_errors[1]))>tolF
                        or abs(h_errors[2])>tolM))):
                    answers.append(NetworkCaseResult(case,kind,'NÃO OK',
                        f'Reações OpenSeesPy não fecham equilíbrio 6D: ΔH/Mz={h_errors} (análise rejeitada).',
                        total_down_kN=total,total_up_kN=rn,
                        residual_N_kN=errors[0],residual_Mx_kNm=errors[1],
                        residual_My_kNm=errors[2]))
                    continue
                bf=[]
                rib_profiles=[]
                node_lookup={n.tag:n for n in nodes}
                for ii,b in enumerate(beams):
                    tags=rib_tags.get(ii)
                    if tags is not None:
                        if tags:
                            from .network_rib_sections import recover_embedded_rib
                            profile=recover_embedded_rib(
                                ops,b,rib_segments[ii],node_lookup,element_tags=tags)
                            profile['slab_h_m']=pads[lookup[b.start]].h
                            profile['Ecm_MPa']=b.Ecm_MPa
                            rib_profiles.append(profile)
                        if tags:
                            first=tuple(float(v) for v in ops.eleResponse(tags[0],'localForce'))
                            last=tuple(float(v) for v in ops.eleResponse(tags[-1],'localForce'))
                            ends=first[:6]+last[6:]
                        else:ends=(0.,)*12 # espessura igual: a placa já representa o betão.
                    else:
                        ends=tuple(float(v) for v in ops.eleResponse(500000+ii,'localForce'))
                    global_force=(tuple(float(v) for v in ops.eleResponse(500000+ii,'globalForce')) if tags is None else ())
                    span_sections=[];span_residual=[]
                    if tags is None:
                        from .beam_span_actions import uniform_span_actions
                        if ii in equivalent_weights:
                            from .network_concrete_weight import recover_sections
                            ea,eb,ga,gb=equivalent_weights[ii]
                            ends=tuple(np.array(ends)-np.r_[ea,eb]);global_force=tuple(np.array(global_force)-np.r_[ga,gb])
                            span_sections,span_residual=recover_sections(weight_plan[ii],factor,ends[:6],ends[6:])
                        else:span_sections,span_residual=uniform_span_actions(ends[:6],ends[6:],beam_lengths[ii],distributed_weights[ii])
                    bf.append(dict(span_sections=span_sections,span_balance_residual=span_residual,
                        experimental_union_weight=(dict(factor=factor,volume_weight_kN=weight_plan[ii]["net_area"]*weight_plan[ii]["density"]*factor,local_polygon_wkt=weight_plan[ii]["polygon"].wkt) if ii in equivalent_weights else None),
                        uniform_weight_kN_m=distributed_weights.get(ii),start=b.start,end=b.end,name=b.name,span_m=beam_lengths[ii],node_A=b.start_node,node_B=b.end_node,
                        global_force_A=global_force[:6],global_force_B=global_force[6:],
                        global_A=(b.start_x,b.start_y) if b.start_node else (pads[lookup[b.start]].x,pads[lookup[b.start]].y),
                        global_B=(b.end_x,b.end_y) if b.end_node else (pads[lookup[b.end]].x,pads[lookup[b.end]].y),
                        end_A=ends[:6],end_B=ends[6:],
                        internal_rib=b.internal_rib,rib_segments=len(tags) if tags is not None else None,
                        extra_h_m=max(0.,b.h-pads[lookup[b.start]].h) if b.internal_rib else None,
                        convention=('Incremento elástico de betão inferior à placa; forças da nervura APENAS (não somar como resultado da faixa ShellMITC4); EC2 por verificar.'
                                    if b.internal_rib else 'OpenSees elasticBeamColumn localForce: [N,Vy,Vz,T,My,Mz], kN/kNm; NÃO é dimensionamento EC2')))
                plate_elements=[];plate_sections=[];plate_warning='';rib_plate_pairs=[];adaptive_fields=[];adaptive_field_error=None
                if recover_plate_sections:
                    from .network_plate_sections import recover_shell_elements, plate_cuts_for_network
                    plate_elements=recover_shell_elements(ops,pads,nodes,quads,exclude_pads=adaptive_pads|triangle_pads)
                    if adaptive_pads:
                        try:adaptive_fields=recover_shell_elements(ops,pads,nodes,quads,only_pads=adaptive_pads)
                        except NetworkError as exc:adaptive_field_error=str(exc)
                    triangle_fields=[]
                    if triangle_pads:
                        from .native_triangle_recovery import recover_native_triangles
                        triangle_fields=recover_native_triangles(ops,pads,nodes,quads)
                        # Keep new fields separate until every downstream Q4 consumer
                        # is qualified. No use of partial field as design evidence.
                        plate_sections=[];unavailable=["T3: cortes e resistência ainda não qualificados"]
                    else:
                        plate_sections,unavailable=plate_cuts_for_network(pads,beams,physical_sources,plate_elements)
                    if rib_profiles:
                        from .network_rib_sections import rib_plate_cut_pairs
                        for rib in rib_profiles:
                            pairs=rib_plate_cut_pairs(rib,plate_elements,sources=physical_sources)
                            rib_plate_pairs.extend(pairs)
                            plate_sections.extend(p['plate_cut'] for p in pairs)
                            unavailable.extend(p['id'] for p in pairs
                                               if p['status']!='TRIAGEM')
                    if adaptive_pads:
                        unavailable.extend(pads[k].name+': malha adaptativa — cortes EC2 não qualificados' for k in sorted(adaptive_pads))
                    if unavailable:
                        plate_warning=(f'{len(unavailable)} secções físicas não avaliáveis: '+
                                       ', '.join(unavailable[:8]))
                    else:
                        plate_warning=('Cortes de triagem calculados; exigir convergência local e EC2. ')
                answers.append(NetworkCaseResult(case,kind,'VERIFICAR',
                    f'OpenSeesPy 3D REAL: {len(nodes)} nós, {len(quads)} placas, {len(beams)} vigas, '
                    f'{len(interface_ties)} pares de nós em continuidade declarada; '
                    f'cargas={"espaciais rastreadas" if sources is not None else "resultantes centrais (legado)"}; ' +
                    ('contacto vertical e horizontal acoplado com auditoria 6D; GEO/EC2 pendentes.'
                     if friction_contact else 'contacto unilateral vertical e equilíbrio verificados. GEO/EC2 pendentes.'),
                    per_pad,total,rn,errors[0],errors[1],errors[2],iterations,bf,contact_map,
                    physical_audit))
                provisional_case_index=len(answers)-1
                answers[-1].plate_elements=plate_elements
                answers[-1].plate_sections=plate_sections
                answers[-1].plate_warning=plate_warning
                answers[-1].rib_profiles=rib_profiles
                answers[-1].rib_plate_pairs=rib_plate_pairs
                answers[-1].subdomain_balance=[]
                answers[-1].conforming_cuts=[]
                answers[-1].local_control_volumes=[]
                discrete_patches=[]
                if recover_plate_sections:
                    if physical_sources is None:
                        actual_nodal_loads={centers[k]:(
                            a[3],a[4],-a[0],-a[1],a[2],a[5])
                            for k,p in enumerate(pads) for a in (applied[p.name],)}
                    else:
                        actual_nodal_loads={n:(v[3],v[4],-v[0],-v[1],v[2],v[5])
                                            for n,v in physical_commands.items()}
                    for ib,(_,_,ga,gb) in equivalent_weights.items():
                        for side,g in (("A",ga),("B",gb)):
                            tag=junctions[ib,side];actual_nodal_loads[tag]=tuple(np.array(actual_nodal_loads.get(tag,(0.,)*6))+g)
                    beam_end_nodes={i:(junctions[i,'A'],junctions[i,'B'])
                                    for i,b in enumerate(beams) if not b.internal_rib}
                    if rib_profiles:
                        from .network_subdomain_balance import audit_rib_control_volumes
                        answers[-1].subdomain_balance=audit_rib_control_volumes(
                            ops,nodes,quads,beams,rib_tags,rib_segments,
                            contact_map,actual_nodal_loads,
                            external_beam_nodes=beam_end_nodes,
                            interface_ties=interface_ties,plate_elements=plate_elements,
                            physical_sources=physical_sources)
                    if requested_conforming_x:
                        from .network_conforming_cuts import recover_conforming_x_sections
                        answers[-1].conforming_cuts = recover_conforming_x_sections(
                            ops,nodes,quads,beams,rib_tags,rib_segments,
                            contact_map,actual_nodal_loads,requested_conforming_x,
                            external_beam_nodes=beam_end_nodes,
                            physical_sources=physical_sources,interface_ties=interface_ties)
                    if requested_conforming_y:
                        from .network_conforming_cuts import recover_conforming_y_sections
                        answers[-1].conforming_cuts.extend(recover_conforming_y_sections(
                            ops,nodes,quads,beams,rib_tags,rib_segments,
                            contact_map,actual_nodal_loads,requested_conforming_y,
                            external_beam_nodes=beam_end_nodes,
                            physical_sources=physical_sources,interface_ties=interface_ties))
                    if local_control_volumes:
                        from .network_local_volumes import recover_local_control_volumes
                        answers[-1].local_control_volumes=recover_local_control_volumes(
                            ops,nodes,quads,beams,rib_tags,rib_segments,
                            contact_map,actual_nodal_loads,local_control_volumes,
                            external_beam_nodes=beam_end_nodes,
                            interface_ties=interface_ties,physical_sources=physical_sources,
                            restrained_nodes=(centers if friction_contact is None else ()))
                    if physical_section_options is not None:
                        from .network_physical_sections import attach_recovered_cuts
                        answers[-1].physical_section_audit=attach_recovered_cuts(
                            physical_plan,answers[-1].conforming_cuts)
                    from .network_nodal_equilibrium import audit_nodal_equilibrium
                    # Only DOF 1,2,6 are artificially restrained at pad centres
                    # when tangential soil stiffness has not been enabled.
                    numerical_restraints = ({tag: (True, True, False, False, False, True)
                                             for tag in centers} if friction_contact is None else {})
                    nodal_check = audit_nodal_equilibrium(
                        ops,nodes,quads,beams,rib_tags,rib_segments,
                        contact_map, actual_nodal_loads,
                        external_beam_nodes=beam_end_nodes,
                        restraint_dofs=numerical_restraints,
                        interface_ties=interface_ties,**({"diagnostic_connectors":embedded_groups} if embedded_groups else {}))
                    answers[-1].nodal_equilibrium = nodal_check
                    if discrete_strip_plans and nodal_check['status']=='EQUILIBRIO_NODAL_LIVRE_CONFORME':
                        from .discrete_strip_patch import patch_audit
                        owners={member:u['name'] for u in union_audit for member in u.get('members',[])}
                        try:
                            discrete_patches=patch_audit(ops,pads,nodes,quads,contact_map,actual_nodal_loads,beams,beam_end_nodes,discrete_strip_plans,owners=owners,interface_ties=interface_ties,has_friction=friction_contact is not None, physical_sources=physical_sources if conform_local_strips else None, source_nodal_rows=physical_audit if conform_local_strips else None)
                        except (ValueError,TypeError,ArithmeticError,KeyError) as exc:
                            discrete_patches=[{**r,'physical_element':owners.get(r['member'],r['member']),'status':'NÃO AVALIÁVEL','reason':str(exc)} for r in discrete_strip_plans]
                    if nodal_check['status'] != 'EQUILIBRIO_NODAL_LIVRE_CONFORME':
                        answers[-1].status = 'BLOQUEADO'
                        answers[-1].reason = ('Equilíbrio das equações nodais livres falhou; '
                                              'não aceitar esforços locais antes de rever MPC, '
                                              'cargas e reacções. ' + answers[-1].reason)
                if friction_contact is not None:
                    from .network_contact_audit import contact_metrics
                    metrics=contact_metrics(contact_map)
                    if metrics['peak_friction_ratio']>=.999:
                        answers[-1].reason+=(' Atrito local saturado; redistribuição admissível se equilíbrio e lei constitutiva respeitados. Deslizamento global por verificar.')
                    answers[-1].horizontal_audit=dict(contact_method=contact_method,increments=steps,hold_steps=hold_steps,force_x_kN=ground_hx,force_y_kN=ground_hy,
                        torsion_z_kNm=ground_mz,residual_Hx_kN=h_errors[0],
                        residual_Hy_kN=h_errors[1],residual_Mz_kNm=h_errors[2],
                        **metrics, por_sapata={p.name:contact_metrics([v for v in contact_map if v['pad']==p.name]) for p in pads})
                if friction_contact is None:
                    answers[-1].horizontal_audit.update(contact_method=contact_method,increments=steps,hold_steps=hold_steps)
                if embedded_groups:
                    from .native_joint_wrench import audit_embedded
                    joint_audit=audit_embedded(ops,embedded_groups)
                    answers[-1].horizontal_audit['diagnostic_embedded_joints']=joint_audit
                    if not all(g['passed'] for g in joint_audit):
                        answers[-1].status='BLOQUEADO';answers[-1].reason+=' Falhou auditoria da transferência 6D nas ligações interpoladas.'
                if recover_plate_sections:
                    # Connectivity remains available even when Gauss recovery
                    # is deliberately excluded for adaptive polygons.
                    mesh={p.name:[] for p in pads}
                    for k,*tags in quads:mesh[pads[k].name].append(list(tags))
                    answers[-1].horizontal_audit['punching_mesh']=mesh
                    if discrete_strip_plans:
                        answers[-1].horizontal_audit['discrete_strip_patches']=discrete_patches
                    if adaptive_fields:answers[-1].horizontal_audit['adaptive_shell_fields']=adaptive_fields
                    if triangle_pads:answers[-1].horizontal_audit['native_triangle_fields']=triangle_fields
                    if adaptive_field_error:answers[-1].horizontal_audit['adaptive_shell_field_error']=adaptive_field_error
                    if union_audit:
                        from dataclasses import asdict
                        names={u['name'] for u in union_audit}
                        answers[-1].horizontal_audit['punching_union_pads']=[asdict(p) for p in pads if p.name in names]
                        answers[-1].horizontal_audit['punching_union_sources']=[asdict(v) for v in physical_sources if v.pad in names]
            except CalculationCancelled:
                raise
            except Exception as exc:
                # A falha pode ocorrer DEPOIS de adicionar o caso provisório.
                # Evitar uma linha VERIFICAR enganadora e caso duplicado.
                if provisional_case_index is not None:
                    del answers[provisional_case_index:]
                answers.append(NetworkCaseResult(case,kind,'NÃO OK',
                    f'Erro na análise OpenSeesPy real: {type(exc).__name__}: {exc}; sem aprovação.',
                    total_down_kN=total))
            finally:
                ops.wipe()
    if len(answers)!=1 or (answers[0].case,answers[0].kind)!=(case,kind):
        raise NetworkError("Resposta da variante ausente ou ambígua.")
    return answers[0]

def export_conforming_cuts_csv(result: NetworkResult, filename: str) -> int:
    """Export conservative weak-equilibrium cuts; no EC2 resistance approval."""
    import csv
    cols=['case','kind','case_status','axis','station_m','x_m','y_m','cut_edges','cut_nodes',
          'left_shells','right_shells','left_beams','right_beams',
          'Fz_kN','Mx_kNm','My_kNm','left_transfer_6d','right_transfer_6d',
          'global_balance_6d','status','ec2_design_eligibility']
    count=0
    with open(filename,'w',encoding='utf-8-sig',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=cols,delimiter=';')
        writer.writeheader()
        for case in result.cases:
            for cut in getattr(case,'conforming_cuts',[]):
                row={'case':case.case,'kind':case.kind,'case_status':case.status,
                    **{k:cut.get(k,'') for k in ('axis','station_m','x_m','y_m','cut_edges','cut_nodes',
                       'left_shells','right_shells','left_beams','right_beams',
                       'status','ec2_design_eligibility')},
                    'Fz_kN':cut['combined_cut_Fz_kN'],
                    'Mx_kNm':cut['combined_cut_Mx_kNm'],
                    'My_kNm':cut['combined_cut_My_kNm']}
                for key in ('left_transfer_6d','right_transfer_6d','global_balance_6d'):
                    row[key]=', '.join(f'{v:+.9g}' for v in cut[key])
                writer.writerow(row);count+=1
    return count


def export_contact_csv(result:NetworkResult, filename:str):
    """Exporta PRESSÕES NODAIS como dado de triagem por caso concomitante.

    Não substitui verificações EC7 nem inclui casos não convergidos.
    """
    import csv
    cols=('case','kind','status','pad','node','x_m','y_m','q_effective_kPa',
          'soil_R_kN','soil_Rx_kN','soil_Ry_kN','friction_ratio',
          'displacement_Z_mm','area_m2','displacement_X_mm','displacement_Y_mm','mu','kt_kN_m3')
    written=0
    with open(filename,'w',encoding='utf-8-sig',newline='') as handle:
        w=csv.DictWriter(handle,fieldnames=cols,delimiter=';')
        w.writeheader()
        for case in result.cases:
            if case.status!='VERIFICAR':continue
            for node in case.contact_points:
                w.writerow({'case':case.case,'kind':case.kind,'status':case.status,**node})
                written+=1
    return written


def export_spatial_load_csv(result:NetworkResult, filename:str):
    """Cargas realmente aplicadas a cada nó OpenSeesPy, para auditoria."""
    import csv
    cols=('case','kind','status','pad','source','shape','node','x_m','y_m',
          'N_kN','Mx_kNm','My_kNm','Hx_kN','Hy_kN','Mz_kNm')
    count=0
    with open(filename,'w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=cols,delimiter=';');w.writeheader()
        for c in result.cases:
            if c.status!='VERIFICAR':continue
            for row in c.applied_loads:
                w.writerow({'case':c.case,'kind':c.kind,'status':c.status,**row})
                count+=1
    return count


def export_plate_sections_csv(result:NetworkResult, filename:str):
    """Exporta secções físicas apenas calculadas; inclui explicitamente não avaliáveis."""
    import csv
    cols=('case','kind','case_status','id','pad','source','status','center_x_m','center_y_m',
          'normal_x','normal_y','offset_m','width_intersected_m','intersected_elements',
          'Mnn_kNm','Mnt_kNm','Vn_kN','Nnn_kN','peak_gauss_M_kNm_m','peak_gauss_V_kN_m',
          'ec2_design_eligibility','d_region_screen','normative_refs','note')
    count=0
    with open(filename,'w',newline='',encoding='utf-8-sig') as f:
        writer=csv.DictWriter(f,fieldnames=cols,delimiter=';');writer.writeheader()
        for c in result.cases:
            for item in c.plate_sections:
                writer.writerow({'case':c.case,'kind':c.kind,'case_status':c.status,
                                 **{k:('; '.join(item[k]) if isinstance(item[k],list) else item[k])
                                    for k in cols if k in item}})
                count+=1
    return count

def export_plate_elements_csv(result:NetworkResult, filename:str):
    """Exporta grandezas globais por elemento, sem confundir picos com dimensionamento."""
    import csv
    cols=('case','kind','case_status','pad','element','area_m2','center_x_m','center_y_m',
          'Nxx_kN_m','Nyy_kN_m','Nxy_kN_m','Mxx_kNm_m','Myy_kNm_m','Mxy_kNm_m',
          'Vx_kN_m','Vy_kN_m','gauss_peak_abs_M_kNm_m','gauss_peak_abs_V_kN_m','recovery')
    count=0
    with open(filename,'w',newline='',encoding='utf-8-sig') as f:
        writer=csv.DictWriter(f,fieldnames=cols,delimiter=';');writer.writeheader()
        for c in result.cases:
            for item in c.plate_elements:
                writer.writerow({'case':c.case,'kind':c.kind,'case_status':c.status,**{k:item[k] for k in cols if k in item}})
                count+=1
    return count


def export_subdomain_balance_csv(result:NetworkResult, filename:str):
    """Auditoria 6D dos fluxos de subdomínios; não é dimensionamento EC2."""
    import csv
    cols=['case','kind','case_status','rib','status','shell_cells','shell_area_m2',
          'rib_elements','nominal_strip_width_m','selected_halfwidth_m',
          'nominal_control_area_m2','area_vs_nominal_fraction','mesh_convergence_status',
          'origin_x_m','origin_y_m','fixed_control_area_m2',
          'fixed_control_area_fraction','fixed_boundary_covered_m',
          'fixed_boundary_nominal_m','fixed_boundary_traction_status',
          'fixed_boundary_load_interference_status','fixed_boundary_load_interference_sources',
          'residual_force_norm_kN',
          'residual_moment_norm_kNm','partition_error_6d']
    for prefix in ('boundary','outside','global_residual'):
        cols += [f'{prefix}_{v}' for v in ('Fx_kN','Fy_kN','Fz_kN','Mx_kNm','My_kNm','Mz_kNm')]
    cols += [f'fixed_shell_{v}' for v in ('Fx_kN','Fy_kN','Fz_kN','Mx_kNm','My_kNm','Mz_kNm')]
    cols += ['ec2_design_eligibility','note']
    count=0
    with open(filename,'w',encoding='utf-8-sig',newline='') as file:
        writer=csv.DictWriter(file,fieldnames=cols,delimiter=';');writer.writeheader()
        for case in result.cases:
            for sub in getattr(case,'subdomain_balance',[]):
                row={k:sub.get(k,'') for k in cols}
                fixed=sub.get('fixed_physical_control')
                if fixed is not None:
                    row['fixed_control_area_m2']=fixed['physical_intersection_area_m2']
                    row['fixed_control_area_fraction']=fixed['physical_area_fraction']
                    row['fixed_boundary_covered_m']=fixed['boundary_covered_length_m']
                    row['fixed_boundary_nominal_m']=fixed['boundary_nominal_length_m']
                    row['fixed_boundary_traction_status']=fixed['design_status']
                    interference=fixed.get('physical_source_interference')
                    if interference:
                        row['fixed_boundary_load_interference_status']=interference['status']
                        row['fixed_boundary_load_interference_sources']='; '.join(
                            item['source']+' ('+item['classification']+')'
                            for item in interference['interferences'])
                row.update(case=case.case,kind=case.kind,case_status=case.status)
                if fixed is not None:
                    for label,value in zip(('Fx_kN','Fy_kN','Fz_kN','Mx_kNm','My_kNm','Mz_kNm'),
                                           fixed['shell_boundary_traction_6d']):
                        row[f'fixed_shell_{label}']=value
                for prefix,source in (('boundary','boundary_transfer_6d'),
                                      ('outside','outside_transfer_6d'),
                                      ('global_residual','global_residual_6d')):
                    for label,value in zip(('Fx_kN','Fy_kN','Fz_kN','Mx_kNm','My_kNm','Mz_kNm'),sub.get(source,[])):
                        row[f'{prefix}_{label}']=value
                writer.writerow(row);count+=1
    return count


def export_rib_profiles_csv(result:NetworkResult, filename:str):
    """Estações de nervura incremental; valores ausentes não viram zeros."""
    import csv
    cols=('case','kind','case_status','rib','pad','segment_element','station_ratio',
          's_m','x_m','y_m','N_kN','Vy_kN','Vz_kN','T_kNm','My_kNm','Mz_kNm',
          'plate_status','plate_width_m','plate_Nnn_kN','plate_Mnn_kNm',
          'plate_Mnt_kNm','plate_Vn_kN','rib_Fx_global_kN','rib_Fy_global_kN',
          'rib_Fz_global_kN','rib_Mx_midplane_kNm','rib_My_midplane_kNm',
          'rib_Mz_midplane_kNm','rib_eccentricity_m',
          'strip_b_width_m','strip_b_Mnn_kNm','strip_b_Vn_kN','strip_b_coverage',
          'strip_2b_width_m','strip_2b_Mnn_kNm','strip_2b_Vn_kN','strip_2b_coverage',
          'shell_w_mm','shell_rot_tangent_rad','rib_centroid_uz_mm','shell_slope_vertical',
          'rib_node_max_jump_force_kN','rib_node_max_jump_moment_kNm',
          'reference_b_I_na_m4','reference_2b_I_na_m4','reference_b_neutral_z_m',
          'rib_max_segment_m','rib_segment_count','reference_design_status',
          'd_zone_screen','nearby_physical_actions','composite_design_status')
    count=0
    with open(filename,'w',newline='',encoding='utf-8-sig') as f:
        w=csv.DictWriter(f,fieldnames=cols,delimiter=';');w.writeheader()
        for c in result.cases:
            pair_index={(p['name'],p['station_ratio']):p for p in c.rib_plate_pairs}
            for rib in c.rib_profiles:
                for sample in rib['samples']:
                    row=dict(case=c.case,kind=c.kind,case_status=c.status,
                             rib=rib['name'],pad=rib['pad'],
                             **{k:sample[k] for k in (
                                 'segment_element','station_ratio','s_m','x_m','y_m',
                                 'N_kN','Vy_kN','Vz_kN','T_kNm','My_kNm','Mz_kNm')})
                    kin=sample.get('kinematics')
                    if kin:
                        row.update(shell_w_mm=kin['vertical_disp_mm'],
                                   shell_rot_tangent_rad=kin['tangent_rotation_rad'],
                                   rib_centroid_uz_mm=kin['rib_centroid_disp_xyz_m'][2]*1000.,
                                   shell_slope_vertical=kin['segment_slope_vertical'])
                    pair=pair_index.get((rib['name'],sample['station_ratio']))
                    if pair:
                        plate=pair['plate_cut']
                        transform=pair['rib_global_at_shell_midplane']
                        f3=transform['force_global_kN'];m3=transform['moment_at_shell_midplane_global_kNm']
                        row.update(rib_Fx_global_kN=f3[0],rib_Fy_global_kN=f3[1],
                                   rib_Fz_global_kN=f3[2],rib_Mx_midplane_kNm=m3[0],
                                   rib_My_midplane_kNm=m3[1],rib_Mz_midplane_kNm=m3[2],
                                   rib_eccentricity_m=transform['offset_z_m'],
                                   d_zone_screen=pair['d_region_screen']['status'],
                                   nearby_physical_actions=', '.join(pair['d_region_screen']['nearby_sources']))
                        for label,tag in (('1b','b'),('2b','2b')):
                            strip=pair.get('plate_strip_cuts',{}).get(label,{})
                            row[f'strip_{tag}_width_m']=strip.get('width_intersected_m')
                            row[f'strip_{tag}_Mnn_kNm']=strip.get('Mnn_kNm')
                            row[f'strip_{tag}_Vn_kN']=strip.get('Vn_kN')
                            row[f'strip_{tag}_coverage']=strip.get('strip_coverage_fraction')
                        geometry=pair.get('elastic_geometry_reference',{})
                        if geometry:
                            widths=geometry['section_by_geometric_strip']
                            row.update(reference_b_I_na_m4=widths['1b']['I_about_neutral_axis_m4'],
                                       reference_2b_I_na_m4=widths['2b']['I_about_neutral_axis_m4'],
                                       reference_b_neutral_z_m=widths['1b']['neutral_axis_z_m'],
                                       rib_max_segment_m=geometry['max_segment_length_m'],
                                       rib_segment_count=geometry['segments'],
                                       reference_design_status=geometry['status'])
                        row.update(plate_status=plate['status'],
                                   plate_width_m=plate['width_intersected_m'],
                                   plate_Nnn_kN=plate['Nnn_kN'],
                                   plate_Mnn_kNm=plate['Mnn_kNm'],
                                   plate_Mnt_kNm=plate['Mnt_kNm'],
                                   plate_Vn_kN=plate['Vn_kN'])
                    exchange=rib.get('node_transfer',{})
                    row['rib_node_max_jump_force_kN']=exchange.get('max_jump_force_kN')
                    row['rib_node_max_jump_moment_kNm']=exchange.get('max_jump_moment_kNm')
                    row['composite_design_status']='NÃO QUALIFICADO — TRANSFORMAÇÃO XYZ, SEM SOMA EC2'
                    w.writerow({key:('' if row.get(key) is None else row.get(key,''))
                                for key in cols})
                    count+=1
    return count


def export_physical_section_audit_csv(result: NetworkResult, filename: str) -> int:
    """CSV de cortes físicos/zonas D; grandezas globais NÃO são VEd/MEd locais."""
    import csv
    fields=('case','kind','id','type','source','axis','station_m','region',
            'status','reason','position','side','wall_thickness_m','effective_depth_m',
            'span_m','height_m','global_plane_Fz_kN','global_plane_Mx_kNm',
            'global_plane_My_kNm','cut_edges','ec2_design_eligibility')
    count=0
    with open(filename,'w',encoding='utf-8-sig',newline='') as handle:
        writer=csv.DictWriter(handle,fieldnames=fields,delimiter=';',extrasaction='ignore')
        writer.writeheader()
        for case in result.cases:
            for item in case.physical_section_audit:
                writer.writerow({'case':case.case,'kind':case.kind,**item})
                count+=1
    return count


def export_local_control_volumes_csv(result: NetworkResult, filename: str) -> int:
    """Four 6D side resultants of each closed volume; diagnostic only."""
    import csv
    columns=('case','kind','name','purpose','status','region','side','length_m',
        'global_Fx_kN','global_Fy_kN','global_Fz_kN',
        'global_Mx_kNm','global_My_kNm','global_Mz_kNm',
        'local_Fn_kN','local_Ft_kN','local_Fz_kN',
        'local_Mn_kNm','local_Mt_kNm','local_Mz_kNm',
        'max_interior_nodal_residual','ec2_design_eligibility')
    count=0
    with open(filename,'w',newline='',encoding='utf-8-sig') as h:
        w=csv.DictWriter(h,fieldnames=columns,delimiter=';')
        w.writeheader()
        for c in result.cases:
            for vol in c.local_control_volumes:
                for side in vol['sides']:
                    row=dict(case=c.case,kind=c.kind,name=vol['name'],purpose=vol['purpose'],
                        status=vol['status'],region=vol['region'],side=side['side'],
                        length_m=side['length_m'],max_interior_nodal_residual=vol['max_interior_nodal_residual'],
                        ec2_design_eligibility='NÃO')
                    for label,val in zip(('global_Fx_kN','global_Fy_kN','global_Fz_kN',
                        'global_Mx_kNm','global_My_kNm','global_Mz_kNm'),side['global_resultant_6d']):row[label]=val
                    for label,val in zip(('local_Fn_kN','local_Ft_kN','local_Fz_kN',
                        'local_Mn_kNm','local_Mt_kNm','local_Mz_kNm'),side['local_resultant_6d']):row[label]=val
                    w.writerow(row);count+=1
    return count
