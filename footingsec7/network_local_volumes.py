"""Closed *discrete* 6D control volumes for ShellMITC4 meshes (v1.88.5).

Mesh-edge-aligned, axis-parallel rectangles only. Side force assignment at a
corner uses adjacent-edge length weights; this is an auditable *weak/nodal*
partition, NOT unique continuum boundary traction, local VEd/MEd, or EC2 STM.
The sum of the four global side resultants conserves the complete 6D volume
resultant about one origin. All rejected situations fail closed.
"""
from __future__ import annotations
from dataclasses import dataclass
from math import isfinite, hypot
from .foundation_network import NetworkError


@dataclass(frozen=True)
class LocalVolumeSpec:
    name: str
    x_min_m: float
    x_max_m: float
    y_min_m: float
    y_max_m: float
    purpose: str = 'região D / transferência local'

    def validate(self):
        if not isinstance(self.name,str) or not self.name.strip():
            raise NetworkError('Volume fechado: identificação não fornecida.')
        coords=(self.x_min_m,self.x_max_m,self.y_min_m,self.y_max_m)
        if any(type(q) not in (float,int) or not isfinite(q) for q in coords):
            raise NetworkError(f'Volume {self.name}: coordenadas não finitas/numéricas.')
        if self.x_max_m-self.x_min_m<.05 or self.y_max_m-self.y_min_m<.05:
            raise NetworkError(f'Volume {self.name}: dimensões inválidas (<50 mm).')
        if not isinstance(self.purpose,str) or not self.purpose.strip():
            raise NetworkError(f'Volume {self.name}: finalidade por identificar.')


def _six(raw, label):
    try: vec=tuple(float(z) for z in raw)
    except (TypeError, ValueError) as exc:
        raise NetworkError(f'Volume fechado: {label} sem resposta numérica.') from exc
    if len(vec)!=6 or not all(isfinite(z) for z in vec):
        raise NetworkError(f'Volume fechado: {label} exige seis valores finitos.')
    return vec


def _sum_node(mapping,node,vec):
    a=mapping.setdefault(node,[0.]*6)
    for k in range(6): a[k]+=vec[k]


def _reduce(mapping,xy,origin):
    out=[0.]*6
    for node,vec in mapping.items():
        dx=xy[node][0]-origin[0];dy=xy[node][1]-origin[1]
        for j in range(6):out[j]+=vec[j]
        out[3]+=dy*vec[2]
        out[4]-=dx*vec[2]
        out[5]+=dx*vec[1]-dy*vec[0]
    return out


def _segments_cross_boundary(src,box,tol):
    xmin,xmax,ymin,ymax=box
    if src.shape=='area':return False  # surface distributed load, tributary fraction
    if src.shape=='point':
        x,y=src.x1,src.y1
        return min(abs(x-xmin),abs(x-xmax))<=tol and ymin-tol<=y<=ymax+tol or (
            min(abs(y-ymin),abs(y-ymax))<=tol and xmin-tol<=x<=xmax+tol)
    if src.shape!='line':return True
    x1,y1,x2,y2=src.x1,src.y1,src.x2,src.y2
    on=lambda x,y: xmin+tol<x<xmax-tol and ymin+tol<y<ymax-tol
    outside=lambda x,y: (x<xmin-tol or x>xmax+tol or y<ymin-tol or y>ymax+tol)
    if on(x1,y1) and on(x2,y2):return False
    if outside(x1,y1) and outside(x2,y2):
        # Liang-Barsky exact rectangle clipping for segment/volume intersection.
        dx=x2-x1;dy=y2-y1;p=(-dx,dx,-dy,dy)
        q=(x1-xmin,xmax-x1,y1-ymin,ymax-y1)
        lo,hi=0.,1.
        for a,b in zip(p,q):
            if abs(a)<=tol:
                if b < -tol:return False
            elif a<0:lo=max(lo,b/a)
            else:hi=min(hi,b/a)
        return lo<=hi+tol
    # A segment with any endpoint on a boundary or entering the box
    # is not uniquely allocated to the subdomain in this scheme.
    if on(x1,y1) != on(x2,y2):return True
    if any(xmin-tol<=x<=xmax+tol and ymin-tol<=y<=ymax+tol for x,y in ((x1,y1),(x2,y2))):return True
    return False


def recover_local_control_volumes(ops,nodes,quads,beams,rib_tags,rib_segments,
                                  contact_points,nodal_loads,specs,*,
                                  external_beam_nodes=(),interface_ties=(),
                                  physical_sources=None,restrained_nodes=(),
                                  tolerance=1e-7):
    """Audit local closed subdomains from actual FE element end forces.

    Requires all four boundaries to be *internal* shell edges; excludes exposed
    plate boundaries, internal holes, crossing beams, MPC and concentrated
    sources on/crossing control boundaries. Returned side-local components
    are diagnostics (corner weights), not engineering EC2 design forces.
    """
    specs=tuple(specs)
    if not specs:return []
    if not isfinite(tolerance) or tolerance<=0:
        raise NetworkError('Volume fechado: tolerância inválida.')
    if interface_ties:
        raise NetworkError('Volume fechado: MPC equalDOF sem forças de restrição recuperadas.')
    if physical_sources is None:
        raise NetworkError('Volume fechado: proveniência de cargas físicas obrigatória.')
    for spec in specs:spec.validate()
    names=[s.name for s in specs]
    if len(names)!=len(set(names)):
        raise NetworkError('Volume fechado: nomes repetidos.')
    xy={n.tag:(float(n.x),float(n.y)) for n in nodes}
    if not xy or len(xy)!=len(nodes) or any(not all(isfinite(z) for z in pt) for pt in xy.values()):
        raise NetworkError('Volume fechado: nós ausentes/duplicados/inválidos.')
    shell=[]; areas={n:0. for n in xy};all_edges={}
    for k,(_,a,b,c,d) in enumerate(quads):
        ns=(a,b,c,d)
        if any(n not in xy for n in ns):raise NetworkError('Volume fechado: Shell com nó órfão.')
        raw=ops.eleResponse(400000+k,'forces')
        if raw is None or len(raw)!=24:
            raise NetworkError('Volume fechado: forças ShellMITC4 indisponíveis.')
        f=[_six(raw[j*6:(j+1)*6],f'Shell {k}') for j in range(4)]
        pts=[xy[n] for n in ns]
        A=abs(sum(pts[j][0]*pts[(j+1)%4][1]-pts[(j+1)%4][0]*pts[j][1] for j in range(4)))/2
        if A<=1e-10:raise NetworkError('Volume fechado: Shell degenerada.')
        for n in ns:areas[n]+=A/4.
        edges=[tuple(sorted((ns[j],ns[(j+1)%4]))) for j in range(4)]
        for edge in edges:all_edges[edge]=all_edges.get(edge,0)+1
        shell.append((ns,f,A,edges))
    if any(v>2 for v in all_edges.values()):
        raise NetworkError('Volume fechado: topologia Shell não-manifold.')
    beam_parts=[]
    for i,_ in enumerate(beams):
        tags=rib_tags.get(i)
        if tags is None:
            if i not in external_beam_nodes:
                raise NetworkError('Volume fechado: viga externa sem nós de extremidade.')
            tags=[500000+i];ends=[external_beam_nodes[i]]
        else:ends=rib_segments.get(i,()) if tags else ()
        if len(tags)!=len(ends):raise NetworkError('Volume fechado: segmentos de viga em falta.')
        for tag,ns in zip(tags,ends):
            raw=ops.eleResponse(tag,'globalForce')
            if raw is None or len(raw)!=12:
                raise NetworkError('Volume fechado: forças de viga indisponíveis.')
            beam_parts.append((tuple(ns),(_six(raw[:6],f'viga {tag}'),
                                         _six(raw[6:],f'viga {tag}'))))
    soil={}
    for pt in contact_points:
        n=pt['node']
        if n in soil or n not in xy:
            raise NetworkError('Volume fechado: contacto órfão/duplicado.')
        soil[n]=_six((pt['soil_Rx_kN'],pt['soil_Ry_kN'],pt['soil_R_kN'],0.,0.,0.),f'solo {n}')
    if set(soil)!=set(xy):raise NetworkError('Volume fechado: contacto incompleto.')
    if set(nodal_loads)-set(xy):raise NetworkError('Volume fechado: carga com nó órfão.')
    loads={n:_six(v,f'carga {n}') for n,v in nodal_loads.items()}
    for n in xy:
        if areas[n]<=0:raise NetworkError('Volume fechado: nó sem área Shell.')
    output=[]
    for spec in specs:
        rect=(spec.x_min_m,spec.x_max_m,spec.y_min_m,spec.y_max_m)
        xmin,xmax,ymin,ymax=rect
        chosen=[];selected_edges={}; selected_area={n:0. for n in xy}
        for ns,f,A,edges in shell:
            pts=[xy[n] for n in ns]
            inside=[xmin+tolerance<=x<=xmax-tolerance and ymin+tolerance<=y<=ymax-tolerance
                    for x,y in pts]
            # Contour vertices exactly on the box are allowed for whole cells.
            inclusive=[xmin-tolerance<=x<=xmax+tolerance and ymin-tolerance<=y<=ymax+tolerance for x,y in pts]
            if any(inclusive) and not all(inclusive):
                # Cells can touch a boundary from outside at 1-2 nodes;
                # only reject when their *interiors* actually intersect it.
                if (min(x for x,y in pts)<xmax-tolerance and max(x for x,y in pts)>xmin+tolerance and
                    min(y for x,y in pts)<ymax-tolerance and max(y for x,y in pts)>ymin+tolerance):
                    raise NetworkError(f'Volume {spec.name}: fronteira atravessa interior Shell.')
            if all(inclusive):
                chosen.append((ns,f,A))
                for edge in edges:selected_edges[edge]=selected_edges.get(edge,0)+1
                for n in ns:selected_area[n]+=A/4.
        if not chosen:raise NetworkError(f'Volume {spec.name}: sem células no subdomínio.')
        boundary={edge for edge,count in selected_edges.items() if count==1}
        side_edges={side:[] for side in ('x-','x+','y-','y+')}
        for a,b in boundary:
            p0,p1=xy[a],xy[b]
            if abs(p0[0]-xmin)<=tolerance and abs(p1[0]-xmin)<=tolerance:side='x-'
            elif abs(p0[0]-xmax)<=tolerance and abs(p1[0]-xmax)<=tolerance:side='x+'
            elif abs(p0[1]-ymin)<=tolerance and abs(p1[1]-ymin)<=tolerance:side='y-'
            elif abs(p0[1]-ymax)<=tolerance and abs(p1[1]-ymax)<=tolerance:side='y+'
            else:raise NetworkError(f'Volume {spec.name}: contorno incompleto/interior/oblíquo.')
            if all_edges[(a,b)]!=2:
                raise NetworkError(f'Volume {spec.name}: fronteira exposta ou aresta sem contraparte.')
            side_edges[side].append((a,b,hypot(p1[0]-p0[0],p1[1]-p0[1])))
        if any(not v for v in side_edges.values()):
            raise NetworkError(f'Volume {spec.name}: subdomínio não fechado nos quatro lados.')
        # Eliminate disconnected islands and holes: each rectangular side must
        # be fully covered in length, and the total boundary length is exact.
        expected={'x-':ymax-ymin,'x+':ymax-ymin,'y-':xmax-xmin,'y+':xmax-xmin}
        for side,edges in side_edges.items():
            if abs(sum(edge[2] for edge in edges)-expected[side])>tolerance*max(1,len(edges)):
                raise NetworkError(f'Volume {spec.name}: arestas incompletas no lado {side}.')
        for src in physical_sources:
            if _segments_cross_boundary(src,rect,tolerance):
                raise NetworkError(f'Volume {spec.name}: origem física {src.source} sobre/atravessando fronteira.')
        chosen_beams=[]
        for ns,parts in beam_parts:
            p0,p1=xy[ns[0]],xy[ns[1]]
            midpoint=((p0[0]+p1[0])/2,(p0[1]+p1[1])/2)
            inside=xmin+tolerance<midpoint[0]<xmax-tolerance and ymin+tolerance<midpoint[1]<ymax-tolerance
            if inside:
                if not all(xmin-tolerance<=x<=xmax+tolerance and ymin-tolerance<=y<=ymax+tolerance for x,y in (p0,p1)):
                    raise NetworkError(f'Volume {spec.name}: viga cruza fronteira sem nó físico.')
                chosen_beams.append((ns,parts))
            else:
                # beam crossing perimeter with midpoint outside also must
                # have an explicit node at boundary; never ignore it.
                from types import SimpleNamespace
                src=SimpleNamespace(shape='line',x1=p0[0],y1=p0[1],x2=p1[0],y2=p1[1])
                if _segments_cross_boundary(src,rect,tolerance):
                    # Allow segments ending exactly on contour if remainder is exterior;
                    # these don't transfer beam forces through an unmeshed cut.
                    on0=xmin+tolerance<p0[0]<xmax-tolerance and ymin+tolerance<p0[1]<ymax-tolerance
                    on1=xmin+tolerance<p1[0]<xmax-tolerance and ymin+tolerance<p1[1]<ymax-tolerance
                    # Both ends outside and a segment running through the
                    # interior also require segmentation and are rejected.
                    if on0 or on1 or not any(
                        min(abs(x-xmin),abs(x-xmax),abs(y-ymin),abs(y-ymax))<=tolerance
                        for x,y in (p0,p1)):
                        raise NetworkError(f'Volume {spec.name}: viga atravessa contorno sem segmentação.')
                    if ((abs(p0[0]-xmin)<=tolerance and abs(p1[0]-xmin)<=tolerance) or
                        (abs(p0[0]-xmax)<=tolerance and abs(p1[0]-xmax)<=tolerance) or
                        (abs(p0[1]-ymin)<=tolerance and abs(p1[1]-ymin)<=tolerance) or
                        (abs(p0[1]-ymax)<=tolerance and abs(p1[1]-ymax)<=tolerance)):
                        raise NetworkError(f'Volume {spec.name}: viga coincidente com contorno.')
        internal={}
        for ns,parts,A in chosen:
            for n,f in zip(ns,parts):_sum_node(internal,n,f)
        for ns,parts in chosen_beams:
            for n,f in zip(ns,parts):_sum_node(internal,n,f)
        external={}
        for n in xy:
            frac=selected_area[n]/areas[n]
            if frac < -1e-8 or frac > 1+1e-8:
                raise NetworkError('Volume fechado: área tributária inconsistente.')
            if frac>0:
                _sum_node(external,n,[frac*(soil[n][j]+loads.get(n,(0.,)*6)[j]) for j in range(6)])
        residual={n:[internal.get(n,(0.,)*6)[j]-external.get(n,(0.,)*6)[j] for j in range(6)]
                  for n in xy if n in internal or n in external}
        boundary_nodes={n for edge in boundary for n in edge}
        interior=[n for n in residual if n not in boundary_nodes]
        max_interior=max((max(abs(v) for v in residual[n]) for n in interior),default=0.)
        origin=((xmin+xmax)/2,(ymin+ymax)/2)
        volume=_reduce(residual,xy,origin)
        weights={n:{} for n in boundary_nodes}
        for side,edges in side_edges.items():
            for a,b,L in edges:
                weights[a][side]=weights[a].get(side,0.)+L/2
                weights[b][side]=weights[b].get(side,0.)+L/2
        side_records=[];sum_sides=[0.]*6
        normals={'x-':(-1.,0.),'x+':(1.,0.),'y-':(0.,-1.),'y+':(0.,1.)}
        for side,edges in side_edges.items():
            side_res={}
            for n,w in weights.items():
                if side in w:
                    # Corner assignment is NOT unique; partition is explicitly
                    # weighted by adjacent boundary-edge lengths.
                    factor=w[side]/sum(w.values())
                    side_res[n]=[factor*q for q in residual[n]]
            g=_reduce(side_res,xy,origin)
            for k in range(6):sum_sides[k]+=g[k]
            nx,ny=normals[side];tx,ty=-ny,nx
            side_records.append(dict(side=side,edges=len(edges),length_m=expected[side],
                outward_normal_xy=[nx,ny],tangent_xy=[tx,ty],
                global_resultant_6d=g,
                local_resultant_6d=[nx*g[0]+ny*g[1],tx*g[0]+ty*g[1],g[2],
                                    nx*g[3]+ny*g[4],tx*g[3]+ty*g[4],g[5]],
                vertical_Fz_kN=g[2],
                note='Partição nodal fraca; cantos divididos pelo comprimento tributário de aresta.'))
        interior_residual=_reduce({n:residual[n] for n in interior},xy,origin)
        residual_after=[volume[k]-sum_sides[k]-interior_residual[k] for k in range(6)]
        scale=max(1.,*(abs(z) for z in volume))
        if max(map(abs,residual_after))>1e-8*scale:
            raise NetworkError(f'Volume {spec.name}: repartição 6D não conserva as resultantes.')
        # Interior support reactions cannot be silently interpreted as
        # boundary traction, even if global equilibrium is excellent.
        internal_restraints=sorted(n for n in interior if n in restrained_nodes)
        # Equilibrium at internal nodes is necessary but insufficient for a
        # valid local section. Never mark this as an EC2 design force.
        tol=max(1e-5,1e-7*sum(abs(z) for v in external.values() for z in v))
        status='AUDITORIA DISCRETA — SEM EC2' if max_interior<=tol else 'NÃO CONFORME — RESÍDUO INTERIOR'
        if internal_restraints:
            status='NÃO QUALIFICADO — RESTRIÇÃO NO INTERIOR'
        if any(n in restrained_nodes for n in boundary_nodes):
            status='NÃO QUALIFICADO — RESTRIÇÃO NA FRONTEIRA'
        output.append(dict(name=spec.name,purpose=spec.purpose,status=status,
            region='D — qualificação por modelo estrutural específico pendente',
            bounds_m=list(rect),area_shell_m2=sum(q[2] for q in chosen),
            selected_shells=len(chosen),selected_beams=len(chosen_beams),
            boundary_edges=len(boundary),boundary_nodes=len(boundary_nodes),
            origin_xyz_m=[*origin,0.],
            volume_balance_6d=volume,side_sum_6d=sum_sides,
            interior_residual_6d=interior_residual,
            internal_restrained_nodes=internal_restraints,
            partition_error_6d=residual_after,max_interior_nodal_residual=max_interior,
            tolerance=tol,sides=side_records,ec2_design_eligibility='NÃO',
            note='Fecho 6D discreto, não tensões contínuas nem dimensionamento de regiões D / STM.'))
    return output


def compare_local_volume_mesh(runs, *, relative_limit=.05):
    """Multi-mesh diagnostic only: fixed geometric boxes and physical sources.

    Checks Fz and moment about local boundary tangent, on *each* face,
    without averaging away signed/mismatched mesh results. No EC2 approval.
    """
    from .network_mesh_audit import _audit_same_physical_loads
    if not isfinite(relative_limit) or not 0<relative_limit<1:
        raise NetworkError('Volumes fechados: limite de triagem inválido.')
    if len(runs)<3 or len({tuple(m) for m,_ in runs})!=len(runs):
        raise NetworkError('Volumes fechados: exigir três malhas distintas.')
    for mesh,_ in runs:
        if len(mesh)!=2 or any(type(v) is not int or v<2 for v in mesh):
            raise NetworkError('Volumes fechados: malha inválida.')
    for (prev,_),(nxt,_) in zip(runs,runs[1:]):
        if prev==nxt or any(n<p for n,p in zip(nxt,prev)):
            raise NetworkError('Volumes fechados: falta refinamento progressivo.')
    keys=[{(c.case,c.kind) for c in result.cases} for _,result in runs]
    if not keys[0] or any(k!=keys[0] for k in keys):
        raise NetworkError('Volumes fechados: combinações incompatíveis.')
    answer=dict(version='1.88.5',qualification='TRIAGEM NUMÉRICA — NÃO EC2',
                meshes=[list(mesh) for mesh,_ in runs],cases=[])
    for case,kind in sorted(keys[0]):
        cs=[next(c for c in result.cases if (c.case,c.kind)==(case,kind)) for _,result in runs]
        if any(c.status!='VERIFICAR' or c.nodal_equilibrium.get('status')!='EQUILIBRIO_NODAL_LIVRE_CONFORME' for c in cs):
            raise NetworkError('Volumes fechados: falta solver válido/equilíbrio nodal.')
        _audit_same_physical_loads(cs)
        records=[{v['name']:v for v in c.local_control_volumes} for c in cs]
        if not records[0] or any(set(r)!=set(records[0]) for r in records):
            raise NetworkError('Volumes fechados: volumes diferentes entre malhas.')
        rows=[]
        for name in sorted(records[0]):
            vol=[r[name] for r in records]
            if any((v['bounds_m'],v['purpose'],v['region'])!=(vol[0]['bounds_m'],vol[0]['purpose'],vol[0]['region']) for v in vol[1:]):
                raise NetworkError('Volumes fechados: geometria ou natureza alterada.')
            # Qualified only for *diagnostic* computation: blocked status
            # propagates, even if nominal side resultants look converged.
            supported=all(v['status']=='AUDITORIA DISCRETA — SEM EC2' for v in vol)
            comparisons=[];stable=supported
            for side in ('x-','x+','y-','y+'):
                byrun=[next(s for s in v['sides'] if s['side']==side) for v in vol]
                for idx,label in ((2,'Fz_kN'),(4,'Mt_kNm')):
                    values=[s['local_resultant_6d'][idx] for s in byrun]
                    deltas=[abs(b-a)/max(1.,abs(a),abs(b)) for a,b in zip(values[-3:-1],values[-2:])]
                    face_stable=all(d<=relative_limit for d in deltas)
                    stable=stable and face_stable
                    comparisons.append(dict(side=side,quantity=label,values=values,
                        last_two_relative_changes=deltas,stable=face_stable))
            rows.append(dict(name=name,region=vol[0]['region'],bounds_m=vol[0]['bounds_m'],
                status=('NÃO QUALIFICADO — RESTRIÇÕES/RESÍDUOS' if not supported else
                        'ESTABILIDADE DISCRETA PRELIMINAR — NÃO EC2' if stable else
                        'NÃO ESTABILIZADO — NÃO EC2'),
                numerically_stable=stable,comparisons=comparisons,
                ec2_design_eligibility='NÃO'))
        answer['cases'].append(dict(case=case,kind=kind,volumes=rows))
    return answer
