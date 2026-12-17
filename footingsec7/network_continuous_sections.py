"""Conservative control-volume audit of the experimental T3 field.

Two different quantities: nodal free body (mesh-dependent) and physical
free body (integrated geometry). Neither is a qualified continuum stress trace.
No resistance or reinforcement approval. Units kN, m, kNm; global Z upward.
"""
from collections import defaultdict
import hashlib
from math import isfinite
import numpy as np
from shapely.geometry import Polygon, Point, LineString
from shapely.ops import unary_union
from shapely.strtree import STRtree
from shapely import constrained_delaunay_triangles
from .network_continuous_mesh import physical_domains
from .network_concrete_weight import plan_weight
from .network_continuous_convergence import pressure_triangle
from .joint_nominal_tension import nominal_actions, tension_lower_bound
from .foundation_network import NetworkError


def wrench_at(xy, values, origin=(0.,0.)):
    xy=np.asarray(xy,float).reshape(-1,2)-np.asarray(origin,float)
    v=np.asarray(values,float).reshape(-1,6)
    if len(xy)!=len(v) or not np.isfinite(np.r_[xy.ravel(),v.ravel()]).all():
        raise NetworkError('Corte T3: valores inválidos.')
    return np.r_[v[:,:3].sum(axis=0),(v[:,3:]+np.cross(np.c_[xy,np.zeros(len(xy))],v[:,:3])).sum(axis=0)]


def shifted(w,from_xy,to_xy):
    w=np.asarray(w,float);return np.r_[w[:3],w[3:]+np.cross(np.r_[np.asarray(from_xy)-to_xy,0.],w[:3])]


def exterior_station_polygon(base,centre,direction,width,span):
    """Last positive-area crossing of the complete beam strip. Unlike the
    legacy convex-only helper, includes disconnected intersections and holes.
    The eventual terminal and region are independently checked in joint_region.
    """
    p=np.asarray(centre,float);u=np.asarray(direction,float)
    if p.shape!=(2,) or u.shape!=(2,) or not np.isfinite(np.r_[p,u,width,span]).all() or min(width,span)<=0 or abs(np.linalg.norm(u)-1)>1e-8:
        raise NetworkError('Corte T3: geometria de estação inválida.')
    if base.geom_type!='Polygon' or not base.is_valid or not base.buffer(1e-8).covers(Point(p)):
        raise NetworkError('Corte T3: domínio recetor inválido.')
    v=np.array([-u[1],u[0]]); off=v*width/2
    extent=max(np.linalg.norm(np.asarray(q)-p) for q in base.exterior.coords)+width+1.
    strip=Polygon([p-extent*u-off,p+extent*u-off,p+extent*u+off,p-extent*u+off])
    overlap=base.intersection(strip)
    def polygons(g):
        if g.geom_type=='Polygon' and g.area>1e-12:yield g
        elif hasattr(g,'geoms'):
            for q in g.geoms:yield from polygons(q)
    pieces=list(polygons(overlap))
    if not pieces:raise NetworkError('Corte T3: sem interseção física de área.')
    station=max(float((np.asarray(q)-p)@u) for g in pieces for q in g.exterior.coords)
    if not 1e-8<station<span-1e-8:raise NetworkError('Corte T3: plano exterior fora do vão modelado.')
    return station


def joint_region(pad,pads,beams,extension=.5):
    """Union of pad and incident stub polygons; all physical internal boundary
    must coincide with the declared terminal sections. No artificial clipping."""
    if not isfinite(extension) or extension<=0:raise NetworkError('Corte T3: extensão inválida.')
    domain,plates,soil,_=physical_domains(pads,beams);lookup={p.name:i for i,p in enumerate(pads)}
    base=plates[lookup[pad.name]];rows,_=plan_weight(pads,beams);parts=[base];ports={}
    for i,b in enumerate(beams):
        if pad.name not in (b.start,b.end):continue
        r=rows[i];u=np.asarray(r['direction']);a=np.asarray(r['origin']);L=r['length']
        if b.end==pad.name:a=a+u*L;u=-u
        v=np.array([-u[1],u[0]]);s=exterior_station_polygon(base,a,u,b.b,L)+extension
        if s>=L:raise NetworkError('Corte T3: terminal fora do vão.')
        z=a+s*u;off=v*b.b/2;parts.append(Polygon([a-off,z-off,z+off,a+off]))
        ports[b.name]=dict(center=z,axis=u,width=b.b,line=LineString([z-off,z+off]))
    if not ports:raise NetworkError('Corte T3: sem ramos incidentes.')
    region=unary_union(parts)
    if region.geom_type!='Polygon' or not region.is_valid or region.difference(domain).area>1e-8:
        raise NetworkError('Corte T3: domínio local não contido.')
    if any(region.intersection(p).area>1e-8 for i,p in enumerate(plates) if i!=lookup[pad.name]):
        raise NetworkError('Corte T3: domínio atravessa outra sapata.')
    port_lines=unary_union([p['line'] for p in ports.values()]);tol=1e-7
    # Every interior boundary is a declared port. Exterior physical edge free.
    if region.boundary.difference(domain.boundary.buffer(tol)).difference(port_lines.buffer(tol)).length>1e-6:
        raise NetworkError('Corte T3: fronteira interior não atribuída.')
    for p in ports.values():
        if p['line'].difference(region.boundary.buffer(tol)).length>tol or p['line'].intersection(domain.boundary.buffer(tol)).length>1e-5:
            raise NetworkError('Corte T3: terminal não é uma secção interior completa.')
    return region,ports


class ContinuousFieldAudit:
    def __init__(self,result,case,pads,beams,sources,beam_factor):
        self.case=case;self.pads=pads;self.beams=beams;self.sources=sources;self.beam_factor=float(beam_factor)
        if case['status']!='VERIFICAR' or not sources or not isfinite(self.beam_factor) or self.beam_factor<0:
            raise NetworkError('Corte T3: resposta ou fontes indisponíveis.')
        if any(s.case!=case['case'] or s.kind!=case['kind'] for s in sources):raise NetworkError('Corte T3: fontes não concomitantes.')
        self.domain,self.plates,self.soil,_=physical_domains(pads,beams);self.by_pad={p.name:i for i,p in enumerate(pads)}
        a=case['nodal_equilibrium'];f=a['continuous_field'];nodes=f['nodes'];elements=f['elements'];ids={r['node']:i for i,r in enumerate(nodes)}
        self.xy=np.asarray([r['xy'] for r in nodes],float);self.applied=np.asarray([r['applied_load'] for r in nodes],float);self.uz=np.asarray([r['displacements'][2] for r in nodes],float)
        if len(ids)!=len(nodes) or len({e['element'] for e in elements})!=len(elements):raise NetworkError('Corte T3: identificadores duplicados.')
        self.faces=np.asarray([[ids[k] for k in e['nodes']] for e in elements]);self.ef=np.asarray([e['global_nodal_forces'] for e in elements],float)
        if self.xy.shape!=(len(nodes),2) or self.applied.shape!=(len(nodes),6) or self.faces.shape!=(len(elements),3) or self.ef.shape!=(len(elements),3,6) or not np.isfinite(np.r_[self.ef.ravel(),self.uz,self.applied.ravel(),self.xy.ravel()]).all():raise NetworkError('Corte T3: campo inválido.')
        self.cells=[Polygon(self.xy[ix]) for ix in self.faces];self.tree=STRtree(self.cells);self.ptree=STRtree(self.plates)
        merged=unary_union(self.cells);tol=max(1e-7,self.domain.area*1e-8)
        if merged.symmetric_difference(self.domain).area>tol or abs(sum(c.area for c in self.cells)-merged.area)>tol:raise NetworkError('Corte T3: domínio MEF incompatível.')
        if result['mesh_audit']['geometry_sha256']!=hashlib.sha256(self.domain.wkb+self.soil.wkb).hexdigest():raise NetworkError('Corte T3: impressão geométrica incompatível.')
        if len(case['contact_points'])!=result['mesh_audit']['contact_points'] or len({r['point'] for r in case['contact_points']})!=len(case['contact_points']):raise NetworkError('Corte T3: quadratura incompleta/duplicada.')
        self.origin=np.array(self.domain.centroid.coords[0]);self.ground=np.zeros_like(self.applied);self.contact=[];emap={e['element']:i for i,e in enumerate(elements)}
        self.scale=max(1.,np.sum(abs(self.applied[:,:3])));self.tol=max(1e-5,1e-7*self.scale)
        for r in case['contact_points']:
            i=emap[r['element']];ix=self.faces[i];N=np.asarray(r['shape_weights'],float);pt=np.array([r['x_m'],r['y_m']]);F=np.array([r['soil_Rx_kN'],r['soil_Ry_kN'],r['soil_R_kN']]);k=self.by_pad[r['pad']]
            if N.shape!=(3,) or not np.isfinite(np.r_[N,pt,F]).all() or abs(N.sum()-1)>1e-8 or N.min()<-1e-8 or np.linalg.norm(N@self.xy[ix]-pt)>1e-7 or F[2]<-1e-8 or not self.plates[k].buffer(1e-8).covers(Point(pt)):
                raise NetworkError('Corte T3: contacto incompatível.')
            self.ground[ix,:3]+=np.outer(N,F);self.contact.append((Point(pt),pt,F))
        self.assembled=np.zeros_like(self.applied)
        self.element_residual_max=0.
        for ix,ef in zip(self.faces,self.ef):
            self.assembled[ix]+=ef;self.element_residual_max=max(self.element_residual_max,float(np.max(abs(wrench_at(self.xy[ix],ef,self.xy[ix].mean(axis=0))))))
        self.nodal_residual_max=float(np.max(abs(self.assembled-self.applied-self.ground)))
        if self.nodal_residual_max>self.tol or self.element_residual_max>self.tol:raise NetworkError('Corte T3: equilíbrio discreto insuficiente.')
        # Match every physical source separately, not merely the global sum.
        archived=defaultdict(list)
        for r in case['applied_loads']:
            j=r['source_index']
            if type(j) is not int or not 0<=j<len(sources):raise NetworkError('Corte T3: índice de fonte inválido.')
            s=sources[j]
            if (r['source'],r['pad'],r['shape'])!=(s.source,s.pad,s.shape):raise NetworkError('Corte T3: identidade de fonte incompatível.')
            archived[j].append(r)
        if set(archived)!=set(range(len(sources))):raise NetworkError('Corte T3: cobertura de fontes incompleta.')
        for j,s in enumerate(sources):
            rows=archived[j];actual=wrench_at([[r['x_m'],r['y_m']] for r in rows],[[r['Hx_kN'],r['Hy_kN'],-r['N_kN'],-r['Mx_kNm'],r['My_kNm'],r['Mz_kNm']] for r in rows],self.origin)
            if s.shape=='point':pt=[s.x1,s.y1]
            elif s.shape=='line':pt=[(s.x1+s.x2)/2,(s.y1+s.y2)/2]
            elif s.shape=='area':pt=self.plates[self.by_pad[s.pad]].centroid.coords[0]
            else:raise NetworkError('Corte T3: forma de fonte inválida.')
            expected=wrench_at([pt],[[s.Hx_kN,s.Hy_kN,-s.N_kN,-s.Mx_kNm,s.My_kNm,s.Mz_kNm]],self.origin)
            if not np.allclose(actual,expected,rtol=1e-7,atol=1e-5):raise NetworkError('Corte T3: resultante individual de fonte incompatível.')
        self.verified_source_count=len(archived)
        # Independently check all physical applied actions against archived load vector.
        phys=self.physical(self.domain,self.origin,normal=False)['applied']
        if not np.allclose(phys,wrench_at(self.xy,self.applied,self.origin),rtol=1e-7,atol=self.tol):raise NetworkError('Corte T3: fontes físicas não reproduzem cargas arquivadas.')
        self.physical_global_residual=(phys+wrench_at(self.xy,self.ground,self.origin)).tolist()

    def physical(self,region,origin,*,normal=True):
        """Physical sources integrated by clipping; contact quadrature as points,
        independent exact normal reconstruction from linear midsurface uz.
        The latter is not the actual discrete reaction, due to penalty/quadrature."""
        if region.is_empty or region.area<=0 or region.difference(self.domain).area>1e-7:raise NetworkError('Corte T3: região física inválida.')
        applied=np.zeros(6);qdisc=np.zeros(6);qnorm=np.zeros(6);sources=[]
        for s in self.sources:
            val=np.array([s.Hx_kN,s.Hy_kN,-s.N_kN,-s.Mx_kNm,s.My_kNm,s.Mz_kNm]);p=self.plates[self.by_pad[s.pad]]
            if s.shape=='point':
                g=Point(s.x1,s.y1)
                if region.boundary.distance(g)<=1e-8 and self.domain.boundary.distance(g)>1e-8:raise NetworkError('Corte T3: carga pontual na fronteira interna.')
                if not region.buffer(1e-9).covers(g):continue
                ratio=1.;pt=g
            elif s.shape=='line':
                g=LineString([(s.x1,s.y1),(s.x2,s.y2)]);part=g.intersection(region)
                if part.length<=1e-12:continue
                if g.intersection(region.boundary).difference(self.domain.boundary.buffer(1e-8)).length>1e-8:raise NetworkError('Corte T3: carga linear sobre fronteira interna.')
                ratio=part.length/g.length;pt=part.centroid
            elif s.shape=='area':
                part=p.intersection(region)
                if part.area<=1e-12:continue
                ratio=part.area/p.area;pt=part.centroid
            else:raise NetworkError('Corte T3: fonte inválida.')
            applied+=wrench_at([pt.coords[0]],[ratio*val],origin);sources.append(s.source)
        free=region.difference(self.soil);weight=free.area*self.pads[0].h*self.pads[0].gamma_kN_m3*self.beam_factor
        if weight:applied+=wrench_at([free.centroid.coords[0]],[[0,0,-weight,0,0,0]],origin)
        for point,pt,F in self.contact:
            if region.covers(point):qdisc+=wrench_at([pt],[np.r_[F,[0.,0.,0.]]],origin)
        qnorm[[0,1,5]]=qdisc[[0,1,5]];qmax=0.;area=0.
        if normal:
            for i in self.tree.query(region,predicate='intersects'):
                ix=self.faces[i];xy=self.xy[ix];clip=self.cells[i].intersection(region)
                if clip.area<=1e-12:continue
                inv=np.linalg.inv(np.column_stack([xy[1]-xy[0],xy[2]-xy[0]]))
                for k in self.ptree.query(clip,predicate='intersects'):
                    p=clip.intersection(self.plates[k]);
                    if p.area<=1e-12:continue
                    ts=constrained_delaunay_triangles(p).geoms
                    if abs(sum(t.area for t in ts)-p.area)>1e-8:raise NetworkError('Corte T3: triangulação de pressão incompleta.')
                    for t in ts:
                        pts=np.asarray(t.exterior.coords[:-1]);uv=(inv@(pts-xy[0]).T).T;N=np.c_[1-uv.sum(axis=1),uv];r=pressure_triangle(np.c_[pts-np.asarray(origin),-N@self.uz[ix]],self.pads[k].ks_kN_m3)
                        area+=r[0];qnorm[[2,3,4]]+=[r[1],r[3],-r[2]];qmax=max(qmax,r[4])
        return dict(applied=applied,ground_quadrature=qdisc,ground_reconstructed=qnorm,beam_weight_kN=weight,sources=sources,q_peak_kPa=qmax,contact_area_m2=area)

    def control_volume(self,region,ports,origin):
        # Use a binary virtual rigid-body motion on the selected nodes. It is a
        # discrete cut, not the traction on the exact geometric section.
        inside=np.asarray([region.buffer(1e-9).covers(Point(pt)) for pt in self.xy]);ixs=inside[self.faces];mixed=np.flatnonzero(ixs.any(axis=1)&~ixs.all(axis=1));totals=defaultdict(lambda:np.zeros(6));counts=defaultdict(int);unassigned=[];full=np.zeros(6)
        for i in np.flatnonzero(ixs.all(axis=1)):
            full+=wrench_at(self.xy[self.faces[i]],self.ef[i],origin)
        for i in mixed:
            ix=self.faces[i][ixs[i]];w=-wrench_at(self.xy[ix],self.ef[i][ixs[i]],origin)
            matches=[k for k,p in ports.items() if self.cells[i].intersection(p['line']).length>1e-9]
            if len(matches)==1:totals[matches[0]]+=w;counts[matches[0]]+=1
            else:unassigned.append(int(i));totals['UNASSIGNED']+=w
        ext=wrench_at(self.xy[inside],(self.applied+self.ground)[inside],origin)
        residual=ext+sum(totals.values(),np.zeros(6))-full
        if np.max(abs(residual))>self.tol*max(1.,self.domain.length):raise NetworkError('Corte T3: balanço discreto incompatível.')
        phys=self.physical(region,origin);physical=phys['applied']+phys['ground_reconstructed'];quadrature=phys['applied']+phys['ground_quadrature'];pout=[]
        for k,p in ports.items():
            w=shifted(totals[k],origin,p['center']);actions=nominal_actions(w,p['axis']);lower=tension_lower_bound(actions['N_kN'],actions['Mt_kNm'],actions['Mz_kNm'],p['width'],self.pads[0].h)
            pout.append(dict(beam=k,center_m=p['center'].tolist(),axis=p['axis'].tolist(),width_m=p['width'],height_m=self.pads[0].h,mixed_elements=counts[k],discrete_wrench_global=w.tolist(),actions=actions,tension_lower_bound_diagnostic_kN=lower,design_eligible=False))
        return dict(case=self.case['case'],kind=self.case['kind'],origin_m=list(origin),area_m2=region.area,ports=pout,unassigned_elements=unassigned,all_ports_attributed=not unassigned and all(counts[k]>0 for k in ports),selected_nodes=int(inside.sum()),mixed_elements=len(mixed),discrete_external=ext.tolist(),discrete_residual=residual.tolist(),physical_applied=phys['applied'].tolist(),physical_contact_quadrature=phys['ground_quadrature'].tolist(),physical_contact_reconstructed=phys['ground_reconstructed'].tolist(),physical_external=physical.tolist(),physical_quadrature_external=quadrature.tolist(),physical_minus_discrete=(physical-ext).tolist(),beam_weight_kN=phys['beam_weight_kN'],full_element_residual=full.tolist(),scope='Torsor de fronteira discreta (seleção nodal); não é tensão ou fluxo resistente físico. O balanço geométrico independente quantifica a diferença de localização.',design_eligible=False)

    def conforming_volume(self,region,ports,origin):
        """Independent nodal recovery on an actual conforming boundary.

        Port-adjacent triangles must be wholly outside all soil domains (and
        hence all pad sources). Only distributed free concrete weight can act
        on these nodes. Remove the inside share of its consistent nodal load.
        Full resultant, not a local stress distribution or resistant proof.
        """
        origin=np.asarray(origin,float);inside=[];outside=[];tol=1e-8
        for i,cell in enumerate(self.cells):
            a=cell.intersection(region).area
            if a<=tol*cell.area:outside.append(i)
            elif cell.area-a<=tol*cell.area:inside.append(i)
            else:raise NetworkError('Corte T3 conforme: elemento atravessa a fronteira.')
        if not inside or not outside:raise NetworkError('Corte T3 conforme: partição vazia.')
        if abs(sum(self.cells[i].area for i in inside)-region.area)>max(1e-7,region.area*1e-8):raise NetworkError('Corte T3 conforme: área incompleta.')
        inn=set(self.faces[inside].ravel());out=set(self.faces[outside].ravel());interface=inn&out
        groups={k:set() for k in ports}
        for n in interface:
            matches=[k for k,p in ports.items() if p['line'].distance(Point(self.xy[n]))<=1e-7]
            if len(matches)!=1:raise NetworkError('Corte T3 conforme: nó de interface não atribuível.')
            groups[matches[0]].add(n)
        for k,ns in groups.items():
            if len(ns)<2:raise NetworkError('Corte T3 conforme: terminal sem nós suficientes.')
            # prove that the shared edges cover the complete physical port
            edges_in=set();edges_out=set()
            for ii,edges in ((inside,edges_in),(outside,edges_out)):
                for i in ii:
                    q=self.faces[i]
                    for a,b in zip(q,np.roll(q,-1)):
                        if a in ns and b in ns:edges.add(tuple(sorted((a,b))))
            common=edges_in&edges_out
            lines=[LineString(self.xy[list(e)]) for e in common]
            if not lines or ports[k]['line'].difference(unary_union(lines).buffer(1e-8)).length>1e-7:
                raise NetworkError('Corte T3 conforme: cobertura incompleta da secção.')
        # Protect the load split: no ground or pad source can act through
        # shape functions of triangles incident to an interface node.
        adjacent=[i for i,q in enumerate(self.faces) if any(n in interface for n in q)]
        if any(self.cells[i].intersection(self.soil).area>1e-10 for i in adjacent):
            raise NetworkError('Corte T3 conforme: triângulo adjacente com solo/ações da sapata.')
        density=self.pads[0].h*self.pads[0].gamma_kN_m3*self.beam_factor
        f=np.zeros_like(self.applied);wi=np.zeros_like(f);wo=np.zeros_like(f)
        for i in inside:
            q=self.faces[i];f[q]+=self.ef[i];wi[q,2]-=self.cells[i].area*density/3
        for i in outside:
            q=self.faces[i];wo[q,2]-=self.cells[i].area*density/3
        ns=sorted(interface)
        # All interface loads must be exactly the sum of consistent weights.
        if not np.allclose((self.applied+self.ground)[ns],(wi+wo)[ns],rtol=1e-7,atol=self.tol):
            raise NetworkError('Corte T3 conforme: cargas nodais de interface incompatíveis.')
        res=[];total=np.zeros(6)
        for k,ns in groups.items():
            ix=sorted(ns);w=wrench_at(self.xy[ix],(f-wi)[ix],ports[k]['center']);total+=shifted(w,ports[k]['center'],origin)
            res.append(dict(beam=k,nodes=len(ix),wrench=w.tolist(),center_m=ports[k]['center'].tolist(),axis=ports[k]['axis'].tolist(),width_m=ports[k]['width'],height_m=self.pads[0].h,design_eligible=False))
        phys=self.physical(region,origin,normal=False);ext=phys['applied']+phys['ground_quadrature'];residual=ext+total
        # independent physical quadrature (not a fitted/corrected traction)
        limit=self.tol*max(1.,self.domain.length)
        if np.max(abs(residual))>limit:raise NetworkError('Corte T3 conforme: equilíbrio físico insuficiente.')
        return dict(ports=res,inside_elements=len(inside),outside_elements=len(outside),physical_external=ext.tolist(),physical_applied=phys['applied'].tolist(),physical_contact_quadrature=phys['ground_quadrature'].tolist(),trace_wrench=total.tolist(),physical_residual=residual.tolist(),equilibrium_ok=True,design_eligible=False,scope='Resultantes nodais em fronteira conforme; peso consistente interior descontado; sem campo resistente qualificado.')
