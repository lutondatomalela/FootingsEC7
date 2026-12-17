"""Mesh-conforming local patches, including adaptive oblique/union meshes.

Select whole ShellMITC4 cells by centroid in a declared geometric strip.
Use actual 24-component element nodal resisting forces and consistent Q4
tributary areas. No projection of stresses on distorted quadrilaterals.
A patch is NOT the requested geometric strip unless geometry matches; even
then weak nodal force assignment is not unique continuum boundary traction.
"""
from collections import defaultdict
from math import isfinite
import numpy as np
import shapely
from shapely.geometry import Polygon, Point
from shapely.strtree import STRtree
from .network_adaptive_mesh import tributaries
from .physical_plate_cuts import EPS, _global
from .punching_mesh import physical_base
from .calculation_progress import checkpoint

SCOPE='Subdomínio de células inteiras, centroide na faixa nominal. Forças nodais reais ShellMITC4; repartição fraca de cargas de fronteira. Sem equivalência automática à faixa geométrica, sem dimensionamento EC2.'


def _reduce(vec,xy,origin):
    f=vec[:,:3];mom=vec[:,3:]+np.cross(np.c_[xy-origin,np.zeros(len(xy))],f)
    return np.r_[f.sum(axis=0),mom.sum(axis=0)]


def patch_audit(ops,pads,nodes,quads,contact_points,nodal_loads,beams,beam_end_nodes,plans,*,owners=None,interface_ties=(),has_friction=False,physical_sources=None,source_nodal_rows=None):
    """Independent of stress recovery: no need for orthogonal Shell axes."""
    owners=owners or {};out=[];names={p.name:i for i,p in enumerate(pads)}
    xy={n.tag:np.array([n.x,n.y],dtype=float) for n in nodes}
    soil={r['node']:np.array([r['soil_Rx_kN'],r['soil_Ry_kN'],r['soil_R_kN'],0.,0.,0.]) for r in contact_points}
    contact_area={r['node']:r['area_m2'] for r in contact_points}
    if len(soil)!=len(contact_points) or len(xy)!=len(nodes) or set(soil)!=set(xy) or set(nodal_loads)-set(xy):raise ValueError('Nodos/ações de contacto incompatíveis.')
    ties={n for pair in interface_ties for n in pair[:2]}
    # Separate actual beam end resisting forces from distributed nodal loads.
    beam_forces=defaultdict(lambda:np.zeros(6));beam_terminal_nodes=set();rib_pads=set()
    for i,b in enumerate(beams):
        if b.internal_rib:rib_pads.add(b.start);rib_pads.add(b.end);continue
        raw=np.asarray(ops.eleResponse(500000+i,'globalForce'),dtype=float)
        if raw.shape!=(12,) or not np.isfinite(raw).all():raise ValueError('Resposta nodal de viga inválida.')
        for n,f in zip(beam_end_nodes[i],raw.reshape(2,6)):
            beam_forces[n]+=f
            # Opposing end actions must not hide an ambiguous individual
            # terminal by cancellation at a shared node.
            if np.linalg.norm(f)>1e-8:beam_terminal_nodes.add(n)
    grouped=defaultdict(list)
    for r in plans:grouped[owners.get(r['member'],r['member'])].append(r)
    active=set(grouped);by=defaultdict(list)
    for idx,(k,*tags) in enumerate(quads):
        if pads[k].name in active:by[pads[k].name].append((idx,tags))
    known_idx=np.arange(6) if has_friction else np.array([2,3,4]);known=lambda v:[float(x) if i in known_idx else None for i,x in enumerate(v)]
    for name,specs in grouped.items():
        checkpoint()
        baseout=dict(physical_element=name,scope=SCOPE)
        try:
            if name in rib_pads:raise ValueError('Nervura incremental: transferência composta não recuperada neste método.')
            if name not in names or not by[name]:raise ValueError('Malha física indisponível.')
            tags=sorted({n for _,ns in by[name] for n in ns});index={n:i for i,n in enumerate(tags)};coords=np.asarray([xy[n] for n in tags]);ncell=len(by[name]);nnode=len(tags)
            ids=np.array([[index[n] for n in ns] for _,ns in by[name]],dtype=int)
            polygons=[Polygon(coords[v]) for v in ids];weights=np.array([tributaries(coords[v]) for v in ids]);areas=np.asarray(shapely.area(polygons));tree=STRtree(polygons);base=shapely.union_all(polygons)
            if np.any(weights<=0) or not np.allclose(weights.sum(axis=1),areas,atol=1e-9,rtol=1e-7) or abs(areas.sum()-base.area)>max(1e-7,1e-7*base.area):raise ValueError('Partição da área Q4 inválida.')
            p=pads[names[name]];physical=physical_base(p);expected=Polygon([_global(p,*v) for v in physical.exterior.coords], [[_global(p,*v) for v in ring.coords] for ring in physical.interiors])
            if base.symmetric_difference(expected).area>max(1e-7,1e-7*expected.area):raise ValueError('Malha não cobre a geometria física declarada.')
            node_area=np.bincount(ids.ravel(),weights=weights.ravel(),minlength=nnode)
            source_area=np.array([contact_area[tag] for tag in tags])
            if not np.allclose(node_area,source_area,atol=1e-9,rtol=1e-6):raise ValueError('Áreas tributárias não coincidem com o contacto real.')
            raw=np.asarray([ops.eleResponse(400000+idx,'forces') for idx,_ in by[name]],dtype=float)
            if raw.shape!=(ncell,24) or not np.isfinite(raw).all():raise ValueError('Forças nodais Shell indisponíveis.')
            raw=raw.reshape(ncell,4,6)
            ext=np.asarray([soil[tag]+np.asarray(nodal_loads.get(tag,[0.]*6)) for tag in tags]);bf=np.asarray([beam_forces.get(tag,np.zeros(6)) for tag in tags]);centroids=np.asarray(shapely.centroid(polygons));centxy=np.c_[shapely.get_x(centroids),shapely.get_y(centroids)]
            global_scale=max(1.,float(np.max(np.abs(raw))),float(np.max(np.abs(ext))),float(np.max(np.abs(bf))))
            sources={i:s for i,s in enumerate(physical_sources) if s.pad==name} if physical_sources is not None else None
            source_rows=[r for r in source_nodal_rows if r["pad"]==name] if source_nodal_rows is not None else None
            for spec in specs:
                checkpoint();record={**baseout,**spec}
                try:
                    o=np.asarray(spec['origin_global'],dtype=float);n=np.asarray(spec['normal_global'],dtype=float)*spec['side'];n/=np.linalg.norm(n);t=np.array([-n[1],n[0]]);width=float(spec['strip_width_m']);length=float(spec['strip_length_m'])
                    if not np.isfinite(np.r_[o,n,width,length]).all() or min(width,length)<=0:raise ValueError('Faixa nominal inválida.')
                    target=Polygon([o-width/2*t,o+width/2*t,o+length*n+width/2*t,o+length*n-width/2*t]).intersection(base)
                    if target.area<=EPS:raise ValueError('Faixa nominal sem área física.')
                    ix=np.asarray(tree.query(target),dtype=int);choose=ix[shapely.covers(target,centroids[ix])]
                    if not len(choose):raise ValueError('Nenhum centroide de célula na faixa nominal; refinar a malha.')
                    patch=shapely.union_all([polygons[i] for i in choose]);inter=patch.intersection(target).area
                    parts=list(patch.geoms) if patch.geom_type=='MultiPolygon' and spec.get('full_partition') else [patch]
                    if any(g.geom_type!='Polygon' or g.interiors for g in parts):raise ValueError('Subdomínio de células desconexo ou com abertura.')
                    selected=ids[choose];fracarea=np.bincount(selected.ravel(),weights=weights[choose].ravel(),minlength=nnode);frac=fracarea/node_area;mask=frac>1e-10;whole=frac>=1.-1e-8;partial=mask & ~whole
                    if np.any(frac>1+1e-8):raise ValueError('Frações tributárias superiores a um.')
                    if any(tags[i] in ties for i in np.flatnonzero(mask)):raise ValueError('Interface equalDOF no subdomínio; forças de restrição não recuperadas.')
                    if any(tags[i] in beam_terminal_nodes for i in np.flatnonzero(partial)):raise ValueError('Extremidade de viga na fronteira discreta; repartição da força concentrada não definida.')
                    internal=np.zeros((nnode,6));np.add.at(internal,selected.ravel(),raw[choose].reshape(-1,6));external=frac[:,None]*ext-bf*whole[:,None]
                    residual=internal-external
                    int_res=float(np.max(np.abs(residual[whole][:,known_idx]))) if np.any(whole) else 0.
                    flux=_reduce(residual[partial],coords[partial],o);body=_reduce(external[mask],coords[mask],o);int_total=_reduce(internal[mask],coords[mask],o);close=body+flux
                    # Independent checks: aggregate rigid-body equilibrium of selected shells and
                    # interior/full-star equations; do not force closure.
                    scale=np.maximum(1.,np.abs(body)+np.abs(flux));rel=np.abs(close)/scale
                    tol=max(1e-5,1e-7*global_scale)
                    numeric=bool(int_res<=tol and np.max(np.abs(int_total[known_idx]))<=max(tol,tol*len(choose)) and max(rel[known_idx])<=1e-5)
                    record.update(plate_area_m2=float(base.area),plate_cells=ncell,status='EQUILÍBRIO DISCRETO — POR VERIFICAR' if numeric else 'RESIDUAL DISCRETO EXCEDIDO — POR VERIFICAR',target_area_m2=target.area,patch_area_m2=patch.area,coverage_target=inter/target.area,coverage_patch=inter/patch.area,geometry_difference_m2=patch.symmetric_difference(target).area,target_geometry_match=bool(patch.symmetric_difference(target).area<=1e-7 and patch.hausdorff_distance(target)<=1e-7),geometry_hausdorff_m=patch.hausdorff_distance(target),patch_cells=len(choose),whole_star_nodes=int(whole.sum()),boundary_nodes=int(partial.sum()),interior_max_residual=int_res,interior_tolerance=tol,body_wrench=known(body),boundary_wrench=known(flux),internal_rigid_body_residual=known(int_total),closure_residual=known(close),max_relative_residual=float(max(rel[known_idx])),patch_boundary_global_m=[list(v) for v in parts[0].exterior.coords] if len(parts)==1 else [],patch_components_global_m=[[list(v) for v in g.exterior.coords] for g in parts],selected_shell_tags=[400000+by[name][i][0] for i in choose],boundary_nodal=[dict(node=tags[i],xy_m=coords[i].tolist(),tributary_fraction=float(frac[i]),wrench=known(residual[i])) for i in np.flatnonzero(partial)],scope=SCOPE)
                    if physical_sources is not None and numeric and record["target_geometry_match"]:
                        from .strip_head_flux import head_flux
                        record["head_flux"]=head_flux(target,o,n,coords,ids,choose,frac,internal,np.asarray([soil[tag] for tag in tags]),bf,np.asarray([nodal_loads.get(tag,[0.]*6) for tag in tags]),sources,source_rows,tags,known_idx,[400000+idx for idx,_ in by[name]])
                except (ValueError,TypeError,KeyError,ArithmeticError,shapely.errors.GEOSException) as exc:record.update(status='NÃO AVALIÁVEL',reason=str(exc))
                out.append(record)
        except (ValueError,TypeError,KeyError,ArithmeticError,shapely.errors.GEOSException) as exc:
            out.extend({**baseout,**r,'status':'NÃO AVALIÁVEL','reason':str(exc)} for r in specs)
    return out


def export_rows(result):
    for c in result.cases:
        for r in c.horizontal_audit.get('discrete_strip_patches',[]):
            yield dict(caso=c.case,tipo=c.kind,**{k:v for k,v in r.items() if k not in ('boundary_nodal','selected_shell_tags','patch_boundary_global_m','patch_components_global_m','head_flux')})


def head_rows(result):
    for c in result.cases:
        for r in c.horizontal_audit.get('discrete_strip_patches',[]):
            base=dict(caso=c.case,tipo=c.kind,member=r['member'],physical_element=r['physical_element'],id=r['id'])
            h=r.get('head_flux')
            if not h or h['status']!='INTERVALO NODAL — POR VERIFICAR':
                yield dict(**base,status='NÃO AVALIÁVEL',reason=(h or {}).get('reason',r.get('reason','Faixa não coincidente ou sem fecho numérico.')))
                continue
            for i,comp in enumerate(h['components']):
                yield dict(**base,status=h['status'],component=comp,unit='kN' if i<3 else 'kNm',lower=h['head_lower_6d'][i],upper=h['head_upper_6d'][i],fixed=h['head_fixed_6d'][i],head_length_m=h['head_length_m'],head_ambiguous_nodes=h['head_ambiguous_nodes'],source_relative_residual=h['source_relative_residual'],crossing_line_sources=h.get('crossing_line_sources',0),scope=h['scope'])
