"""Conservative *discrete* force transfer across mesh-conforming vertical cuts.

A cut is only computed when the x = constant station coincides with entire
ShellMITC4 edges and all intersected beam elements end on the plane. The sum
of element nodal forces on the left is balanced against the actual external
loads and soil reactions, apportioned by the tributary Shell areas. This is
an exact accounting of the *discrete* model, not a continuous stress field,
an EC2 section design, or a substitute for verifying the D-regions.
"""
from __future__ import annotations
from math import isfinite, hypot
from .foundation_network import NetworkError


def _six(raw, name):
    try:
        a=tuple(float(v) for v in raw)
    except (ValueError, TypeError) as exc:
        raise NetworkError(f'Corte conforme: resposta inválida de {name}.') from exc
    if len(a)!=6 or not all(isfinite(v) for v in a):
        raise NetworkError(f'Corte conforme: seis componentes finitas exigidas em {name}.')
    return a


def _reduce(vectors, xy, origin):
    out=[0.]*6
    for n,v in vectors.items():
        x=xy[n][0]-origin[0]; y=xy[n][1]-origin[1]
        for j in range(6):out[j]+=v[j]
        out[3]+=y*v[2]
        out[4]-=x*v[2]
        out[5]+=x*v[1]-y*v[0]
    return out


def _recover_conforming_axis_sections(ops, nodes, quads, beams, rib_tags, rib_segments,
                                      contact_points, nodal_loads, stations, *, axis,
                                      external_beam_nodes=(), physical_sources=None,
                                      interface_ties=(), tolerance=1e-7):
    """Return 6D left/right cut forces, conditional on conforming topology.

    Sign convention: ``left_transfer_6d`` = element nodal forces on the
    left minus nodal loads and contact allocated to the left. For a balanced
    free subdomain, the right transfer has the opposite sign. A supported
    reaction or non-coincident MPC prevents qualification. Loaded nodes
    exactly on the plane require special splitting and are rejected.
    """
    if axis not in ('x','y'):
        raise NetworkError('Corte conforme: eixo inválido.')
    coord_index=0 if axis=='x' else 1
    if interface_ties:
        raise NetworkError('Corte conforme: força MPC equalDOF não recuperada; não qualificar.')
    if not isfinite(tolerance) or tolerance<=0:
        raise NetworkError('Corte conforme: tolerância inválida.')
    xy={n.tag:(float(n.x),float(n.y)) for n in nodes}
    if len(xy)!=len(nodes):raise NetworkError('Corte conforme: nós duplicados.')
    shell=[]; areas={n:0. for n in xy}
    for k,(_,a,b,c,d) in enumerate(quads):
        tags=(a,b,c,d)
        response=ops.eleResponse(400000+k,'forces')
        if response is None or len(response)!=24:
            raise NetworkError(f'Corte conforme: Shell {k} sem forças nodais.')
        parts=[_six(response[j*6:j*6+6],f'Shell {k}') for j in range(4)]
        pts=[xy[n] for n in tags]
        area=.5*abs(sum(pts[j][0]*pts[(j+1)%4][1]-pts[(j+1)%4][0]*pts[j][1] for j in range(4)))
        if area<1e-10:raise NetworkError('Corte conforme: Shell com área degenerada.')
        for n in tags:areas[n]+=area/4
        shell.append((tags,parts,area))
    beam_parts=[]
    for i,_ in enumerate(beams):
        tags=rib_tags.get(i)
        if tags is None:
            if i not in external_beam_nodes:raise NetworkError('Corte conforme: viga externa sem nós.')
            tags=[500000+i];ends=[external_beam_nodes[i]]
        else:
            ends=rib_segments.get(i,()) if tags else ()
        if len(tags)!=len(ends):raise NetworkError('Corte conforme: segmentos em falta.')
        for tag,(a,b) in zip(tags,ends):
            response=ops.eleResponse(tag,'globalForce')
            if response is None or len(response)!=12:
                raise NetworkError('Corte conforme: viga sem globalForce de 12 componentes.')
            beam_parts.append(((a,b),(_six(response[:6],f'viga {tag}'),
                                      _six(response[6:],f'viga {tag}'))))
    soil={}
    for row in contact_points:
        n=row['node']
        if n in soil or n not in xy:raise NetworkError('Corte conforme: reação duplicada/órfã.')
        soil[n]=_six((row['soil_Rx_kN'],row['soil_Ry_kN'],row['soil_R_kN'],0.,0.,0.),'solo')
    if set(soil)!=set(xy):raise NetworkError('Corte conforme: contacto incompleto.')
    for n,values in nodal_loads.items():
        if n not in xy:raise NetworkError('Corte conforme: carga em nó desconhecido.')
        _six(values,'carga')
    answer=[]
    for cut in stations:
        xcut=float(cut)
        if not isfinite(xcut):raise NetworkError('Corte conforme: abscissa inválida.')
        if not xy:
            raise NetworkError('Corte conforme: não existem nós.')
        minx=min(v[coord_index] for v in xy.values());maxx=max(v[coord_index] for v in xy.values())
        if not minx+tolerance<xcut<maxx-tolerance:
            raise NetworkError('Corte conforme: plano fora da estrutura.')
        side_elements=[[],[]];fractions={n:[0.,0.] for n in xy}
        border=set();cut_edges=set()
        for tags,parts,area in shell:
            xs=[xy[n][coord_index] for n in tags]
            if min(xs)<xcut-tolerance and max(xs)>xcut+tolerance:
                raise NetworkError('Corte conforme: plano atravessa interior de uma Shell; inserir estação na malha.')
            side=0 if max(xs)<=xcut+tolerance else 1
            side_elements[side].append((tags,parts))
            for n in tags:fractions[n][side]+=area/4
            # All edges exactly in x=xcut are reported, independently of element side.
            for a,b in zip(tags,tags[1:]+tags[:1]):
                if abs(xy[a][coord_index]-xcut)<=tolerance and abs(xy[b][coord_index]-xcut)<=tolerance:
                    if hypot(xy[a][0]-xy[b][0],xy[a][1]-xy[b][1])>tolerance:
                        border.update((a,b));cut_edges.add(tuple(sorted((a,b))))
        if not side_elements[0] or not side_elements[1] or not cut_edges:
            raise NetworkError('Corte conforme: sem elementos em ambos os lados ou arestas completas.')
        cut_beams=[[],[]]
        for tags,parts in beam_parts:
            xa,xb=xy[tags[0]][coord_index],xy[tags[1]][coord_index]
            if min(xa,xb)<xcut-tolerance and max(xa,xb)>xcut+tolerance:
                raise NetworkError('Corte conforme: viga atravessa plano sem nó físico no corte.')
            if abs(xa-xcut)<=tolerance and abs(xb-xcut)<=tolerance:
                raise NetworkError('Corte conforme: viga sobre o corte; transferência não separável.')
            cut_beams[0 if max(xa,xb)<=xcut+tolerance else 1].append((tags,parts))
        # Physical point action on cut is unambiguously unsupported, even if
        # its FE equivalent was distributed to neighboring nodes.
        if physical_sources is None:
            raise NetworkError('Corte conforme: origem geométrica de cargas em falta.')
        on_plane=[]
        for src in physical_sources:
            if src.shape=='point' and abs(getattr(src,axis+'1')-xcut)<tolerance:
                on_plane.append(src.source)
            if src.shape=='line' and min(getattr(src,axis+'1'),getattr(src,axis+'2'))-tolerance<=xcut<=max(getattr(src,axis+'1'),getattr(src,axis+'2'))+tolerance:
                on_plane.append(src.source)
        if on_plane:
            raise NetworkError('Corte conforme: ação física sobre/atravessando plano: '+', '.join(sorted(set(on_plane))))
        # Sources are physically classified above. Nodal loads at the cut
        # receive the same tributary-area partition as the soil springs.
        # This is a weak-equilibrium approximation, not a continuum traction.
        internal=[]; external=[];interface=[];full=[]
        origin=(xcut,0.) if axis=='x' else (0.,xcut)
        for side in (0,1):
            nodal={}
            for tags,parts in side_elements[side]+cut_beams[side]:
                for n,part in zip(tags,parts):
                    v=nodal.setdefault(n,[0.]*6)
                    for j in range(6):v[j]+=part[j]
            applied={}
            for n in xy:
                if areas[n]<=0:raise NetworkError('Corte conforme: nó sem área tributária Shell.')
                frac=fractions[n][side]/areas[n]
                if frac< -1e-9 or frac>1+1e-9:
                    raise NetworkError('Corte conforme: fração exterior a [0,1].')
                ld=nodal_loads.get(n,(0.,)*6)
                applied[n]=[frac*(ld[j]+soil[n][j]) for j in range(6)]
            iv=_reduce(nodal,xy,origin)
            ev=_reduce(applied,xy,origin)
            # For the whole discrete domain, the material-interface transfer
            # must equal the global imbalance of the selected elements.
            fv=[a-b for a,b in zip(iv,ev)]
            # The same calculation, explicitly restricted to the mesh cut nodes.
            boundary={n:[nodal.get(n,[0.]*6)[j]-applied[n][j] for j in range(6)] for n in border}
            bv=_reduce(boundary,xy,origin)
            internal.append(iv);external.append(ev);full.append(fv);interface.append(bv)
        residual=[full[0][k]+full[1][k] for k in range(6)]
        nodal_cut_mismatch=[[full[s][k]-interface[s][k] for k in range(6)] for s in (0,1)]
        # Reactions in artificial supports may appear in Fx, Fy, Mz.
        # Report them instead of forcing a fictitious perfect balance.
        answer.append(dict(**({'x_m':xcut} if axis=='x' else {'y_m':xcut}),
            axis=axis,station_m=xcut,origin_xyz_m=[origin[0],origin[1],0.],
            method='forças nodais diretas dos elementos; plano conforme à malha; equilíbrio fraco',
            cut_nodes=len(border),cut_edges=len(cut_edges),
            left_shells=len(side_elements[0]),right_shells=len(side_elements[1]),
            left_beams=len(cut_beams[0]),right_beams=len(cut_beams[1]),
            left_transfer_6d=full[0],right_transfer_6d=full[1],
            left_cut_nodal_6d=interface[0],right_cut_nodal_6d=interface[1],
            interior_balance_residuals_6d=nodal_cut_mismatch,
            left_internal_6d=internal[0],left_external_6d=external[0],
            global_balance_6d=residual,
            combined_cut_Fz_kN=full[0][2], combined_cut_My_kNm=full[0][4],
            combined_cut_Mx_kNm=full[0][3],
            status='TRIAGEM NUMÉRICA — NÃO É DIMENSIONAMENTO EC2',
            ec2_design_eligibility='NÃO'))
    return answer


def recover_conforming_x_sections(ops, nodes, quads, beams, rib_tags, rib_segments,
                                   contact_points, nodal_loads, stations, *,
                                   external_beam_nodes=(), physical_sources=None,
                                   interface_ties=(), tolerance=1e-7):
    return _recover_conforming_axis_sections(ops,nodes,quads,beams,rib_tags,rib_segments,
        contact_points,nodal_loads,stations,axis='x',
        external_beam_nodes=external_beam_nodes,physical_sources=physical_sources,
        interface_ties=interface_ties,tolerance=tolerance)

def recover_conforming_y_sections(ops, nodes, quads, beams, rib_tags, rib_segments,
                                   contact_points, nodal_loads, stations, *,
                                   external_beam_nodes=(), physical_sources=None,
                                   interface_ties=(), tolerance=1e-7):
    return _recover_conforming_axis_sections(ops,nodes,quads,beams,rib_tags,rib_segments,
        contact_points,nodal_loads,stations,axis='y',
        external_beam_nodes=external_beam_nodes,physical_sources=physical_sources,
        interface_ties=interface_ties,tolerance=tolerance)
