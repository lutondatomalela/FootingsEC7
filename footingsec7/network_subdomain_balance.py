"""Auditoria 6D de volumes de controlo nodais em redes ShellMITC4+nervura.

Não substitui a integração de tensões na fronteira, que é dependente da
malha. Cada subdomínio é um conjunto de elementos inteiros, e cargas/solo
nos nós fronteira são partilhados pela fracção de área tributária. O fluxo
residual é, por definição, a transmissão com o complemento da estrutura.
A informação é de EQUILÍBRIO do modelo elástico, nunca de capacidade EC2.
"""
from __future__ import annotations
from math import hypot, isfinite
from .foundation_network import NetworkError


def _force_vector(ops, tag, response, expected):
    raw=ops.eleResponse(tag,response)
    if raw is None or len(raw)!=expected:
        raise NetworkError(f'Subdomínio: elemento {tag} sem {expected} esforços {response}.')
    try:
        out=tuple(float(v) for v in raw)
    except (ValueError,TypeError) as exc:
        raise NetworkError(f'Subdomínio: esforço não numérico no elemento {tag}.') from exc
    if not all(isfinite(v) for v in out):
        raise NetworkError(f'Subdomínio: esforço não finito no elemento {tag}.')
    return out


def _add(vectors, tag, values):
    vec=vectors.setdefault(tag,[0.]*6)
    for k,value in enumerate(values):vec[k]+=value


def _resultant(vectors, coords, origin):
    """Acumula [Fx,Fy,Fz,Mx,My,Mz] no mesmo ponto de redução (XY,0)."""
    f=[0.]*6
    for tag,vec in vectors.items():
        if tag not in coords:raise NetworkError(f'Subdomínio: nó {tag} sem coordenadas.')
        x,y=coords[tag];x-=origin[0];y-=origin[1]
        for j in range(6):f[j]+=vec[j]
        f[3]+=y*vec[2]
        f[4]-=x*vec[2]
        f[5]+=x*vec[1]-y*vec[0]
    return f


def audit_rib_control_volumes(ops, nodes, quads, beams, rib_tags, rib_segments,
                              contact_points, nodal_loads, *, external_beam_nodes=(),
                              interface_ties=(), plate_elements=None, physical_sources=None):
    """Forças 6D em subdomínios com nervuras, a partir de elementos reais.

    `nodal_loads` está em eixos XYZ, com Z positivo para cima e os binários
    exactamente na convenção `ops.load`. Reacções de solo são positivas
    como forças do solo SOBRE a fundação. `forces` (ShellMITC4) e
    `globalForce` (elasticBeamColumn) são forças internas nodais.

    Mantém o registo separado da fronteira e o complemento. Este balanço
    NÃO recupera uma força de corte EC2, pois a divisão das cargas nos nós
    de fronteira é tributária e depende da discretização.
    """
    if not rib_tags:return []
    coords={n.tag:(float(n.x),float(n.y)) for n in nodes}
    shell={};quad_data=[];nodal_areas={n.tag:0. for n in nodes}
    for k,(pad,a,b,c,d) in enumerate(quads):
        tag=400000+k
        raw=_force_vector(ops,tag,'forces',24)
        e={n:raw[6*j:6*j+6] for j,n in enumerate((a,b,c,d))}
        shell[tag]=e
        pts=[coords[n] for n in (a,b,c,d)]
        area=.5*abs(sum(pts[i][0]*pts[(i+1)%4][1]-pts[(i+1)%4][0]*pts[i][1] for i in range(4)))
        if area<=1e-12:raise NetworkError(f'Subdomínio: Shell {tag} com área nula.')
        quad_data.append(dict(tag=tag,pad=pad,nodes=(a,b,c,d),
                              cx=sum(x for x,y in pts)/4.,cy=sum(y for x,y in pts)/4.,area=area))
        for n in (a,b,c,d):nodal_areas[n]+=area/4.
    beams_global={};full_internal={}
    for e in shell.values():
        for n,vec in e.items():_add(full_internal,n,vec)
    for index,b in enumerate(beams):
        tags=rib_tags.get(index)
        if tags is None:
            tags=[500000+index]
            ends=[(external_beam_nodes[index][0],external_beam_nodes[index][1])]
        elif tags:
            ends=rib_segments[index]
        else:continue
        for tag,(a,z) in zip(tags,ends):
            raw=_force_vector(ops,tag,'globalForce',12)
            bynode={a:raw[:6],z:raw[6:]}
            beams_global[tag]=bynode
            for node,vec in bynode.items():_add(full_internal,node,vec)
    soil={}
    for pt in contact_points:
        tag=pt['node']
        if tag not in coords:raise NetworkError(f'Subdomínio: mola em nó desconhecido {tag}.')
        if tag in soil:raise NetworkError(f'Subdomínio: mola duplicada no nó {tag}.')
        soil[tag]=[float(pt['soil_Rx_kN']),float(pt['soil_Ry_kN']),
                   float(pt['soil_R_kN']),0.,0.,0.]
    for n in coords:
        if n not in soil:raise NetworkError(f'Subdomínio: falta reacção de solo no nó {n}.')
        if nodal_areas[n]<=1e-12:raise NetworkError(f'Subdomínio: nó órfão de Shell {n}.')
    for n,vec in nodal_loads.items():
        if n not in coords or len(vec)!=6 or not all(isfinite(float(v)) for v in vec):
            raise NetworkError('Subdomínio: carga nodal inválida ou sem nó físico.')
    if interface_ties:
        # MPCs podem concentrar forças entre nós coincidentes; a simples
        # repartição por área não representa a tracção dessa interface.
        return [dict(rib=beams[i].name,status='NÃO AVALIÁVEL — MPC',
            reason='equalDOF em interface de placas: recuperar forças de restrição antes de auditar subdomínios.',
            ec2_design_eligibility='NÃO') for i,tags in rib_tags.items() if tags]
    out=[]
    for i,tags in rib_tags.items():
        if not tags:continue
        beam=beams[i]
        ax,ay=float(beam.start_x),float(beam.start_y)
        bx,by=float(beam.end_x),float(beam.end_y)
        L=hypot(bx-ax,by-ay)
        if L<1e-9:raise NetworkError('Subdomínio: nervura sem eixo físico.')
        tx,ty=(bx-ax)/L,(by-ay)/L
        # Faixa de células INTEIRAS. Largura nominal 2b; alargar apenas
        # para incluir pelo menos uma fileira transversal se necessário.
        nominal=2.*beam.b
        candidates=[]
        for q in quad_data:
            dx,dy=q['cx']-ax,q['cy']-ay
            s=dx*tx+dy*ty
            d=abs(dx*ty-dy*tx)
            if -1e-8<=s<=L+1e-8:candidates.append((d,q))
        if not candidates:
            out.append(dict(rib=beam.name,status='NÃO AVALIÁVEL — SEM CÉLULAS',
                            ec2_design_eligibility='NÃO'));continue
        halfwidth=max(beam.b,min(d for d,q in candidates)+1e-9)
        chosen=[q for dist,q in candidates if dist<=halfwidth+1e-9]
        included={q['tag'] for q in chosen}
        subinternal={};a_sub={n:0. for n in coords}
        for q in chosen:
            for n,vec in shell[q['tag']].items():_add(subinternal,n,vec)
            for n in q['nodes']:a_sub[n]+=q['area']/4.
        for tag in tags:
            if tag not in beams_global:raise NetworkError(f'Subdomínio: nervura {tag} não recuperada.')
            for n,vec in beams_global[tag].items():_add(subinternal,n,vec)
        subloads={};subsoil={};remaining_internal={}
        for n in coords:
            frac=a_sub[n]/nodal_areas[n]
            if not -1e-8<=frac<=1.+1e-8:
                raise NetworkError(f'Subdomínio: fracção tributária inválida no nó {n}.')
            frac=max(0.,min(1.,frac))
            subloads[n]=[float(v)*frac for v in nodal_loads.get(n,(0.,)*6)]
            subsoil[n]=[float(v)*frac for v in soil[n]]
            remaining_internal[n]=[full_internal.get(n,[0.]*6)[k]-subinternal.get(n,[0.]*6)[k]
                                   for k in range(6)]
        origin=((ax+bx)/2.,(ay+by)/2.)
        inner=_resultant(subinternal,coords,origin)
        loads=_resultant(subloads,coords,origin)
        ground=_resultant(subsoil,coords,origin)
        flux=[inner[k]-loads[k]-ground[k] for k in range(6)]
        allvec=_resultant(full_internal,coords,origin)
        all_load=_resultant(nodal_loads,coords,origin)
        all_ground=_resultant(soil,coords,origin)
        full_residual=[allvec[k]-all_load[k]-all_ground[k] for k in range(6)]
        # Construir o lado exterior SEM reutilizar `flux`: comprova que a
        # partição de todos os ELEMENTOS, cargas e molas fecha aritmeticamente.
        ext=_resultant(remaining_internal,coords,origin)
        ext_load=[all_load[k]-loads[k] for k in range(6)]
        ext_ground=[all_ground[k]-ground[k] for k in range(6)]
        ext_flux=[ext[k]-ext_load[k]-ext_ground[k] for k in range(6)]
        mismatch=max(abs(flux[k]+ext_flux[k]-full_residual[k]) for k in range(6))
        scale=max(1.,max(abs(v) for v in all_load+all_ground+allvec))
        if mismatch>1e-8*scale:raise NetworkError('Subdomínio: partição 6D não conserva forças e momentos.')
        # A reacção artificial de fixações horizontais/Mz no modelo ENT ou
        # de quaisquer MPCs continua a aparecer em full_residual: não a
        # ocultar com uma correcção forçada nem publicar convergência 6D.
        residual_force=hypot(*full_residual[:3])
        residual_moment=(sum(v*v for v in full_residual[3:]))**.5
        tolF=max(.02,.005*max(1.,(sum(v*v for v in all_load[:3]))**.5))
        tolM=max(.03,.005*max(1.,(sum(v*v for v in all_load[3:]))**.5))
        status=('BALANÇO ELÁSTICO 6D CONSISTENTE — NÃO EC2'
                if residual_force<=tolF and residual_moment<=tolM else
                'NÃO QUALIFICADO — RESTRIÇÕES/RESÍDUOS 6D')
        target_area=nominal*L
        actual_area=sum(q['area'] for q in chosen)
        fixed=None
        if plate_elements is not None:
            from .network_fixed_control import fixed_strip_control
            fixed=fixed_strip_control(plate_elements,beam,physical_sources=physical_sources)
        out.append(dict(rib=beam.name,pad=beam.start,status=status,
             origin_x_m=origin[0],origin_y_m=origin[1],
             nominal_strip_width_m=nominal,selected_halfwidth_m=halfwidth,
             shell_cells=len(chosen),shell_area_m2=actual_area,
             nominal_control_area_m2=target_area,
             area_vs_nominal_fraction=(actual_area/target_area if target_area>0 else None),
             mesh_convergence_status='NÃO DEMONSTRADA — fronteira discreta varia com a malha',
             rib_elements=len(tags),fixed_physical_control=fixed,boundary_transfer_6d=flux,
             outside_transfer_6d=ext_flux,global_residual_6d=full_residual,
             subdomain_load_6d=loads,subdomain_soil_6d=ground,
             residual_force_norm_kN=residual_force,residual_moment_norm_kNm=residual_moment,
             partition_error_6d=mismatch,
             note='Fluxo de fronteira = forças nodais dos elementos na região menos cargas e solo '
                  'repartidos por área tributária. NÃO representa corte resistente EC2; '
                  'os valores dependem da malha e da largura escolhida.',
             ec2_design_eligibility='NÃO — regiões D, tensões/armaduras, convergência local e solo pendentes'))
    return out
