"""Physical geometry checks for explicitly designed D-region STM models.

No inferred effective areas from the concrete footprint. Coordinates m,
forces kN, bar diameters mm. A prismatic compression field must be contained
in the concrete, and each tie is supported by actual straight bar axes.
The checks are necessary, not a proof of admissibility of a complete stress
field (overlapping struts/nodal volumes, splitting and global detail remain).
"""
from math import pi, isfinite
import numpy as np
from shapely.geometry import Polygon, MultiPoint, LineString, Point
from .joint_d_regions import straight_bond_screen
from .foundation import concrete_properties
from .cage_geometry import _segment_distance
from .stm_volume_geometry import box as stm_box, contains as box_contains, intersection as box_intersection


def _vec(x):
    a=np.asarray(x,float)
    if a.shape!=(3,) or not np.isfinite(a).all():raise ValueError('Coordenadas 3D inválidas.')
    return a


def _unit(v):
    l=float(np.linalg.norm(v))
    if l<=1e-10:raise ValueError('Direção degenerada.')
    return v/l


def _positive(x):
    if isinstance(x,bool) or not isfinite(float(x)) or float(x)<=0:raise ValueError('Dimensão não positiva.')
    return float(x)


def audit_stm_geometry(nodes,members,loads,materials,*,footprint,z_bottom_m,z_top_m,cover_mm,
                       strut_sections,tie_bars,external_faces,spreading_zones=None,nodal_volumes=None):
    """Verify rectangular constant-section struts and straight bar paths.

    strut_sections: list of {i,j,width_m,height_m,transverse_xyz} with
    transverse_xyz perpendicular to strut axis. End rectangles at its nodes.
    tie_bars: list of {i,j,bars:[{id,phi_mm,start_xyz,end_xyz}]}.
    external_faces: dict node -> list of {vertices_xyz,force_kN,inward_normal}.
    All coordinates must be expressed in the same frame as the control volume.
    Returns measured areas and bond lengths, plus separate geometric failures.
    """
    poly=Polygon(footprint);zb=float(z_bottom_m);zt=float(z_top_m);c=_positive(cover_mm)/1000
    if not poly.is_valid or poly.area<=0 or not isfinite(zb+zt) or zb>=zt:raise ValueError('Domínio de betão inválido.')
    xyz={k:_vec(v) for k,v in nodes.items()};rows=[];blockers=[];used_bars=set();all_bars=[];out_members=[];out_faces={}
    def contains(points,r=0.):
        a=np.array(points);hull=MultiPoint(a[:,:2]).convex_hull
        if r:hull=hull.buffer(r)
        return bool(a[:,2].min()>=zb+r-1e-8 and a[:,2].max()<=zt-r+1e-8 and poly.buffer(1e-8).covers(hull))
    def emit(item,check,passed,**extra):
        rows.append(dict(element=item,check=check,passed=bool(passed),**extra))
        if not passed:blockers.append(f'{item}: {check}')
    def mapping(values):
        d={}
        for v in values:
            k=frozenset((v['i'],v['j']))
            if len(k)!=2 or k in d:raise ValueError('Geometria de barra repetida/inválida.')
            d[k]=v
        return d
    st=mapping(strut_sections);ti=mapping(tie_bars)
    if set(st)&set(ti):raise ValueError('Mesma barra definida como biela e tirante.')
    cp=concrete_properties(materials);fyd=cp['fyd'];nu=1-materials.fck/250;fcd=cp['fcd']
    active=set();compression={};compression_volumes={};active_tie_sections={};dispersion_pending=[];dispersion_checks=[]
    for m in members:
        i,j=m['i'],m['j'];key=frozenset((i,j));name=f'{i}–{j}';N=float(m['N_kN']);p,q=xyz[i],xyz[j];u=_unit(q-p)
        if not isfinite(N):raise ValueError('Força não finita.')
        row=dict(m)
        # In a common topology a tie can be inactive in one combination,
        # but its actual bars remain physically present. Audit their geometry
        # and collisions without claiming steel resistance or bond for N=0.
        if abs(N)<1e-8 and key not in st and key not in ti:
            out_members.append(row);continue
        active.add(key)
        if N<0 or abs(N)<1e-8 and key in st:
            if key not in st:emit(name,'Secção física da biela em falta',False);out_members.append(row);continue
            compression[key]=(name,max(0.,-N),p,q,u)
            v=st[key];a=_positive(v['width_m']);b=_positive(v['height_m']);e=_unit(_vec(v['transverse_xyz']))
            if abs(float(e@u))>1e-8:raise ValueError('Eixo transversal da biela não perpendicular.')
            f=np.cross(u,e);corners=[x+sa*a/2*e+sb*b/2*f for x in (p,q) for sa in (-1,1) for sb in (-1,1)]
            if -N>1e-8:compression_volumes[key]=(name,stm_box((p+q)/2,np.column_stack((u,e,f)),(np.linalg.norm(q-p)/2,a/2,b/2)),{i:corners[:4],j:corners[4:]})
            area=a*b*1e6;stress=1000*max(0.,-N)/area
            emit(name,'Prisma comprimido contido no betão',contains(corners),area_mm2=area)
            emit(name,'Compressão da biela fendilhada',stress<=.6*nu*fcd,stress_MPa=stress,limit_MPa=.6*nu*fcd,reference='6.56')
            row.update(area_mm2=area,face_i_mm2=area,face_j_mm2=area)
        else:
            if key not in ti:emit(name,'Trajetos físicos do tirante em falta',False);out_members.append(row);continue
            bars=ti[key]['bars'];diameters=[];lengths=[];bar_ok=True;segments=[];offsets=[]
            if not bars:raise ValueError('Tirante sem varões.')
            for v in bars:
                bid=v['id'];phi=_positive(v['phi_mm']);a,b=_vec(v['start_xyz']),_vec(v['end_xyz']);r=c+phi/2000
                if bid in used_bars:raise ValueError('Varão creditado mais de uma vez; declarar tirante contínuo explicitamente.')
                used_bars.add(bid)
                all_bars.append((str(bid),name,a,b,phi))
                if (b-a)@u<0:a,b=b,a
                parallel=abs(float(_unit(b-a)@u)-1)<=1e-8
                xa=float((p-a)@u);xb=float((b-q)@u);offset=(a-p)-float((a-p)@u)*u
                # The declared tie axis must be the centroid of its steel,
                # so its force is not silently shifted to another level.
                offsets.append(offset);diameters.append(phi);lengths.append((xa*1000,xb*1000));segments.append((a,b,phi))
                ok=parallel and min(xa,xb)>=-1e-9 and contains([a,b],r)
                bar_ok &= ok;emit(name+'/'+str(bid),'Percurso e recobrimento do varão',ok,lb_i_mm=xa*1000,lb_j_mm=xb*1000)
            steel=np.pi*np.square(diameters)/4;area=float(sum(steel));offset=np.average(offsets,axis=0,weights=steel)
            emit(name,'Centro de gravidade do aço coincide com eixo do tirante',np.linalg.norm(offset)<=1e-6,offset_m=offset.tolist())
            # Conservative EC2 8.2 clear spacing (aggregate size, diameter, 20 mm).
            for k,(a,b,phi) in enumerate(segments):
                for l,(d,e,psi) in enumerate(segments[:k]):
                    off=(d-a)-float((d-a)@u)*u;clear=np.linalg.norm(off)*1000-(phi+psi)/2
                    required=max(phi,psi,20.,float(materials.max_aggregate_mm)+5)
                    emit(name,f'Distância livre varões {l+1}/{k+1}',clear>=required-1e-8,clear_mm=float(clear),required_mm=required)
            sigma=1000*max(0.,N)/area;emit(name,'Resistência do aço do tirante',sigma<=fyd,stress_MPa=sigma,limit_MPa=fyd)
            # Use each actual diameter; conservative unfavorable bond, no alpha reductions.
            for k,(phi,(la,lb)) in enumerate(zip(diameters,lengths)) if sigma>1e-10 else []:
                _,_,req=straight_bond_screen(phi,materials,sigma_sd_MPa=min(fyd,sigma))
                emit(name,f'Amarração reta varão {k+1}',min(la,lb)>=req-1e-8,required_mm=req,available_i_mm=la,available_j_mm=lb)
            row.update(area_mm2=area,phi_mm=max(diameters),lb_i_mm=min(a for a,b in lengths),lb_j_mm=min(b for a,b in lengths))
            if N>1e-8:active_tie_sections[key]=(name,i,j,u,segments)
        out_members.append(row)
    if (set(st)|set(ti))-active:raise ValueError('Geometria sem barra ativa correspondente.')
    # §6.5.3(3): both independent transverse directions of each compressed
    # field require review. The declared a,b,H zone is checked against the
    # concrete and its actual continuous bar paths; no implied credit from
    # the main reinforcement. This remains a restricted explicit model.
    spread_dirs={key:[] for key in compression}
    for z in spreading_zones or []:
        key=frozenset((z['i'],z['j']))
        if key not in compression:raise ValueError('Dispersão sem biela ativa definida.')
        name,F,p,q,u=compression[key];direction=_unit(_vec(z['direction_xyz']));center=_vec(z['center_xyz'])
        if abs(float(direction@u))>1e-8:raise ValueError('Dispersão: direção não transversal à biela.')
        other=np.cross(u,direction);offset=(center-p)-float((center-p)@u)*u
        a,b,H,thickness=(_positive(z[k]) for k in ('a_mm','b_mm','H_mm','thickness_mm'))
        if a>b or (b>H/2 and a>H/2):raise ValueError('Geometria de dispersão fora do domínio das expressões 6.58/6.59.')
        if any(abs(float(direction@v))>1e-8 for v in spread_dirs[key]):raise ValueError('Direções de dispersão repetidas ou não ortogonais.')
        spread_dirs[key].append(direction)
        corners=[center+sa*H/2000*u+sb*b/2000*direction+sc*thickness/2000*other for sa in (-1,1) for sb in (-1,1) for sc in (-1,1)]
        axis_ok=np.linalg.norm(offset)<=1e-6 and 0<=float((center-p)@u)<=np.linalg.norm(q-p)+1e-8
        emit(name,'Domínio físico de dispersão contido no betão',contains(corners) and axis_ok)
        T=.25*F*((b-a)/b if b<=H/2 else 1-.7*a/(H/2));bars=z['bars'];areas=[];lengths=[];barids=[]
        for bar in bars:
            bid=bar['id'];phi=_positive(bar['phi_mm']);start,end=_vec(bar['start_xyz']),_vec(bar['end_xyz']);r=c+phi/2000
            if bid in used_bars:raise ValueError('Varão creditado em mais de um mecanismo resistente.')
            used_bars.add(bid);barids.append(bid)
            all_bars.append((str(bid),name+" / dispersão",start,end,phi))
            if (end-start)@direction<0:start,end=end,start
            off=(start-center)-float((start-center)@direction)*direction
            la=float((center-start)@direction)*1000-b/2;lb=float((end-center)@direction)*1000-b/2
            # Bar crosses the full dispersion zone and anchors beyond its two
            # edges. Only straight bars credited; conservative by construction.
            valid=(abs(float(_unit(end-start)@direction)-1)<=1e-8 and abs(float(off@u))<=H/2000+1e-8 and abs(float(off@other))<=thickness/2000+1e-8 and contains([start,end],r))
            emit(name+'/'+str(bid),'Percurso de armadura de dispersão',valid)
            areas.append(pi*phi**2/4);lengths.append((phi,la,lb))
        A=sum(areas);sigma=1000*T/A if A else (0. if T<=1e-10 else float('inf'))
        emit(name,'Armadura de dispersão',T<=1e-10 or A>0 and sigma<=fyd,As_required_mm2=1000*T/fyd,As_provided_mm2=A,reference='6.58' if b<=H/2 else '6.59')
        for phi,la,lb in lengths if T>1e-10 else []:
            _,_,req=straight_bond_screen(phi,materials,sigma_sd_MPa=min(fyd,sigma));emit(name,'Amarração da armadura de dispersão',min(la,lb)>=req-1e-8,available_i_mm=la,available_j_mm=lb,required_mm=req)
        dispersion_checks.append(dict(member=name,T_kN=T,As_required_mm2=1000*T/fyd,As_provided_mm2=A,direction_xyz=direction.tolist(),bar_ids=barids))
    for key,dirs in spread_dirs.items():
        if len(dirs)!=2 and compression[key][1]>1e-8:dispersion_pending.append(compression[key][0])
    # Rectangular nodal zones are explicit physical proposals. Intersections
    # of incident compression fields are only eligible inside their common
    # declared zone. Nonincident overlaps cannot credit the same volume as
    # independent uniaxial fields. No inferred multiaxial strength increase.
    nodal_volumes={} if nodal_volumes is None else nodal_volumes
    if not isinstance(nodal_volumes,dict) or set(nodal_volumes)-set(xyz):raise ValueError('Volumes nodais STM inválidos.')
    zones={};node_pending=[];volume_overlaps=[]
    for k,v in nodal_volumes.items():
        z=stm_box(v['center_xyz'],v.get('axes',np.eye(3)),np.asarray(v['dimensions_m'],float)/2)
        zones[k]=z
        emit(str(k),'Volume nodal contido no betão e contém o nó',contains(z['vertices']) and box_contains(z,[xyz[k]]))
    for k,z in zones.items():
        for key,(name,v,faces) in compression_volumes.items():
            if k in key:emit(f'{k} / {name}','Face da biela contida no volume nodal',box_contains(z,faces[k]))
            else:
                pts,vol=box_intersection(z,v)
                if vol>1e-12:emit(f'{k} / {name}','Volume nodal sem interferência de biela não incidente',False,overlap_m3=vol)
    for i,(k,z) in enumerate(zones.items()):
        for other,v in list(zones.items())[:i]:
            pts,vol=box_intersection(z,v)
            if vol>1e-12:emit(f'{k} / {other}','Volumes nodais distintos sem sobreposição',False,overlap_m3=vol)
    for i,(key,(name,v,faces)) in enumerate(compression_volumes.items()):
        for other,(label,w,_) in list(compression_volumes.items())[:i]:
            pts,vol=box_intersection(v,w)
            if vol<=1e-12:continue
            shared=key&other
            if len(shared)!=1:
                emit(f'{name} / {label}','Bielas não incidentes sem sobreposição',False,overlap_m3=vol)
                state='NÃO OK'
            else:
                node=next(iter(shared));z=zones.get(node)
                if z is None:
                    node_pending.append(str(node));state='VOLUME NODAL POR DEFINIR'
                else:
                    ok=box_contains(z,pts);state='CONTIDA NO NÓ' if ok else 'NÃO OK'
                    emit(f'{name} / {label}','Sobreposição confinada ao volume nodal comum',ok,overlap_m3=vol,node=str(node))
            volume_overlaps.append(dict(strut_A=name,strut_B=label,volume_m3=vol,status=state))
    # Absence of a zone is not a zero-size node or an approval, even when
    # only one compression member arrives at it.
    node_pending.extend(str(k) for key in compression_volumes for k in key if k not in zones)
    # An anchored tensile node also needs a physical nodal volume, even if
    # no compressed member reaches it in this particular combination.
    # A centroid lying in the node is not sufficient: each actual bar must
    # pass through that node. Test the entire circular bar section at the
    # plane through the node normal to the tie axis (exact projection on
    # each orthogonal face of the declared rectangular node volume).
    tie_node_checks=[]
    for key,(name,i,j,u,segments) in active_tie_sections.items():
        for k in (i,j):
            z=zones.get(k)
            if z is None:
                node_pending.append(str(k));continue
            for number,(a,b,phi) in enumerate(segments,1):
                direction=_unit(b-a);den=float(direction@u)
                if abs(den)<1e-8:
                    emit(f'{name} / {k} / varão {number}','Varão atravessa o volume nodal',False);continue
                distance=float((xyz[k]-a)@u)/den
                point=a+distance*direction
                projection=(point-z['center'])@z['axes']
                # Axis of the circular cross-section is the actual bar axis.
                radius=phi/2000.;extent=radius*np.sqrt(np.maximum(0.,1-(direction@z['axes'])**2))
                ok=(-1e-8<=distance<=np.linalg.norm(b-a)+1e-8 and np.all(abs(projection)+extent<=z['half']+1e-8))
                detail=dict(tie=name,node=str(k),bar_number=number,section_center_m=point.tolist(),passed=bool(ok))
                tie_node_checks.append(detail)
                emit(f'{name} / {k} / varão {number}','Varão atravessa o volume nodal',ok)
    for k in xyz:
        if np.linalg.norm(_vec(loads.get(k,(0,0,0))))>1e-8 and k not in zones:node_pending.append(str(k))
    node_pending=sorted(set(node_pending))
    # All credited bars share the same physical volume, regardless of the
    # member, label or mechanism to which the designer assigned them. Compare
    # finite straight axes (not infinite lines), including opposite groups.
    # Parallel bars require EC2 clear distance; other bars may touch in this
    # geometric screen, but not overlap. This does not certify tolerances.
    bar_conflicts=[];bar_pairs=0
    for k,(bid,group,a,b,phi) in enumerate(all_bars):
        u=_unit(b-a)
        for oid,other,c0,d0,psi in all_bars[:k]:
            v=_unit(d0-c0);parallel=abs(float(u@v))>=1-1e-10
            required=max(phi,psi,20.,float(materials.max_aggregate_mm)+5) if parallel else 0.
            # Axes with separated projections do not constitute adjacent
            # parallel layers; still reject possible geometrical overlap.
            if parallel:
                x=sorted((float((c0-a)@u),float((d0-a)@u)))
                if min(float(np.linalg.norm(b-a)),x[1])<=max(0.,x[0])+1e-9:required=0.
            radii=(phi+psi)/2
            sep=np.maximum(0.,np.maximum(np.minimum(a,b)-np.maximum(c0,d0),np.minimum(c0,d0)-np.maximum(a,b)))
            bar_pairs+=1
            if np.linalg.norm(sep)*1000>radii+required+1e-6:continue
            clear=_segment_distance(a,b,c0,d0)*1000-radii
            if clear<required-1e-6:
                detail=dict(bar_A=bid,bar_B=oid,group_A=group,group_B=other,clear_mm=float(clear),required_mm=required)
                bar_conflicts.append(detail)
                emit(f'{bid} / {oid}','Interferência de armaduras ou distância livre insuficiente',False,**detail)
    emit('Conjunto de armaduras','Compatibilidade geométrica entre grupos',not bar_conflicts,pairs_checked=bar_pairs,bars_checked=len(all_bars))
    if set(external_faces)-set(xyz):raise ValueError('Face exterior sem nó.')
    physical_faces=[]
    for k,p in xyz.items():
        ext=_vec(loads.get(k,(0,0,0)));total=np.zeros(3);moment=np.zeros(3);faces=[]
        for face in external_faces.get(k,[]):
            pts=np.array([_vec(v) for v in face['vertices_xyz']]);n=_unit(_vec(face['inward_normal']));force=_vec(face['force_kN'])
            if len(pts)<3:raise ValueError('Face exterior sem polígono.')
            e=_unit(pts[1]-pts[0]);f=np.cross(n,e)
            if abs(float(e@n))>1e-8 or np.max(abs((pts-pts[0])@n))>1e-8:raise ValueError('Face exterior não plana.')
            uv=(pts-pts[0])@np.column_stack((e,f));shape=Polygon(uv)
            if not shape.is_valid or shape.area<=1e-12:raise ValueError('Face exterior inválida.')
            area=shape.area*1e6;cent=pts[0]+shape.centroid.x*e+shape.centroid.y*f
            # Faces in the same plane may touch at their boundaries but
            # must not credit the same physical bearing area twice. Compare
            # in the current face's orthonormal 2D coordinate system.
            for previous_node,previous_pts in physical_faces:
                if np.max(abs((previous_pts-pts[0])@n))<=1e-8:
                    other=Polygon((previous_pts-pts[0])@np.column_stack((e,f)))
                    overlap=shape.intersection(other).area
                    emit(f'{k} / {previous_node}','Faces exteriores sem dupla contabilização da área',overlap<=1e-10,overlap_mm2=overlap*1e6)
            physical_faces.append((str(k),pts))
            if k in zones:emit(str(k),'Face exterior contida no volume nodal',box_contains(zones[k],pts))
            # The face is a compression plane; not an arbitrary tensile port.
            normal=force@n;trans=np.linalg.norm(force-normal*n)
            total+=force;moment+=np.cross(cent-p,force)
            emit(str(k),'Face de compressão física',contains(pts) and normal>=-1e-8 and trans<=1e-8*max(1.,np.linalg.norm(force)),area_mm2=area)
            faces.append(dict(force_kN=force.tolist(),area_mm2=area))
        emit(str(k),'Faces exteriores reproduzem força e momento no nó',np.linalg.norm(total-ext)<=1e-8*max(1.,np.linalg.norm(ext)) and np.linalg.norm(moment)<=1e-8*max(1.,np.linalg.norm(ext)),force_residual_kN=(total-ext).tolist(),moment_residual_kNm=moment.tolist())
        out_faces[k]=faces
    return dict(status='GEOMETRIA DESFAVORÁVEL' if blockers else 'COMPARAÇÕES GEOMÉTRICAS SATISFEITAS — REGIÃO D POR VALIDAR',checks=rows,blockers=blockers,measured_members=out_members,measured_external_faces=out_faces,dispersion_checks=dispersion_checks,dispersion_pending=dispersion_pending,bar_conflicts=bar_conflicts,bar_pairs_checked=bar_pairs,nodal_volumes_pending=node_pending,tie_node_checks=tie_node_checks,compression_volume_overlaps=volume_overlaps,limitations='Apenas prismas e varões retos explicitamente definidos. A geometria das zonas nodais e sobreposições não demonstra o campo de tensões, a dispersão transversal, a compatibilidade com armaduras não declaradas, dobras, tolerâncias de execução ou a validade física da topologia.')
