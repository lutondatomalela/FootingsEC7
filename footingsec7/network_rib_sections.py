"""Recuperação rastreável dos esforços de nervuras elásticas de placas fundidas.

Resultantes ``localForce`` = acções NODALMENTE equilibradas, em eixos locais
[N,Vy,Vz,T,My,Mz]. Numa secção interior, os esforços à esquerda da
secção são -end_A; à direita são +end_B. Interpola-se apenas dentro de
um segmento ``elasticBeamColumn`` sem cargas distribuídas internas.

As resultantes NÃO se somam automaticamente às cascas ShellMITC4: um
corte total deve transformar forças, binários e excentricidade num único
referencial, com convenção de sinais física, e ainda carece de validação.
"""
from __future__ import annotations
from math import hypot, isfinite, sqrt
from .foundation_network import NetworkError

_NAMES=('N','Vy','Vz','T','My','Mz')
_UNITS=('kN','kN','kN','kNm','kNm','kNm')
_STATIONS=(.25,.50,.75)



def transform_rib_local_to_plate_midplane(rib, sample):
    """Transformação **geométrica** de seis esforços para XYZ e plano Z=0.

    OpenSees geomTransf Linear com vecxz=(0,0,1):
      x=(ux,uy,0), y=(-uy,ux,0), z=(0,0,1).
    localForce do elemento é interpretado como esforço INTERNO da secção,
    usando a convenção documentada em ``recover_embedded_rib``.
    A nervura incremental ocupa a região sob a casca: centróide em
    z=-h_total/2 relativamente à superfície média da placa (z=0).
    Para transportar o binário para z=0: M_0=M_r+(r_r-r_0)×F.

    Não contém qualquer soma com os momentos da ShellMITC4. NÃO É EC2.
    """
    if not rib.get('samples') or not rib.get('beam_total_h_m'):
        raise NetworkError('Transformação de nervura sem eixo ou altura total auditável.')
    a,b=rib['samples'][0],rib['samples'][-1]
    length=hypot(b['x_m']-a['x_m'],b['y_m']-a['y_m'])
    h=float(rib['beam_total_h_m'])
    if length<=1e-9 or not isfinite(h) or h<=0:
        raise NetworkError('Transformação de nervura: geometria inválida.')
    ux=(b['x_m']-a['x_m'])/length;uy=(b['y_m']-a['y_m'])/length
    tx,ty=-uy,ux
    keys=('N_kN','Vy_kN','Vz_kN','T_kNm','My_kNm','Mz_kNm')
    try: n,vy,vz,t,my,mz=(float(sample[k]) for k in keys)
    except (KeyError,ValueError,TypeError) as exc:
        raise NetworkError('Transformação de nervura: seis esforços locais indisponíveis.') from exc
    if not all(isfinite(v) for v in (n,vy,vz,t,my,mz)):
        raise NetworkError('Transformação de nervura: esforços não finitos.')
    fx=n*ux+vy*tx;fy=n*uy+vy*ty;fz=vz
    mx=t*ux+my*tx;myg=t*uy+my*ty;mzg=mz
    z=-h/2.
    # r=(0,0,z), cross(r,F)=(-z*Fy,z*Fx,0)
    dmx=-z*fy;dmy=z*fx
    return dict(frame='XYZ GLOBAL; normal do corte = eixo local x da nervura',
        axes=dict(nx=ux,ny=uy,tx=tx,ty=ty,zx=0,z_y=0,z_z=1),
        reference='secção adicional centrada em Z=-h_total/2; transporte para Z=0, plano médio ShellMITC4',
        offset_z_m=z,
        local_force_kN=[n,vy,vz],local_moment_kNm=[t,my,mz],
        force_global_kN=[fx,fy,fz],
        moment_at_rib_centroid_global_kNm=[mx,myg,mzg],
        moment_offset_global_kNm=[dmx,dmy,0.],
        moment_at_shell_midplane_global_kNm=[mx+dmx,myg+dmy,mzg],
        projected_Nn_kN=fx*ux+fy*uy,
        projected_Vz_kN=fz,
        projected_M_t_kNm=(mx+dmx)*tx+(myg+dmy)*ty,
        qualification='AUDITORIA GEOMÉTRICA, NÃO SOMAR SEM VERIFICAR CONVENÇÕES SHELLMITC4, NÃO EC2')


def _segment_point_distance(x,y,x1,y1,x2,y2):
    vx=x2-x1;vy=y2-y1
    den=vx*vx+vy*vy
    if den<1e-14:return hypot(x-x1,y-y1)
    t=max(0.,min(1.,((x-x1)*vx+(y-y1)*vy)/den))
    return hypot(x-x1-t*vx,y-y1-t*vy)


def screen_rib_d_regions(rib, sample, *, sources=()):
    """Triagem geométrica de regiões D, não delimitação regulamentar.

    Usa h_total como raio de *alerta*, não como comprimento normativo da
    região D. São consideradas extremidades e acções pontuais/lineares.
    """
    h=float(rib.get('beam_total_h_m') or 0.)
    length=float(rib.get('span_m') or 0.)
    s=float(sample['s_m']);x=float(sample['x_m']);y=float(sample['y_m'])
    if min(h,length)<=0 or not all(isfinite(v) for v in (h,length,s,x,y)) or not 0<=s<=length:
        raise NetworkError('Triagem D: geometria da nervura inválida.')
    length_to_end=min(s,length-s)
    reasons=[]
    if length_to_end<=h+1e-9:
        reasons.append(f'Proximidade à extremidade da nervura: {length_to_end:.3f} m <= h={h:.3f} m')
    sources_near=[]
    for src in sources or ():
        if src.pad!=rib['pad'] or src.shape not in ('point','line'):
            continue
        if src.shape=='point':
            d=hypot(x-src.x1,y-src.y1)
        else:
            d=_segment_point_distance(x,y,src.x1,src.y1,src.x2,src.y2)
        if d<=h+1e-9:
            sources_near.append(src.source)
    if sources_near:
        reasons.append('Acções estruturais próximas: '+', '.join(sorted(set(sources_near))))
    if reasons:status='D_POTENCIAL'
    elif sources is None:status='INDETERMINADO'
    else:status='B_POTENCIAL_NAO_QUALIFICADA'
    return dict(status=status,screen_distance_m=h,nearest_rib_end_m=length_to_end,
                nearby_sources=sorted(set(sources_near)),reasons=reasons,
                normative_note=('Triagem não normativa por h_total; região D real exige geometria do apoio, '
                                'transmissão de cargas, abertura de bielas e validação EC2 §§5.6.4 e 6.5.'))


def rib_node_transfer_diagnostics(segments):
    """Saltos de esforços internos entre segmentos adjacentes no nó Shell.

    As forças de casca distribuídas transferidas à nervura podem produzir
    saltos reais nos diagramas da barra INCREMENTAL. Não os classificar
    automaticamente como erro ou singularidade.
    """
    items=[]
    for left,right in zip(segments,segments[1:]):
        if left['to_node']!=right['from_node']:
            raise NetworkError('Nervura: segmentos sucessivos não partilham nó físico.')
        diff=[left['local_internal_at_end'][i]-right['local_internal_at_start'][i]
              for i in range(6)]
        items.append(dict(node=left['to_node'],s_m=left['s_end_m'],
                          incoming_element=left['element'],outgoing_element=right['element'],
                          jump_local=[float(v) for v in diff],
                          jump_force_norm_kN=sqrt(sum(v*v for v in diff[:3])),
                          jump_moment_norm_kNm=sqrt(sum(v*v for v in diff[3:])),
                          note='Troca com a placa no nó; não prova singularidade nem erro de equilíbrio.'))
    return dict(joints=items,
                max_jump_force_kN=max((x['jump_force_norm_kN'] for x in items),default=0.),
                max_jump_moment_kNm=max((x['jump_moment_norm_kNm'] for x in items),default=0.),
                qualification='Troca incremental de esforços nervura-casca; requer estudo de malha e balanço nodal local')

def recover_rib_kinematics(ops, beam, segments, node_lookup, samples):
    """Cinemática ShellMITC4+nervura na mesma linha física (v1.84).

    Lê os deslocamentos/rotações dos NÓS DA CASCA, partilhados pela nervura
    incremental, e interpola cada estação entre os mesmos dois nós. NÃO
    extrapola uma curvatura, não define secção eficaz nem aprova EC2.
    O offset rígido fornece u_rib=u_shell+theta×r, r=(0,0,-H/2).
    """
    length=hypot(beam.end_x-beam.start_x,beam.end_y-beam.start_y)
    if length<=0:raise NetworkError('Cinemática: nervura de comprimento inválido.')
    ux=(beam.end_x-beam.start_x)/length
    uy=(beam.end_y-beam.start_y)/length
    tx,ty=-uy,ux
    z=-float(beam.h)/2.
    if not isfinite(z):raise NetworkError('Cinemática: excentricidade inválida.')
    nodal={}
    for a,b in segments:
        for tag in (a,b):
            if tag in nodal:continue
            if tag not in node_lookup:raise NetworkError('Cinemática: nó inexistente.')
            data=ops.nodeDisp(tag)
            if data is None or len(data)!=6:
                raise NetworkError(f'Cinemática: nó {tag} sem seis deslocamentos.')
            vals=tuple(float(v) for v in data)
            if not all(isfinite(v) for v in vals):
                raise NetworkError(f'Cinemática: nó {tag} com deslocamento não finito.')
            n=node_lookup[tag]
            si=(n.x-beam.start_x)*ux+(n.y-beam.start_y)*uy
            # Campo no centro da nervura obtido da cinemática da casca.
            at_rib=(vals[0]+vals[4]*z,vals[1]-vals[3]*z,vals[2])
            nodal[tag]=dict(tag=tag,s_m=si,shell_dofs=vals,
                            rib_centroid_translation_m=at_rib)
    stations=[]
    for sample in samples:
        si=float(sample['s_m'])
        interval=None
        for a,b in segments:
            if nodal[a]['s_m']-1e-8<=si<=nodal[b]['s_m']+1e-8:
                interval=(a,b);break
        if interval is None:raise NetworkError('Cinemática: estação fora da nervura.')
        a,b=interval
        ds=nodal[b]['s_m']-nodal[a]['s_m']
        if ds<=1e-9:raise NetworkError('Cinemática: segmento degenerado.')
        alpha=max(0.,min(1.,(si-nodal[a]['s_m'])/ds))
        dofs=tuple((1-alpha)*nodal[a]['shell_dofs'][j]+alpha*nodal[b]['shell_dofs'][j]
                   for j in range(6))
        at_rib=tuple((1-alpha)*nodal[a]['rib_centroid_translation_m'][j]
                     +alpha*nodal[b]['rib_centroid_translation_m'][j] for j in range(3))
        tangent_rot=dofs[3]*tx+dofs[4]*ty
        # Variáveis em unidades explícitas para auditoria de malhas.
        stations.append(dict(station_ratio=float(sample['station_ratio']),s_m=si,
            from_node=a,to_node=b,alpha=alpha,
            shell_disp_xyz_m=list(dofs[:3]),shell_rotation_xyz_rad=list(dofs[3:]),
            rib_centroid_disp_xyz_m=list(at_rib),
            vertical_disp_mm=dofs[2]*1000.,
            tangent_rotation_rad=tangent_rot,
            axial_shell_disp_m=dofs[0]*ux+dofs[1]*uy,
            tangent_shell_disp_m=dofs[0]*tx+dofs[1]*ty,
            segment_slope_vertical=(nodal[b]['shell_dofs'][2]-nodal[a]['shell_dofs'][2])/ds,
            reference='Nó partilhado Shell+riba; interpolação na mesma posição física',
            design_status='TRIAGEM CINEMÁTICA — SEM DEFORMAÇÕES EC2 QUALIFICADAS'))
    return dict(nodes=list(nodal.values()),stations=stations,
        offset_z_m=z,relative_rotation_note='Rotação tangencial e derivada de flecha são GRANDEZAS DIFERENTES em Mindlin/Reissner.',
        status='CINEMÁTICA ELÁSTICA RECUPERADA — NÃO EC2')


def recover_embedded_rib(ops, beam, segments, node_lookup, *, element_tags):
    """Retorna diagrama por segmentos e amostras em posições físicas fixas.

    Não usar as acções nodais como se fossem directamente uma secção de
    betão armado: esta é apenas a parcela de betão ADICIONAL da nervura.
    """
    if len(segments)!=len(element_tags) or not segments:
        raise NetworkError(f'Nervura {beam.name}: segmentos/elementos inconsistentes.')
    length=hypot(beam.end_x-beam.start_x,beam.end_y-beam.start_y)
    if length<=0:raise NetworkError('Nervura de comprimento nulo.')
    ux=(beam.end_x-beam.start_x)/length
    uy=(beam.end_y-beam.start_y)/length
    rows=[]
    for seg_idx,((a,b),element) in enumerate(zip(segments,element_tags)):
        if a not in node_lookup or b not in node_lookup:
            raise NetworkError('Nervura: nó do segmento inexistente na malha.')
        na,nb=node_lookup[a],node_lookup[b]
        s0=(na.x-beam.start_x)*ux+(na.y-beam.start_y)*uy
        s1=(nb.x-beam.start_x)*ux+(nb.y-beam.start_y)*uy
        if not 0<=s0<s1+1e-8<=length+1e-7 or s1-s0<.01:
            raise NetworkError(f'Nervura {beam.name}: progressão física dos segmentos inválida.')
        raw=ops.eleResponse(element,'localForce')
        if raw is None or len(raw)!=12:
            raise NetworkError(f'Nervura {beam.name}: elemento {element} sem 12 esforços locais.')
        try: force=tuple(float(x) for x in raw)
        except (TypeError,ValueError) as exc:
            raise NetworkError(f'Nervura {beam.name}: esforço não numérico.') from exc
        if any(not isfinite(x) for x in force):
            raise NetworkError(f'Nervura {beam.name}: esforço não finito.')
        left=tuple(-v for v in force[:6])
        right=force[6:]
        rows.append(dict(segment=seg_idx+1,element=element,from_node=a,to_node=b,
                         s_start_m=s0,s_end_m=s1,
                         x_start_m=na.x,y_start_m=na.y,x_end_m=nb.x,y_end_m=nb.y,
                         local_internal_at_start=left,local_internal_at_end=right,
                         local_nodal_end_A=force[:6],local_nodal_end_B=force[6:]))
    if abs(rows[0]['s_start_m'])>1e-7 or abs(rows[-1]['s_end_m']-length)>1e-7:
        raise NetworkError(f'Nervura {beam.name}: extremos sem continuidade.')
    if any(abs(p['s_end_m']-q['s_start_m'])>1e-7 for p,q in zip(rows,rows[1:])):
        raise NetworkError(f'Nervura {beam.name}: falha de continuidade longitudinal.')
    samples=[]
    for ratio in _STATIONS:
        distance=length*ratio
        chosen=next((row for row in rows if distance<=row['s_end_m']+1e-8),None)
        if chosen is None:raise NetworkError('Amostra fora dos segmentos recuperados.')
        alpha=max(0.,min(1.,(distance-chosen['s_start_m'])/
                                (chosen['s_end_m']-chosen['s_start_m'])))
        values=tuple((1-alpha)*u+alpha*v for u,v in
                     zip(chosen['local_internal_at_start'],chosen['local_internal_at_end']))
        samples.append(dict(station_ratio=ratio,s_m=distance,
                            x_m=beam.start_x+ux*distance,y_m=beam.start_y+uy*distance,
                            segment_element=chosen['element'],
                            **{name+('_kNm' if i>=3 else '_kN'):values[i]
                               for i,name in enumerate(_NAMES)}))
    envelopes={}
    for i,name in enumerate(_NAMES):
        vals=[(row[side][i],row[pos],row['element']) for row in rows
              for side,pos in (('local_internal_at_start','s_start_m'),
                               ('local_internal_at_end','s_end_m'))]
        peak=max(vals,key=lambda t:abs(t[0]))
        unit=_UNITS[i]
        envelopes[name]=dict(min=min(v for v,_,_ in vals),max=max(v for v,_,_ in vals),
                             peak_abs=abs(peak[0]),peak_signed=peak[0],
                             s_m=peak[1],element=peak[2],unit=unit)
    kinematics=recover_rib_kinematics(ops,beam,segments,node_lookup,samples)
    for sample,kin in zip(samples,kinematics['stations']):
        sample['kinematics']=kin
    return dict(name=beam.name,pad=beam.start,span_m=length,beam_b_m=beam.b,
                slab_h_m=None,beam_total_h_m=beam.h,
                status='RECUPERADO — APENAS BETÃO INCREMENTAL, NÃO EC2',
                local_axes='OpenSees elasticBeamColumn local x ao longo da nervura; eixos transversais por geomTransf',
                end_force_rule='esquerda = -localForce[0:6]; direita = +localForce[6:12]',
                numerical_method='segmentos elásticos sem carga distribuída; interpolação física intrassegmento',
                segments=rows,samples=samples,envelopes=envelopes,
                node_transfer=rib_node_transfer_diagnostics(rows),
                kinematics=kinematics,
                ec2_design_status='NÃO QUALIFICADO: secção composta/offset, regiões D e ancoragens pendentes')


def rib_plate_cut_pairs(rib, elements, *, sources=None):
    """Cortes coincidentes: inventário SEPARADO da placa integral e nervura.

    Nunca publica uma soma silenciosa de M/V/N com sinais ou referências
    de excentricidade potencialmente incompatíveis.
    """
    from .network_plate_sections import integrate_plate_cut
    name=rib['name']; length=rib['span_m']
    if not rib['samples'] or length<=0:raise NetworkError('Nervura sem estações recuperadas.')
    dx=rib['samples'][-1]['x_m']-rib['samples'][0]['x_m']
    dy=rib['samples'][-1]['y_m']-rib['samples'][0]['y_m']
    mag=hypot(dx,dy)
    if mag<=1e-9:raise NetworkError('Nervura: eixo de amostragem inválido.')
    nx,ny=dx/mag,dy/mag
    from .network_composite_reference import audit_rib_elastic_geometry
    elastic_reference=audit_rib_elastic_geometry(rib)
    pairs=[]
    for sample in rib['samples']:
        ratio=sample['station_ratio']
        section=integrate_plate_cut(elements,rib['pad'],
            section_id=f'nervura:{name}:{round(100*ratio):02d}pct',
            x=sample['x_m'],y=sample['y_m'],nx=nx,ny=ny,
            source='nervura',offset_m=0.)
        # v1.82: cortes PARA A MESMA ESTAÇÃO em larguras físicas fixas, não
        # escolhidas pelo valor máximo do próprio MEF (evita enviesamento).
        # b e 2b são faixas de SENSIBILIDADE; NÃO b_eff normativa EC2.
        b=float(rib.get('beam_b_m') or 0.)
        if not isfinite(b) or b<=0.:
            raise NetworkError(f'Nervura {name}: largura b não cadastrada.')
        strips={}
        for ratio_width in (1.,2.):
            label=f'{ratio_width:g}b'
            strips[label]=integrate_plate_cut(elements,rib['pad'],
                section_id=f'{section["id"]}:faixa_{label}',
                x=sample['x_m'],y=sample['y_m'],nx=nx,ny=ny,
                source='nervura',offset_m=0.,strip_width_m=b*ratio_width)
        physical=transform_rib_local_to_plate_midplane(rib,sample)
        d_zone=screen_rib_d_regions(rib,sample,sources=sources)
        pairs.append(dict(id=section['id'],status=section['status'],
            pad=rib['pad'],name=name,station_ratio=ratio,
            plate_cut=section,plate_strip_cuts=strips,rib_local_sample=sample,
            elastic_geometry_reference=elastic_reference,
            rib_global_at_shell_midplane=physical,d_region_screen=d_zone,
            combined_N_kN=None,combined_M_kNm=None,combined_V_kN=None,
            reason=('PARCELAS SEPARADAS: cortes da placa por largura total e faixas de '
                    '1b/2b; nervura incremental transformada em XYZ. As faixas são '
                    'apenas sensibilidade de integração e NÃO larguras efectivas EC2. '
                    'Não compor sem benchmark independente de sinal, compatibilidade '
                    'de deformações e estudo de malha; regiões D e ancoragens pendentes.')))
    return pairs
