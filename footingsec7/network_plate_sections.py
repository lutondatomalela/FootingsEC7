"""Triagem auditável de esforços em placas ShellMITC4 de redes de fundações.

A saída ``stresses`` do OpenSeesPy para ElasticMembranePlateSection tem
4 pontos de Gauss × [Nxx,Nyy,Nxy,Mxx,Myy,Mxy,Qx,Qy]. As grandezas são
resultantes de secção (kN/m e kNm/m), NÃO tensões de betão (MPa).

Os cortes são integrais de grandezas médias por elemento (um método de
recuperação aproximado e dependente da malha). Não se extrapolam valores de
Gauss para um nó nem se identificam picos junto a singularidades como forças
de dimensionamento. A análise EC2/EC7 requer estudo de convergência e
verificações independentes, incluindo regiões D.
"""
from __future__ import annotations
from math import hypot, isfinite, sqrt
import numpy as np
from .foundation_network import NetworkError

_RESULTANTS=('Nxx','Nyy','Nxy','Mxx','Myy','Mxy','Qx','Qy')


def recover_shell_elements(ops, pads, nodes, quads, *, exclude_pads=(), only_pads=None):
    """Lê 4x8 resultantes por ShellMITC4, conservando média e extremos de Gauss.

    A base no centro isoparamétrico segue ShellMITC4::computeBasis.
    Elementos planos Q4, com média de Gauss ponderada pelo Jacobiano.
    Campos em malhas não ortogonais continuam a ser diagnósticos.
    """
    lookup={n.tag:n for n in nodes}
    output=[]
    for idx,(pad_index,*tags) in enumerate(quads):
        if pad_index in exclude_pads or (only_pads is not None and pad_index not in only_pads):continue
        if len(tags)!=4:raise NetworkError("Recuperação ShellMITC4: topologia distinta requer adaptador explícito.")
        a,b,c,d=tags
        tag=400000+idx
        # OpenSees Linear pode conservar tensões se a força interna não foi
        # pedida; forçar actualização do estado antes de ler os pontos Gauss.
        force=ops.eleResponse(tag,'forces')
        if force is None or len(force)!=24 or any(not isfinite(float(v)) for v in force):
            raise NetworkError(f'ShellMITC4 {tag}: força interna inválida/não actualizada.')
        response=ops.eleResponse(tag,'stresses')
        if response is None or len(response)!=32:
            raise NetworkError(f'ShellMITC4 {tag}: esperado 4 pontos de Gauss × 8 esforços; '
                               'não aproximar uma resposta inexistente.')
        try: gp=[tuple(float(v) for v in response[j:j+8]) for j in (0,8,16,24)]
        except (ValueError,TypeError) as exc:
            raise NetworkError(f'ShellMITC4 {tag}: esforços inválidos.') from exc
        if any(not isfinite(v) for row in gp for v in row):
            raise NetworkError(f'ShellMITC4 {tag}: esforço não finito.')
        corners=tuple((lookup[t].x,lookup[t].y) for t in (a,b,c,d))
        # OpenSees ShellMITC4 uses mid-side directions, then Gram-Schmidt.
        # For planar CCW XY quads the second direction is the +90° rotation.
        xy=np.asarray(corners,dtype=float)
        v1=(xy[1]+xy[2]-xy[0]-xy[3])/2
        v2=(xy[2]+xy[3]-xy[0]-xy[1])/2
        size=float(np.linalg.norm(v1))
        if size<=1e-10:raise NetworkError(f'ShellMITC4 {tag}: elemento degenerado.')
        ux,uy=v1/size;vx,vy=-uy,ux
        if np.dot(v2,[vx,vy])<=1e-10:raise NetworkError(f'ShellMITC4 {tag}: orientação XY inválida.')
        def tensor(ax,ay,axy):
            return (ax*ux*ux+ay*vx*vx+2*axy*ux*vx,
                    ax*uy*uy+ay*vy*vy+2*axy*uy*vy,
                    ax*ux*uy+ay*vx*vy+axy*(ux*vy+vx*uy))
        global_gp=np.asarray([(*tensor(*v[:3]),*tensor(*v[3:6]),v[6]*ux+v[7]*vx,v[6]*uy+v[7]*vy) for v in gp])
        from .network_adaptive_mesh import shape
        lo,hi=.5-.5/sqrt(3),.5+.5/sqrt(3)
        w=np.asarray([np.linalg.det(xy.T@shape(u,v)[1])/4 for u,v in ((lo,lo),(hi,lo),(hi,hi),(lo,hi))])
        if not np.isfinite(w).all() or np.any(w<=1e-10):raise NetworkError(f'ShellMITC4 {tag}: Jacobiano inválido.')
        mean=np.average(global_gp,axis=0,weights=w)
        N,M,Q=mean[:3],mean[3:6],mean[6:]
        # Signed area of the four quadrilateral vertices; element in XY plane.
        area=.5*abs(sum(corners[i][0]*corners[(i+1)%4][1]
                          -corners[(i+1)%4][0]*corners[i][1] for i in range(4)))
        if area<=1e-10 or abs(sum(w)-area)>max(1e-9,area*1e-8):raise NetworkError(f'ShellMITC4 {tag}: área nula.')
        output.append(dict(element=tag,pad=pads[pad_index].name,area_m2=area,
            center_x_m=sum(x for x,_ in corners)/4.,center_y_m=sum(y for _,y in corners)/4.,
            corners=corners,node_tags=[a,b,c,d],global_nodal_forces=np.asarray(force,dtype=float).reshape(4,6).tolist(),local_gauss=gp,global_gauss=global_gp.tolist(),gauss_area_weights_m2=w.tolist(),local_basis_X=[float(ux),float(uy)],
            Nxx_kN_m=N[0],Nyy_kN_m=N[1],Nxy_kN_m=N[2],
            Mxx_kNm_m=M[0],Myy_kNm_m=M[1],Mxy_kNm_m=M[2],
            Vx_kN_m=Q[0],Vy_kN_m=Q[1],
            gauss_peak_abs_M_kNm_m=max(abs(v) for g in gp for v in g[3:6]),
            gauss_peak_abs_V_kN_m=max(abs(v) for g in gp for v in g[6:8]),
            recovery='4 pontos de Gauss ponderados pelo Jacobiano; base ShellMITC4 no centro; resultantes XY global; sem aprovação EC2'))
    if len(output)!=sum(q[0] not in exclude_pads and (only_pads is None or q[0] in only_pads) for q in quads):
        raise NetworkError('Recuperação ShellMITC4 incompleta.')
    return output


def _cut_quad_interval(corners, center, nx, ny):
    """Intervalo transversal exacto de intersecção de recta/quadrilátero.

    A abcissa transversal é medida a partir de ``center`` segundo
    ``t=(-ny,nx)``. O deslocamento de 1e-7 m na normal apenas atribui a
    secção aos elementos de um dos lados ao coincidir com uma linha da malha.
    NÃO desloca a faixa transversal nem alarga o contorno do betão.
    """
    cx=center[0]+nx*1e-7; cy=center[1]+ny*1e-7
    d=[(x-cx)*nx+(y-cy)*ny for x,y in corners]
    tx,ty=-ny,nx
    positions=[]
    for i in range(len(corners)):
        j=(i+1)%len(corners)
        di,dj=d[i],d[j]
        if di*dj<0. or abs(di)<1e-12 or abs(dj)<1e-12:
            if abs(di-dj)<1e-13:continue
            u=di/(di-dj)
            if -1e-12<=u<=1+1e-12:
                x=corners[i][0]+u*(corners[j][0]-corners[i][0])
                y=corners[i][1]+u*(corners[j][1]-corners[i][1])
                position=(x-center[0])*tx+(y-center[1])*ty
                if all(abs(position-old)>1e-9 for old in positions):
                    positions.append(position)
    return (min(positions),max(positions)) if len(positions)>=2 else None


def _cut_quad_length(corners, center, nx, ny):
    interval=_cut_quad_interval(corners,center,nx,ny)
    return interval[1]-interval[0] if interval else 0.


def integrate_plate_cut(elements, pad, *, section_id, x, y, nx, ny, source, offset_m,
                        strip_width_m=None):
    """Integra resultantes médias Gauss num corte de largura controlada.

    ``strip_width_m=None`` preserva o corte COMPLETO histórico. Um valor
    positivo restringe a integração à faixa [-b/2,+b/2] *ao longo da
    tangente ao corte*, centrada em (x,y), intersectada com as áreas REAIS
    de cada Shell. Não calcula larguras efectivas EC2 nem aprova regiões D.

    Abordagem de médias por elemento: um refinamento pode redistribuir
    resultantes dentro da faixa. Comparar a MESMA faixa entre malhas.
    """
    mag=hypot(nx,ny)
    if mag<=1e-10 or not all(isfinite(v) for v in (x,y,nx,ny,offset_m)):
        raise NetworkError(f'{section_id}: geometria de secção inválida.')
    if strip_width_m is not None:
        try:strip_width_m=float(strip_width_m)
        except (ValueError,TypeError) as exc:
            raise NetworkError(f'{section_id}: largura da faixa inválida.') from exc
        if not isfinite(strip_width_m) or strip_width_m<=0:
            raise NetworkError(f'{section_id}: largura da faixa inválida.')
    nx,ny=nx/mag,ny/mag
    length=Mnn=Mnt=Vn=Nnn=0.
    count=0;peakM=peakV=0.;ranges=[]
    for e in elements:
        if e['pad']!=pad:continue
        interval=_cut_quad_interval(e['corners'],(x,y),nx,ny)
        if interval is None:continue
        low,high=interval
        if strip_width_m is not None:
            low=max(low,-strip_width_m/2.)
            high=min(high,strip_width_m/2.)
        dl=max(0.,high-low)
        if dl<=1e-9:continue
        ranges.append((low,high))
        count+=1;length+=dl
        mxx,myy,mxy=e['Mxx_kNm_m'],e['Myy_kNm_m'],e['Mxy_kNm_m']
        nxx,nyy,nxy=e['Nxx_kN_m'],e['Nyy_kN_m'],e['Nxy_kN_m']
        mn=mxx*nx*nx+myy*ny*ny+2*mxy*nx*ny
        mt=(myy-mxx)*nx*ny+mxy*(nx*nx-ny*ny)
        q=e['Vx_kN_m']*nx+e['Vy_kN_m']*ny
        nm=nxx*nx*nx+nyy*ny*ny+2*nxy*nx*ny
        Mnn+=mn*dl;Mnt+=mt*dl;Vn+=q*dl;Nnn+=nm*dl
        peakM=max(peakM,e['gauss_peak_abs_M_kNm_m'])
        peakV=max(peakV,e['gauss_peak_abs_V_kN_m'])
    # Intervalos podem coincidir em interfaces de malha. A soma de comprimentos
    # não deve ultrapassar a união física dos troços; caso contrário BLOQUEAR.
    merged=[]
    for lo,hi in sorted(ranges):
        if not merged or lo>merged[-1][1]+1e-7:merged.append([lo,hi])
        else:merged[-1][1]=max(hi,merged[-1][1])
    union_length=sum(hi-lo for lo,hi in merged)
    if abs(length-union_length)>max(1e-6,1e-5*max(length,1.)):
        raise NetworkError(f'{section_id}: o corte duplica comprimentos de elementos Shell.')
    coverage=(length/strip_width_m if strip_width_m is not None else None)
    if coverage is not None and coverage>1.+1e-6:
        raise NetworkError(f'{section_id}: a faixa recuperada excede a largura pedida.')
    result=dict(id=section_id,pad=pad,source=source,center_x_m=x,center_y_m=y,
                normal_x=nx,normal_y=ny,offset_m=offset_m,
                strip_width_requested_m=strip_width_m,
                strip_coverage_fraction=coverage,
                strip_coverage_status=('FORA_DA_BASE' if not count else
                    'TRUNCADA_PELA_BASE' if coverage is not None and coverage<1.-1e-5 else
                    'FAIXA_GEOMETRICAMENTE_COMPLETA' if coverage is not None else 'CORTE_TOTAL'),
                width_intersected_m=length,intersected_elements=count,
                status='TRIAGEM' if count else 'NÃO AVALIÁVEL',
                ec2_design_eligibility=('NÃO QUALIFICADO — possível região D junto a carga/ligação'
                    if source in ('viga','parede','nervura') else 'NÃO QUALIFICADO — secção sem classificação de região'),
                d_region_screen=('POTENCIAL: proximidade à extremidade de viga ou parede; confirmar domínio físico'
                    if source in ('viga','parede','nervura') else 'INDETERMINADO: requer classificação geométrica'),
                normative_refs=['NP EN 1992-1-1:2010 §5.6.4',
                                'NP EN 1992-1-1:2010 §6.5',
                                'NP EN 1992-1-1:2010 §8.4'],
                Mnn_kNm=Mnn if count else None,Mnt_kNm=Mnt if count else None,
                Vn_kN=Vn if count else None,Nnn_kN=Nnn if count else None,
                peak_gauss_M_kNm_m=peakM if count else None,
                peak_gauss_V_kN_m=peakV if count else None,
                note=('Integração da média Gauss apenas no comprimento realmente intersectado da casca. '
                      'Faixa escolhida não é largura efectiva EC2; comparar malhas e sinais. '
                      'Não usar como dimensionamento de secção composta ou região D.'))
    return result


def plate_cuts_for_network(pads,beams,sources,elements,*,include_wall_cuts=True):
    """Secções físicas para vigas e ambos os lados de troços lineares.

    O afastamento é uma espessura h, assumida como distância de AMOSTRAGEM,
    NUNCA como altura útil d do EC2 (que exige armadura/cobrimento).
    """
    lookup={p.name:p for p in pads};cuts=[];unavailable=[]
    specs=[]
    for i,b in enumerate(beams):
        ax,ay=(b.start_x,b.start_y) if b.start_node else (lookup[b.start].x,lookup[b.start].y)
        bx,by=(b.end_x,b.end_y) if b.end_node else (lookup[b.end].x,lookup[b.end].y)
        ux,uy=(bx-ax)/hypot(bx-ax,by-ay),(by-ay)/hypot(bx-ax,by-ay)
        for pad_name,node,x,y,nx,ny in ((b.start,b.start_node,ax,ay,-ux,-uy),
                                         (b.end,b.end_node,bx,by,ux,uy)):
            p=lookup[pad_name];offset=p.h
            ident=f'viga:{b.name or (str(i+1))}:{pad_name}:{node or "centro"}'
            specs.append((ident,pad_name,'viga',x+nx*offset,y+ny*offset,nx,ny,offset))
    if include_wall_cuts and sources is not None:
        visited=set()
        for src in sources:
            if src.shape!='line':continue
            key=(src.pad,src.source,src.x1,src.y1,src.x2,src.y2)
            if key in visited:continue
            visited.add(key)
            span=hypot(src.x2-src.x1,src.y2-src.y1)
            if span<=1e-10:raise NetworkError(f'{src.source}: troço degenerado.')
            p=lookup[src.pad];cx=(src.x1+src.x2)*.5;cy=(src.y1+src.y2)*.5
            nx,ny=-(src.y2-src.y1)/span,(src.x2-src.x1)/span
            for sign in (-1,1):
                ident=f'parede:{src.pad}:{src.source}:{sign:+d}'
                x=cx+sign*p.h*nx;y=cy+sign*p.h*ny
                specs.append((ident,src.pad,'parede',x,y,sign*nx,sign*ny,p.h))
    # Keep every requested section; index by pad so larger models do not
    # repeatedly traverse unrelated shell elements. Excluded adaptive pads
    # still produce explicit NÃO AVALIÁVEL rows, never fictitious zero actions.
    by_pad={}
    for e in elements:by_pad.setdefault(e['pad'],[]).append(e)
    for ident,pad,source,x,y,nx,ny,offset in specs:
        result=integrate_plate_cut(by_pad.get(pad,()),pad,section_id=ident,
            x=x,y=y,nx=nx,ny=ny,source=source,offset_m=offset)
        cuts.append(result)
        if result['status']!='TRIAGEM':unavailable.append(ident)
    return cuts,unavailable
