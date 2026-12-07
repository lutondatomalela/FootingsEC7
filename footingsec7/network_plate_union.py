"""União EXPRESSA de placas coplanares (oblíquas experimentais desde v2.0.9).

O grupo passa a ser UM NetworkPad e UMA malha física: sem contagem dupla de
ShellMITC4, Winkler e peso próprio de placa. A distribuição original de ações
é obrigatoriamente preservada e auditada ANTES da mudança de referencial.

Limites: sem juntas de construção, espessuras variáveis, aberturas, fontes
de área arbitrárias ou materiais incompatíveis. Vigas internas somente com
seleção expressa de faixa ou nervura incremental (v1.79) e eixos ortogonais.
NÃO é verificação EC2/GEO nem modelação de secções fissuradas.
"""
from __future__ import annotations
from collections import defaultdict
from dataclasses import replace
from math import isclose, isfinite, hypot
from .foundation_network import NetworkError, NetworkPad, NetworkBeam, NetworkLoad
from .network_footprint import footprint_vertices, in_footprint, footprint_area, segment_in_footprint
from .network_interfaces import actual_overlap_area


def _polygon_from_cells(pads):
    """Obter contorno exterior de células ortogonais, cancelando lados interiores.

    Usa a geometria física original (não as caixas envolventes quando há recortes).
    Rejeita furos, ilhas, contactos num só ponto e singularidades topológicas.
    """
    from .network_interfaces import boundary
    from .network_polygon_mesh import is_oblique,geometry_library
    if any(abs(p.angle_deg)>1e-9 or is_oblique(p.footprint_local) for p in pads):
        Polygon,_,_,unary_union=geometry_library()
        geom=unary_union([Polygon(boundary(p)) for p in pads])
        if geom.geom_type!='Polygon' or not geom.is_valid or geom.interiors:
            raise NetworkError('União com rotação: furos ou áreas desconexas não suportados.')
        from shapely.geometry.polygon import orient
        geom=orient(geom,sign=1.)
        border=list(geom.exterior.coords)[:-1]
        if len(border)>32:raise NetworkError('União com rotação: contorno excede 32 vértices.')
        return border,geom.area
    bounds=[boundary(p) for p in pads]
    xs=sorted(set(round(x,9) for poly in bounds for x,y in poly))
    ys=sorted(set(round(y,9) for poly in bounds for x,y in poly))
    if len(xs)<2 or len(ys)<2:raise NetworkError('União: limites insuficientes.')
    directed=set();area=0.;active=0
    for x0,x1 in zip(xs,xs[1:]):
        for y0,y1 in zip(ys,ys[1:]):
            xm,ym=(x0+x1)/2,(y0+y1)/2
            covered=False
            for p,poly in zip(pads,bounds):
                if in_footprint(poly,xm,ym,include_edge=False):covered=True;break
            if not covered:continue
            a=(x1-x0)*(y1-y0)
            if a<=1e-10:raise NetworkError('União: célula degenerada.')
            area+=a;active+=1
            q=((x0,y0),(x1,y0),(x1,y1),(x0,y1))
            for u,v in zip(q,q[1:]+q[:1]):
                if (v,u) in directed:directed.remove((v,u))
                else:directed.add((u,v))
    if not directed or not active:raise NetworkError('União: área física inexistente.')
    successors=defaultdict(list)
    for a,b in directed:successors[a].append(b)
    if any(len(v)!=1 for v in successors.values()):
        raise NetworkError('União: junção em T/canto ou topologia não-manifold; requer outra discretização.')
    loops=[]
    while directed:
        start=next(iter(directed))[0];cur=start;path=[]
        while True:
            path.append(cur)
            if cur not in successors or len(successors[cur])!=1:
                raise NetworkError('União: contorno aberto.')
            nex=successors[cur][0]
            if (cur,nex) not in directed:raise NetworkError('União: bordo duplicado.')
            directed.remove((cur,nex));cur=nex
            if cur==start:break
            if len(path)>len(xs)*len(ys)*4:
                raise NetworkError('União: contorno inválido.')
        loops.append(path)
    if len(loops)!=1:raise NetworkError('União: furos ou áreas desconexas não suportados.')
    polygon=loops[0]
    # Apagar pontos colineares (a malha retém as divisões interiores da união).
    compact=[]
    for i,p in enumerate(polygon):
        a=polygon[i-1];b=polygon[(i+1)%len(polygon)]
        if ((abs(a[0]-p[0])<1e-8 and abs(p[0]-b[0])<1e-8)
            or (abs(a[1]-p[1])<1e-8 and abs(p[1]-b[1])<1e-8)):
            continue
        compact.append(p)
    if len(compact)>32:raise NetworkError('União: contorno excede 32 vértices.')
    signed=sum(x*y1-x1*y for (x,y),(x1,y1) in zip(compact,compact[1:]+compact[:1]))/2
    if abs(signed-area)>max(1e-6,area*1e-8):
        raise NetworkError('União: erro de conservação de área, contorno invertido ou furo.')
    return compact,area


def merge_physical_pads(pads,beams,loads,sources,groups,*,self_weight_factor=0.,continuity_pairs=(),embedded_beam_names=()):
    """Transformar grupos monolíticos em fundações físicas únicas.

    Retorna (pads,beams,loads,sources,audit). Os resultados GEO por membros
    originais NÃO são produzidos: a placa unida é uma única entidade mecânica.
    """
    from .network_polygon_mesh import is_oblique
    groups=[tuple(str(a).strip() for a in g) for g in groups]
    if not groups:return list(pads),list(beams),list(loads),sources,[]
    if sources is None:
        raise NetworkError('União: obrigatório o modo physical; não reduzir acções a resultantes centrais.')
    if abs(self_weight_factor)>1e-12:
        raise NetworkError('União: aplicar pesos próprios somente por cargas de área auditadas (self_weight_factor=0).')
    if continuity_pairs:
        raise NetworkError('União: eliminar/rever interfaces equalDOF e recalcular a topologia unificada.')
    selected=list(embedded_beam_names)
    if len(set(selected))!=len(selected) or any(not isinstance(v,str) or not v.strip() for v in selected):
        raise NetworkError('Nervuras internas: nomes únicos, não vazios.')
    known=[b.name for b in beams if b.name in selected]
    if len(known)!=len(selected) or len(set(known))!=len(known):
        raise NetworkError('Nervuras internas: nome inexistente ou repetido no cadastro de vigas.')
    mapping={p.name:p for p in pads}
    owners={};fused={};audits=[]
    for group in groups:
        if len(group)<2 or len(set(group))!=len(group):raise NetworkError('União: indicar pelo menos duas fundações distintas.')
        if any(name not in mapping or name in owners for name in group):
            raise NetworkError('União: fundações desconhecidas ou presentes em vários grupos.')
        p=[mapping[n] for n in group]
        for a in p[1:]:
            if any(not isclose(getattr(a,prop),getattr(p[0],prop),rel_tol=1e-9,abs_tol=1e-8)
                   for prop in ('h','Ecm_MPa','nu','ks_kN_m3','gamma_kN_m3')):
                raise NetworkError('União: h, Ecm, nu, ks e peso volúmico devem ser compatíveis; '
                                   'não criar transições fictícias.')
        if not any(actual_overlap_area(a,b)>1e-8 for i,a in enumerate(p) for b in p[i+1:]):
            raise NetworkError('União: sem intersecção positiva; usar continuidade por bordos para bases adjacentes.')
        border,area=_polygon_from_cells(p)
        xmin=min(x for x,y in border);xmax=max(x for x,y in border)
        ymin=min(y for x,y in border);ymax=max(y for x,y in border)
        cx,cy=(xmin+xmax)/2,(ymin+ymax)/2
        name='UNIAO__'+'__'.join(group)
        if name in mapping:raise NetworkError('União: nome físico em conflito com cadastro.')
        q=NetworkPad(name,cx,cy,xmax-xmin,ymax-ymin,p[0].ks_kN_m3,p[0].h,
                     gamma_kN_m3=p[0].gamma_kN_m3,Ecm_MPa=p[0].Ecm_MPa,nu=p[0].nu,
                     footprint_local=tuple((x-cx,y-cy) for x,y in border))
        footprint_vertices(q.footprint_local,q.B,q.L)
        # A discretização actual requer um nó de centro geométrico dentro da área.
        if not in_footprint(border,cx,cy) and not is_oblique(border):
            raise NetworkError('União: centro da caixa fora da placa real; requer ponto de referência generalizado.')
        for n in group:owners[n]=name
        fused[name]=q
        audits.append(dict(name=name,members=list(group),area_sum_m2=sum(footprint_area(a) for a in p),
                           area_union_m2=area,area_overlap_removed_m2=sum(footprint_area(a) for a in p)-area,
                           polygon_global=border,model='uma placa, um conjunto de molas'))
    # Impedir que o nome da nova fundação colida com uma entidade não fundida.
    new_pads=[p for p in pads if p.name not in owners]+list(fused.values())
    new_beams=[];rib_audit=[];consumed=set()
    for b in beams:
        a=owners.get(b.start,b.start);z=owners.get(b.end,b.end)
        if a==z:
            if a in fused and is_oblique(fused[a].footprint_local):raise NetworkError('Nervuras internas em união oblíqua não qualificadas.')
            if b.name not in selected:
                raise NetworkError(f'União: viga {b.name or b.start+"-"+b.end} interna à placa fundida; '
                                   'seleccione expressamente a faixa/nervura e confirme a geometria.')
            if not a in fused:
                raise NetworkError('Nervura interna: ambas as pontas devem pertencer à mesma placa fundida.')
            slab=fused[a];pa=mapping[b.start];pz=mapping[b.end]
            x0,y0=((b.start_x,b.start_y) if b.start_node else (pa.x,pa.y))
            x1,y1=((b.end_x,b.end_y) if b.end_node else (pz.x,pz.y))
            if any(abs(v)>1e8 or not isfinite(v) for v in (x0,y0,x1,y1)):
                raise NetworkError('Nervura: coordenadas inválidas.')
            if min(abs(x1-x0),abs(y1-y0))>1e-8:
                raise NetworkError(f'Nervura {b.name}: só são qualificadas nervuras alinhadas X ou Y; sem diagonais.')
            length=hypot(x1-x0,y1-y0)
            if length<.2:
                raise NetworkError(f'Nervura {b.name}: comprimento insuficiente.')
            poly_global=tuple((x+slab.x,y+slab.y) for x,y in slab.footprint_local)
            if not segment_in_footprint(poly_global,(x0,y0),(x1,y1)):
                raise NetworkError(f'Nervura {b.name}: eixo atravessa uma região fora da placa real.')
            # Verificar a FAIXA COMPLETA, não só o eixo: fora do perímetro
            # físico não existe a placa à qual ligar a nervura elástica.
            ux,uy=(x1-x0)/length,(y1-y0)/length
            ox,oy=-uy*b.b/2,ux*b.b/2
            if not (segment_in_footprint(poly_global,(x0+ox,y0+oy),(x1+ox,y1+oy)) and
                    segment_in_footprint(poly_global,(x0-ox,y0-oy),(x1-ox,y1-oy))):
                raise NetworkError(f'Nervura {b.name}: largura ultrapassa o contorno físico da placa; '
                                   'é necessária malha com bordo livre qualificado.')
            if b.h<slab.h-1e-8:
                raise NetworkError(f'Nervura {b.name}: h={b.h:.3f} m inferior à placa {slab.h:.3f} m; '
                                   'não subtrair espessura sem modelo de recorte.')
            if (not isclose(b.Ecm_MPa,slab.Ecm_MPa,rel_tol=1e-8) or
                not isclose(b.nu,slab.nu,rel_tol=1e-8) or
                not isclose(b.gamma_kN_m3,slab.gamma_kN_m3,rel_tol=1e-8)):
                raise NetworkError(f'Nervura {b.name}: betão, ν e γ incompatíveis com a placa.')
            # Offset é inferior (nervura abaixo da face inferior da placa).
            # A zona superior, já ShellMITC4, NÃO entra na secção da nervura.
            new_beams.append(replace(b,start=a,end=a,internal_rib=True,
                start_node=b.start_node or 'CENTRO:'+b.start,
                end_node=b.end_node or 'CENTRO:'+b.end,
                start_x=x0,start_y=y0,end_x=x1,end_y=y1))
            rib_audit.append(dict(name=b.name,physical_pad=a,mode=('nervura inferior incremental' if b.h>slab.h+1e-8 else 'faixa existente na placa'),
                slab_h_m=slab.h,beam_total_h_m=b.h,extra_h_m=max(0.,b.h-slab.h),
                beam_width_m=b.b,length_m=length,extra_concrete_volume_m3=b.b*max(0.,b.h-slab.h)*length,
                weight_source='PESO_PROPRIO_VIGA (incremental nas pontas, aproximado)',
                ec2_design_eligibility='PENDENTE'))
            consumed.add(b.name)
            continue
        if a==b.start and z==b.end:
            new_beams.append(b);continue
        pa=mapping[b.start];pz=mapping[b.end]
        ax,ay=((b.start_x,b.start_y) if b.start_node else (pa.x,pa.y))
        zx,zy=((b.end_x,b.end_y) if b.end_node else (pz.x,pz.y))
        new_beams.append(replace(b,start=a,end=z,
            start_node=b.start_node or 'CENTRO:'+b.start,
            end_node=b.end_node or 'CENTRO:'+b.end,
            start_x=ax,start_y=ay,end_x=zx,end_y=zy))
    if consumed!=set(selected):
        raise NetworkError('Nervuras seleccionadas não correspondem a vigas internas a uma união.')
    for record in audits:
        record['embedded_beams']=[v for v in rib_audit if v['physical_pad']==record['name']]
    # Auditar os carregamentos ORIGINAIS: a mudança de referencial não pode
    # esconder incoerências entre a soma dos troços/nós e os resultantes.
    from .network_opensees3d import _verify_spatial_resultants, NetworkSpatialAction
    originals={(a.pad,a.case,a.kind):a for a in loads}
    if len(originals)!=len(loads):raise NetworkError('União: casos originais duplicados.')
    by_case=defaultdict(list)
    for s in sources:by_case[s.case,s.kind].append(s)
    for key,srcs in by_case.items():
        bypad={p.name:[0.]*6 for p in pads}
        for p in pads:
            a=originals.get((p.name,*key))
            if a is None:raise NetworkError(f'União: caso concomitante {key} incompleto para {p.name}.')
            bypad[p.name]=[a.N_kN,a.Mx_kNm,a.My_kNm,a.Hx_kN,a.Hy_kN,a.Mz_kNm]
        _verify_spatial_resultants(pads,srcs,bypad)
    if set(by_case)!={(a.case,a.kind) for a in loads}:
        raise NetworkError('União: combinações sem distribuição espacial correspondente.')
    transformed=[]
    for key,srcs in by_case.items():
        weight_sources=defaultdict(list)
        for s in srcs:
            owner=owners.get(s.pad,s.pad)
            if owner in fused and s.shape=='area':
                if s.source!='PESO_SAPATA_ATERRO_MENOS_IMPULSAO':
                    raise NetworkError('União: carga de área genérica não tem mapa espacial único validado.')
                weight_sources[owner].append(s)
            else:transformed.append(replace(s,pad=owner))
        for merged,group_sources in weight_sources.items():
            expected={n for n,o in owners.items() if o==merged}
            if {s.pad for s in group_sources}!=expected or len(group_sources)!=len(expected):
                raise NetworkError('União: parcelas de peso/impulsão incompletas ou duplicadas.')
            densities=[s.N_kN/footprint_area(mapping[s.pad]) for s in group_sources]
            if max(densities)-min(densities)>max(1e-5,1e-7*max(abs(v) for v in densities)):
                raise NetworkError('União: pressão de peso/impulsão não uniforme entre os membros; '
                                   'não extrapolar peso sobre a área comum.')
            transformed.append(NetworkSpatialAction(merged,key[0],key[1],
                'PESO_SAPATA_ATERRO_MENOS_IMPULSAO', 'area',
                sum(densities)/len(densities)*footprint_area(fused[merged])))
    # Construir os novos resultantes INDEPENDENTEMENTE dos originais.
    # N*excentricidade, Mz por H e distribuição da pressão são auditados a seguir
    # pelo motor sobre a nova malha.
    from .network_footprint import footprint_centroid
    new_map={p.name:p for p in new_pads}
    cases=defaultdict(lambda:defaultdict(lambda:[0.]*6))
    for s in transformed:
        p=new_map[s.pad]
        if s.shape=='area':x,y=footprint_centroid(p)
        elif s.shape=='point':x,y=s.x1,s.y1
        elif s.shape=='line':x,y=(s.x1+s.x2)/2,(s.y1+s.y2)/2
        else:raise NetworkError('União: origem espacial desconhecida.')
        v=cases[s.case,s.kind][s.pad]
        v[0]+=s.N_kN;v[1]+=s.Mx_kNm+s.N_kN*(y-p.y)
        v[2]+=s.My_kNm+s.N_kN*(x-p.x)
        v[3]+=s.Hx_kN;v[4]+=s.Hy_kN
        v[5]+=s.Mz_kNm+(x-p.x)*s.Hy_kN-(y-p.y)*s.Hx_kN
    new_loads=[NetworkLoad(pad,case,kind,*v)
        for (case,kind),by_pad in sorted(cases.items()) for pad,v in by_pad.items()]
    return new_pads,new_beams,new_loads,transformed,audits


def _embedded_beam_extra_height(pads, beams, groups, selected):
    """Rastreia a quantidade de betão adicional de nervuras seleccionadas.

    Não é lícito utilizar a secção completa da viga: a placa já contém betão.
    """
    if not selected:return {}
    if len(set(selected))!=len(selected):raise NetworkError('Nervuras: nomes repetidos.')
    byname={p.name:p for p in pads}
    owner={}
    for grp in groups:
        for n in grp:
            if n in owner:raise NetworkError('Nervuras: fundação em várias uniões.')
            owner[n]=tuple(grp)
    if len({b.name for b in beams if b.name in selected})!=len(selected):
        raise NetworkError('Nervuras: nomes desconhecidos/ambíguos.')
    out={}
    for b in beams:
        if b.name not in selected:continue
        if (b.start not in owner or owner.get(b.start)!=owner.get(b.end)):
            raise NetworkError(f'Nervura {b.name}: extremos não pertencem à mesma união.')
        p=byname[b.start]
        if b.h<p.h-1e-8:
            raise NetworkError(f'Nervura {b.name}: profundidade inferior à da placa.')
        out[b.name]=max(0.,b.h-p.h)
    return out
