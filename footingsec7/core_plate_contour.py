"""Balanço Fz/Mx/My em polígonos convexos físicos fixos (experimental).

Cargas de parede recortadas geometricamente; pressão constante em cada
área tributária nodal; Q13/Q23 pela média dos Gauss da célula interior.
O resíduo mede a incompatibilidade destas recuperações, NÃO é corrigido
artificialmente e não aprova VEd, convergência local ou EC2/EC7.
"""
from math import hypot, isfinite, cos, sin, radians, fsum
from .core_plate_fem import CorePlateError, make_plate_mesh, project_signature, _case_rows
from .core_plate_sections import _cells_along_cut


def _cross(a,b,p):
    return (b[0]-a[0])*(p[1]-a[1])-(b[1]-a[1])*(p[0]-a[0])


def area(poly):
    return abs(fsum(a[0]*b[1]-a[1]*b[0] for a,b in zip(poly,poly[1:]+poly[:1])))/2 if len(poly)>2 else 0.


def polygon_properties(poly):
    """Área e centroide exatos de um polígono; aceita orientação invertida."""
    if len(poly)<3:return 0.,0.,0.
    products=[a[0]*b[1]-a[1]*b[0] for a,b in zip(poly,poly[1:]+poly[:1])]
    signed=fsum(products)
    if abs(signed)<1e-28:return 0.,0.,0.
    cx=fsum((a[0]+b[0])*v for a,b,v in zip(poly,poly[1:]+poly[:1],products))/(3*signed)
    cy=fsum((a[1]+b[1])*v for a,b,v in zip(poly,poly[1:]+poly[:1],products))/(3*signed)
    return abs(signed)/2,cx,cy


def _boundary_couples(m11,m22,m12,nx,ny):
    # ShellMITC4 inverte as linhas de flexão de B na montagem resistente.
    # Momentos de stresses não são diretamente binários vetoriais globais.
    return -(m12*nx+m22*ny),m11*nx+m12*ny


def validate_contour(vertices,B,L):
    try:pts=[tuple(float(x) for x in v) for v in vertices]
    except (TypeError,ValueError) as exc:raise CorePlateError('Vértices inválidos.') from exc
    if pts and pts[0]==pts[-1]:pts.pop()
    if not 3<=len(pts)<=64 or any(len(v)!=2 or not all(isfinite(x) for x in v) for v in pts):
        raise CorePlateError('Indique 3 a 64 vértices finitos (x,y).')
    if any(abs(x)>B/2+1e-10 or abs(y)>L/2+1e-10 for x,y in pts):
        raise CorePlateError('Contorno fora da placa; não se extrapolam resultados.')
    signed=fsum(a[0]*b[1]-a[1]*b[0] for a,b in zip(pts,pts[1:]+pts[:1]))
    if signed<0:pts.reverse()
    tol=1e-12*max(B,L,1.)**2
    if abs(signed)<=tol or len(set(pts))!=len(pts):raise CorePlateError('Contorno degenerado ou com vértices repetidos.')
    for i,a in enumerate(pts):
        b=pts[(i+1)%len(pts)]
        if _cross(a,b,pts[(i+2)%len(pts)])<=tol or any(_cross(a,b,v)<-tol for v in pts):
            raise CorePlateError('O contorno deve ser simples e estritamente convexo.')
    return pts


def rectangle_contour(cx,cy,width,height,angle_deg=0.):
    if not all(isfinite(v) for v in (cx,cy,width,height,angle_deg)) or min(width,height)<=0:
        raise CorePlateError('Dimensões do retângulo inválidas.')
    c=cos(radians(angle_deg));s=sin(radians(angle_deg))
    return [(cx+c*x-s*y,cy+s*x+c*y) for x,y in
            [(-width/2,-height/2),(width/2,-height/2),(width/2,height/2),(-width/2,height/2)]]


def _clip_polygon(poly,clip):
    """Sutherland–Hodgman: interseção com polígono convexo CCW."""
    out=list(poly)
    for a,b in zip(clip,clip[1:]+clip[:1]):
        inp=out;out=[]
        if not inp:break
        prev=inp[-1];dp=_cross(a,b,prev)
        for cur in inp:
            dc=_cross(a,b,cur)
            if (dc>=0)!=(dp>=0):
                t=dp/(dp-dc)
                out.append((prev[0]+t*(cur[0]-prev[0]),prev[1]+t*(cur[1]-prev[1])))
            if dc>=0:out.append(cur)
            prev=cur;dp=dc
    return out


def _clip_line(a,b,poly):
    lo=0.;hi=1.
    for c,d in zip(poly,poly[1:]+poly[:1]):
        start=_cross(c,d,a);delta=_cross(c,d,b)-start
        if abs(delta)<1e-14:
            if start < -1e-12:return 0.,0.
        elif delta>0:lo=max(lo,-start/delta)
        else:hi=min(hi,-start/delta)
        if hi<=lo:return 0.,0.
    return lo,hi


def _validated(p,r):
    if r.status!='EXECUTADO — VERIFICAR' or not r.project_signature or r.project_signature!=project_signature(p):
        raise CorePlateError('Projeto alterado ou resultado sem rastreabilidade; repita o MEF.')
    kind,rows=_case_rows(p,r.case)
    if r.kind!=kind or r.foundation!=p.name or r.nodal_case!=r.case:
        raise CorePlateError('Fundação/combinação incoerente.')
    if r.surface_dead_kPa is None or not isfinite(r.surface_dead_kPa) or r.surface_dead_kPa<0:
        raise CorePlateError('Carga uniforme não registada; repita o MEF com a versão atual.')
    mesh=make_plate_mesh(p.B,p.L,r.nx,r.ny)
    if r.n_nodes!=len(mesh.nodes) or len(r.mesh_data)!=len(mesh.nodes) or r.n_shells!=len(mesh.quads):
        raise CorePlateError('Malha incompleta.')
    for n,row in zip(mesh.nodes,r.mesh_data):
        if len(row)!=4 or not all(isfinite(v) for v in row) or abs(row[0]-n.x)>1e-9 or abs(row[1]-n.y)>1e-9 or row[2]<0:
            raise CorePlateError('Coordenadas/pressões nodais inválidas.')
    shells=dict(r.shell_data)
    if len(shells)!=len(r.shell_data) or set(shells)!=set(range(1,len(mesh.quads)+1)) or any(len(v)!=32 or not all(isfinite(x) for x in v) for v in shells.values()):
        raise CorePlateError('Resultados de Gauss incompletos ou inválidos.')
    expected=fsum(hypot(w.x2-w.x1,w.y2-w.y1)*rows[w.source_id].N_per_m for w in p.walls)+r.surface_dead_kPa*p.B*p.L
    if abs(expected-r.applied_N_kN)>1e-7*max(1.,abs(expected)):
        raise CorePlateError('Ações do projeto incompatíveis com o resultado.')
    return mesh,rows,shells


def audit_physical_contour(p,r,vertices,*,moment_origin=(0.,0.)):
    if len(moment_origin)!=2 or not all(isfinite(v) for v in moment_origin):
        raise CorePlateError('Origem dos momentos inválida.')
    ox,oy=moment_origin
    poly=validate_contour(vertices,p.B,p.L)
    mesh,rows,shells=_validated(p,r)
    hx=p.B/r.nx;hy=p.L/r.ny;walls=[]
    for i,w in enumerate(p.walls,1):
        a=(w.x1,w.y1);b=(w.x2,w.y2);lo,hi=_clip_line(a,b,poly)
        row=rows[w.source_id]
        if hi>lo and max(abs(row.N_per_m),abs(row.Mx_per_m),abs(row.My_per_m))>1e-10:
            for c,d in zip(poly,poly[1:]+poly[:1]):
                if abs(_cross(c,d,a))<1e-10 and abs(_cross(c,d,b))<1e-10:
                    raise CorePlateError('Parede carregada coincidente com o contorno; desloque o contorno.')
        length=hypot(b[0]-a[0],b[1]-a[1])*max(0.,hi-lo)
        xmid=a[0]+(lo+hi)/2*(b[0]-a[0]);ymid=a[1]+(lo+hi)/2*(b[1]-a[1])
        N=length*row.N_per_m
        walls.append({'wall_index':i,'source_id':w.source_id,'length_inside_m':length,'downward_N_kN':N,
            'centroid_m':[xmid,ymid] if length>0 else None,
            'couple_Mx_kNm':length*row.Mx_per_m,'couple_My_kNm':length*row.My_per_m,
            'Mx_kNm':length*row.Mx_per_m-(ymid-oy)*N,
            'My_kNm':length*row.My_per_m+(xmid-ox)*N})
    soil_parts=[]
    for n,row in zip(mesh.nodes,r.mesh_data):
        x0=max(-p.B/2,n.x-hx/2);x1=min(p.B/2,n.x+hx/2)
        y0=max(-p.L/2,n.y-hy/2);y1=min(p.L/2,n.y+hy/2)
        overlap,cx,cy=polygon_properties(_clip_polygon([(x0,y0),(x1,y0),(x1,y1),(x0,y1)],poly))
        if overlap>1e-15:
            R=overlap*row[2]
            soil_parts.append({'node_id':n.tag,'overlap_m2':overlap,'q_kPa':row[2],'upward_R_kN':R,
                'centroid_m':[cx,cy],'Mx_kNm':(cy-oy)*R,'My_kNm':-(cx-ox)*R})
    covered=fsum(x['overlap_m2'] for x in soil_parts);A=area(poly)
    if abs(covered-A)>1e-8*max(1.,A):raise CorePlateError('A integração da pressão não conserva a área do contorno.')
    edges=[]
    for i,(a,b) in enumerate(zip(poly,poly[1:]+poly[:1]),1):
        length=hypot(b[0]-a[0],b[1]-a[1]);nx=(b[1]-a[1])/length;ny=-(b[0]-a[0])/length
        free=any(abs(a[k]-bound)<1e-10 and abs(b[k]-bound)<1e-10 for k,size in ((0,p.B),(1,p.L)) for bound in (-size/2,size/2))
        samples=[]
        if not free:
            for x,y,ds,_ in _cells_along_cut(*a,*b,p.B,p.L,r.nx,r.ny):
                # Traço do lado interior quando a aresta coincide com a grelha.
                eps=1e-9*min(hx,hy)
                ix=min(r.nx-1,max(0,int((x-eps*nx+p.B/2)/hx)))
                iy=min(r.ny-1,max(0,int((y-eps*ny+p.L/2)/hy)))
                eid=1+ix*r.ny+iy;gp=shells[eid]
                qx=fsum(gp[8*g+6] for g in range(4))/4
                qy=fsum(gp[8*g+7] for g in range(4))/4
                m11,m22,m12=(fsum(gp[8*g+k] for g in range(4))/4 for k in (3,4,5))
                cx,cy=_boundary_couples(m11,m22,m12,nx,ny)
                qn=nx*qx+ny*qy
                samples.append({'element_id':eid,'length_m':ds,'Qn_kN_m':qn,'midpoint_m':[x,y],
                    'couple_x_kNm_m':cx,'couple_y_kNm_m':cy,
                    'Mx_shear_kNm':(y-oy)*qn*ds,'My_shear_kNm':-(x-ox)*qn*ds,
                    'Mx_couple_kNm':cx*ds,'My_couple_kNm':cy*ds})
        edges.append({'edge':i,'start_m':a,'end_m':b,'outward_normal':[nx,ny],
                      'length_m':length,'method':'bordo livre: Qn=0; Cx=Cy=0' if free else 'média dos Gauss, traço interior',
                       'upward_flux_kN':fsum(s['length_m']*s['Qn_kN_m'] for s in samples),
                      'Mx_shear_kNm':fsum(s['Mx_shear_kNm'] for s in samples),
                      'My_shear_kNm':fsum(s['My_shear_kNm'] for s in samples),
                      'Mx_couple_kNm':fsum(s['Mx_couple_kNm'] for s in samples),
                      'My_couple_kNm':fsum(s['My_couple_kNm'] for s in samples),
                      'Mx_kNm':fsum(s['Mx_shear_kNm']+s['Mx_couple_kNm'] for s in samples),
                      'My_kNm':fsum(s['My_shear_kNm']+s['My_couple_kNm'] for s in samples),'samples':samples})
    soil=fsum(x['upward_R_kN'] for x in soil_parts)
    wall_load=fsum(x['downward_N_kN'] for x in walls);dead=r.surface_dead_kPa*A
    flux=fsum(x['upward_flux_kN'] for x in edges);residual=soil-wall_load-dead+flux
    scale=max(soil+abs(wall_load)+abs(dead),fsum(abs(x['upward_flux_kN']) for x in edges),1e-9)
    _,centroid_x,centroid_y=polygon_properties(poly)
    moments={}
    for axis,uniform in (('Mx',-(centroid_y-oy)*dead),('My',(centroid_x-ox)*dead)):
        key=axis+'_kNm'
        ground=fsum(v[key] for v in soil_parts);wall=fsum(v[key] for v in walls)
        boundary=fsum(v[key] for v in edges)
        res=ground+wall+uniform+boundary
        # Escalas separadas por componente; não somar kN e kNm.
        norm=max(fsum(abs(v[key]) for v in soil_parts)+fsum(abs(v[key]) for v in walls)+abs(uniform),
                 fsum(abs(v[key]) for v in edges),1e-9)
        moments[axis]={'soil_kNm':ground,'walls_kNm':wall,'uniform_kNm':uniform,
                      'boundary_kNm':boundary,'residual_kNm':res,
                      'normalization_kNm':norm,'relative_residual':abs(res)/norm}
    return {'status':'CONTORNO FÍSICO — DIAGNÓSTICO Fz/Mx/My — VERIFICAR',
        'moment_origin_m':list(moment_origin),'centroid_m':[centroid_x,centroid_y],'moments':moments,
        'foundation':p.name,'case':r.case,'kind':r.kind,'mesh':[r.nx,r.ny],
        'vertices_m':poly,'area_m2':A,'soil_covered_area_m2':covered,
        'soil_upward_kN':soil,'wall_downward_kN':wall_load,'uniform_downward_kN':dead,
        'boundary_upward_kN':flux,'residual_Fz_kN':residual,'relative_residual_Fz':abs(residual)/scale,
        'normalization_force_kN':scale,'edges':edges,'wall_clips':walls,'soil_parts':soil_parts,
        'project_signature':r.project_signature,'analysis_signature':r.analysis_signature,
        'limitations':['A geometria do contorno é fixa; os campos recuperados dependem da malha.',
          'Q13/Q23 médios por célula e pressão constante por área tributária não formam um campo em equilíbrio exato.',
          'O resíduo é apresentado sem redistribuir esforços nem forçar o fecho.',
          'O campo de pressão tributário conserva força total, mas não reproduz exatamente os primeiros momentos das reações nodais.',
          'Equilíbrio integral Fz/Mx/My não aprova regiões D, esforços locais, convergência ou EC2/EC7.']}


def compare_physical_contour(p,results,vertices,*,moment_origin=(0.,0.)):
    if len(results)<2 or any(b.nx<a.nx or b.ny<a.ny or (a.nx,a.ny)==(b.nx,b.ny) for a,b in zip(results,results[1:])):
        raise CorePlateError('Indique pelo menos duas malhas com refinamento crescente.')
    if len({(r.case,r.kind,r.analysis_signature) for r in results})!=1:
        raise CorePlateError('Comparação exige a mesma combinação e os mesmos parâmetros de análise.')
    reports=[audit_physical_contour(p,r,vertices,moment_origin=moment_origin) for r in results]
    metrics={}
    for field in ('soil_upward_kN','boundary_upward_kN','residual_Fz_kN'):
        values=[r[field] for r in reports]
        metrics[field]={'values':values,'absolute_changes':[abs(b-a) for a,b in zip(values,values[1:])],
             'relative_changes':[abs(b-a)/max(abs(a),abs(b),1e-9) for a,b in zip(values,values[1:])]}
    edge_metrics=[]
    for i,edge in enumerate(reports[0]['edges']):
        values=[r['edges'][i]['upward_flux_kN'] for r in reports]
        edge_metrics.append({'edge':edge['edge'],'start_m':edge['start_m'],'end_m':edge['end_m'],
            'upward_flux_kN':values,'absolute_changes':[abs(b-a) for a,b in zip(values,values[1:])],
            'relative_changes':[abs(b-a)/max(abs(a),abs(b),1e-9) for a,b in zip(values,values[1:])]})
    moment_metrics={}
    for axis in ('Mx','My'):
        moment_metrics[axis]={}
        for field in ('soil_kNm','boundary_kNm','residual_kNm'):
            values=[r['moments'][axis][field] for r in reports]
            moment_metrics[axis][field]={'values':values,
                'absolute_changes':[abs(b-a) for a,b in zip(values,values[1:])],
                'relative_changes':[abs(b-a)/max(abs(a),abs(b),1e-9) for a,b in zip(values,values[1:])]}
    for i,metric in enumerate(edge_metrics):
        for axis in ('Mx','My'):
            values=[r['edges'][i][axis+'_kNm'] for r in reports]
            metric[axis]={'values_kNm':values,
                'absolute_changes':[abs(b-a) for a,b in zip(values,values[1:])],
                'relative_changes':[abs(b-a)/max(abs(a),abs(b),1e-9) for a,b in zip(values,values[1:])]}
    return {'status':'CONTORNO FIXO — CONVERGÊNCIA NÃO CERTIFICADA — VERIFICAR',
            'moment_origin_m':list(moment_origin),'moment_metrics':moment_metrics,
            'vertices_m':reports[0]['vertices_m'],'reports':reports,'metrics':metrics,'edge_metrics':edge_metrics}
