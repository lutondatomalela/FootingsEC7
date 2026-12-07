"""v1.87 — geometria invariável de uma faixa de controlo na placa.

O contorno da faixa é fixado em coordenadas XY, e os elementos ShellMITC4
são intersectados geometricamente (não seleccionados pelo centróide).
A estimativa do fluxo na fronteira usa RESULTANTES MÉDIAS de Gauss por
célula, sem reconstrução equilibrada de tensões nem forças de MPC.

A integral de fronteira é uma TRIAGEM ELÁSTICA dependente da recuperação
local. NÃO é balanço nodal exacto, esforço EC2 ou convergência demonstrada.
"""
from __future__ import annotations

from math import hypot, isfinite
from .foundation_network import NetworkError

EPS = 1e-10


def _polygon_area(poly):
    if len(poly) < 3:
        return 0.
    x0, y0 = poly[0]
    return .5 * abs(sum((poly[i][0]-x0)*(poly[(i+1)%len(poly)][1]-y0)
                          - (poly[(i+1)%len(poly)][0]-x0)*(poly[i][1]-y0)
                          for i in range(len(poly))))


def _clip_halfplane(vertices, signed_distance):
    """Recorte Sutherland–Hodgman pelo semiplano d>=0."""
    if not vertices:
        return []
    out=[]
    previous=vertices[-1]
    d_prev=signed_distance(previous)
    for point in vertices:
        d=signed_distance(point)
        prev_in=d_prev >= -EPS
        current_in=d >= -EPS
        if prev_in != current_in:
            denom=d_prev-d
            if abs(denom) < 1e-15:
                raise NetworkError('Controlo fixo: intersecção degenerada.')
            alpha=max(0.,min(1.,d_prev/denom))
            out.append((previous[0]+alpha*(point[0]-previous[0]),
                        previous[1]+alpha*(point[1]-previous[1])))
        if current_in:
            out.append(point)
        previous,d_prev=point,d
    return out


def _clip_cell_to_strip(corners, ax, ay, ux, uy, length, halfwidth):
    """Intersecção de uma célula convexa com a faixa física da nervura."""
    def s(p):return (p[0]-ax)*ux+(p[1]-ay)*uy
    def t(p):return -(p[0]-ax)*uy+(p[1]-ay)*ux
    poly=list(corners)
    for plane in (s, lambda p:length-s(p),lambda p:t(p)+halfwidth,
                  lambda p:halfwidth-t(p)):
        poly=_clip_halfplane(poly,plane)
        if not poly:break
    return poly


def _clip_segment_to_convex(p0, p1, corners):
    """Recorta segmento contra quadrilátero convexo, sem alterar extremos físicos."""
    points=list(corners)
    signed=sum(points[i][0]*points[(i+1)%len(points)][1]
               -points[(i+1)%len(points)][0]*points[i][1] for i in range(len(points)))
    if abs(signed)<1e-12:raise NetworkError('Controlo fixo: Shell degenerada.')
    sign=1. if signed>0 else -1.
    lo,hi=0.,1.
    dx,dy=p1[0]-p0[0],p1[1]-p0[1]
    for i in range(len(points)):
        (x,y),(xx,yy)=points[i],points[(i+1)%len(points)]
        ex,ey=xx-x,yy-y
        c=sign*(ex*(p0[1]-y)-ey*(p0[0]-x))
        slope=sign*(ex*dy-ey*dx)
        if abs(slope)<1e-13:
            if c < -EPS:return None
            continue
        t=-c/slope
        if slope>0:lo=max(lo,t)
        else:hi=min(hi,t)
        if hi<lo+1e-11:return None
    return (lo,hi) if hi-lo>1e-11 else None


def fixed_strip_control(plate_elements, beam, *, halfwidth_m=None, physical_sources=None):
    """Área exacta da faixa e fluxos médios por fronteira em XY.

    `plate_elements` vem de `recover_shell_elements`, com resultantes
    médias de Gauss em eixos globais, QUADs ortogonais sem sobreposição.
    A faixa rectangular mantém sempre os mesmos quatro lados em XY.
    Não se pressupõe que as forças interpoladas satisfaçam equilíbrio
    forte sobre os cortes: são APENAS um indicador de sensibilidade à malha.
    """
    ax,ay,bx,by=(getattr(beam,name,None) for name in
                 ('start_x','start_y','end_x','end_y'))
    try:ax,ay,bx,by=map(float,(ax,ay,bx,by))
    except (ValueError,TypeError) as exc:
        raise NetworkError('Controlo fixo: extremos XY da nervura desconhecidos.') from exc
    length=hypot(bx-ax,by-ay)
    half=float(beam.b if halfwidth_m is None else halfwidth_m)
    if not all(isfinite(v) for v in (ax,ay,bx,by,half)) or length<=1e-9 or half<=0:
        raise NetworkError('Controlo fixo: faixa degenerada ou não finita.')
    ux,uy=(bx-ax)/length,(by-ay)/length
    nx,ny=-uy,ux
    # Rectângulo CCW com comprimento L e largura 2b. NÃO cresce com a malha.
    corners=[(ax-half*nx,ay-half*ny),(bx-half*nx,by-half*ny),
             (bx+half*nx,by+half*ny),(ax+half*nx,ay+half*ny)]
    origin=((ax+bx)/2.,(ay+by)/2.)
    result=dict(rib=beam.name,center_x_m=origin[0],center_y_m=origin[1],
                start_xy_m=[ax,ay],end_xy_m=[bx,by],
                nominal_width_m=2*half,nominal_length_m=length,
                nominal_area_m2=2*half*length,
                physical_corners_xy_m=[list(p) for p in corners],
                recovery='Médias dos 4 pontos Gauss da ShellMITC4; sem equilíbrio local imposto')
    area=0.;cells=0
    required=('Nxx_kN_m','Nyy_kN_m','Nxy_kN_m','Mxx_kNm_m',
              'Myy_kNm_m','Mxy_kNm_m','Vx_kN_m','Vy_kN_m')
    for cell in plate_elements:
        pts=cell.get('corners')
        if pts is None or len(pts)!=4:
            raise NetworkError('Controlo fixo: Shell sem quatro vértices.')
        if not all(isfinite(float(z)) for p in pts for z in p):
            raise NetworkError('Controlo fixo: coordenadas não finitas.')
        selected=_clip_cell_to_strip(pts,ax,ay,ux,uy,length,half)
        subarea=_polygon_area(selected)
        if subarea>EPS:area+=subarea;cells+=1
    nominal=result['nominal_area_m2']
    if area>nominal+max(1e-7,1e-6*nominal):
        raise NetworkError('Controlo fixo: sobreposição/duplicação da área Shell.')
    result.update(physical_intersection_area_m2=area,
                  physical_area_fraction=area/nominal,
                  intersected_shell_cells=cells,
                  boundary_status=('FORA_DA_PLACA' if area<EPS else
                      'FAIXA_TRUNCADA_PELA_BASE' if area/nominal<1-1e-6 else
                      'FAIXA_FISICA_COMPLETA'))
    # Cada lado pertence à faixa. Para alinhamento com uma aresta de malha,
    # amostrar 1e-8m do lado INTERIOR sem deslocar o comprimento físico.
    flux=[0.]*6
    edges=[]
    labels=('lado_-b','extremidade_B','lado_+b','extremidade_A')
    for edge_index in range(4):
        p0,p1=corners[edge_index],corners[(edge_index+1)%4]
        ex,ey=p1[0]-p0[0],p1[1]-p0[1]
        span=hypot(ex,ey)
        outward=(ey/span,-ex/span)
        inward=(-1e-8*outward[0],-1e-8*outward[1])
        test0=(p0[0]+inward[0],p0[1]+inward[1])
        test1=(p1[0]+inward[0],p1[1]+inward[1])
        recovered=0.;parts=0;resultant=[0.]*6
        for cell in plate_elements:
            interval=_clip_segment_to_convex(test0,test1,cell['corners'])
            if interval is None:continue
            lo,hi=interval
            dl=span*(hi-lo)
            if dl<1e-9:continue
            try:values=[float(cell[k]) for k in required]
            except (KeyError,TypeError,ValueError) as exc:
                raise NetworkError('Controlo fixo: resultantes da casca indisponíveis.') from exc
            if not all(isfinite(v) for v in values):
                raise NetworkError('Controlo fixo: resultantes não finitas.')
            nxx,nyy,nxy,mxx,myy,mxy,qx,qy=values
            ox,oy=outward
            # Tração interna em XY; corte vertical por Qx,Qy.
            fx=(nxx*ox+nxy*oy)*dl
            fy=(nxy*ox+nyy*oy)*dl
            fz=(qx*ox+qy*oy)*dl
            # Momentos de casca como vector de binário por unidade de bordo;
            # ainda NÃO contrastados com os globalForce do elemento.
            mx=(-mxy*ox-myy*oy)*dl
            my=(mxx*ox+mxy*oy)*dl
            cx=p0[0]+(lo+hi)*.5*ex-origin[0]
            cy=p0[1]+(lo+hi)*.5*ey-origin[1]
            mx+=cy*fz
            my-=cx*fz
            mz=cx*fy-cy*fx
            for j,v in enumerate((fx,fy,fz,mx,my,mz)):resultant[j]+=v
            parts+=1;recovered+=dl
        if recovered>span+max(1e-7,1e-6*span):
            raise NetworkError('Controlo fixo: comprimento de fronteira Shell duplicado.')
        for j,v in enumerate(resultant):flux[j]+=v
        edges.append(dict(name=labels[edge_index],length_m=span,
                          covered_length_m=recovered,covered_fraction=recovered/span,
                          elements=parts,mean_shell_traction_6d=resultant))
    from .network_boundary_sources import audit_boundary_sources
    result['physical_source_interference'] = audit_boundary_sources(corners,physical_sources)
    result['boundary_edges']=edges
    result['shell_boundary_traction_6d']=flux
    result['boundary_covered_length_m']=sum(e['covered_length_m'] for e in edges)
    result['boundary_nominal_length_m']=sum(e['length_m'] for e in edges)
    result['design_status']=('NÃO QUALIFICADO — carga física sobre/intersetando fronteira; ' if result['physical_source_interference']['interferences'] else 'NÃO QUALIFICADO — ') + 'campo médio de tensões, cargas/solo e MPC não equilibrados no corte'
    result['mesh_convergence_status']='A AVALIAR ENTRE MALHAS — geometria física idêntica'
    return result
