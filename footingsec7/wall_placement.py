"""Implantação da base em relação ao eixo físico das paredes, sem deslocar ações."""
from dataclasses import replace
from math import atan2, cos, sin, degrees, radians, hypot, isfinite, fsum
from .extended import ExtendedProject, ExtendedInputError, validate_extended
from .site_plan_geometry import plan_point
from .wall_geometry import wall_rectangle


def _fit_wall_axis(segments):
    """Orthogonal least squares over the entire physical wall axis.

    Integrate each straight segment with its length as weight, including its
    internal second moment. Subdividing a segment does not change the fit.
    Collinearity is checked against every original endpoint, not averaged.
    """
    rows=[]
    ref=segments[0][1]
    for _,a,b in segments:
        dx,dy=b[0]-a[0],b[1]-a[1]
        length=hypot(dx,dy)
        if not isfinite(length) or length<1e-8:
            raise ExtendedInputError('Troço de parede nulo ou inválido.')
        rows.append((length,a[0]-ref[0]+dx/2,a[1]-ref[1]+dy/2,dx,dy))
    total=fsum(r[0] for r in rows)
    mx=fsum(w*x for w,x,y,dx,dy in rows)/total
    my=fsum(w*y for w,x,y,dx,dy in rows)/total
    xx=fsum(w*((x-mx)**2+dx*dx/12) for w,x,y,dx,dy in rows)/total
    yy=fsum(w*((y-my)**2+dy*dy/12) for w,x,y,dx,dy in rows)/total
    xy=fsum(w*((x-mx)*(y-my)+dx*dy/12) for w,x,y,dx,dy in rows)/total
    if hypot(xx-yy,2*xy)<=1e-12*max(xx+yy,1e-12):
        raise ExtendedInputError('Não existe uma direção longitudinal dominante para esta parede.')
    angle=atan2(2*xy,xx-yy)/2
    vx,vy=cos(angle),sin(angle)
    if (vy<0 if abs(vy)>=abs(vx) else vx<0):vx,vy=-vx,-vy
    deviation=max(abs((p[0]-ref[0]-mx)*vy-(p[1]-ref[1]-my)*vx)
                  for _,a,b in segments for p in (a,b))
    return vx,vy,deviation


def fit_wall_frame(entry, coords, *, align, B, L, ex, ey):
    """B/L e ex/ey são locais à base. Mantém cada troço no mesmo XY global.

    ex,ey são o centro da caixa envolvente dos eixos físicos das paredes
    relativamente ao centro da sapata. Para uma corrida reta, ex é o offset
    transversal. A origem do modelo passa a ser explícita no JSON.
    """
    ext=ExtendedProject.from_dict(entry['extended'])
    if ext.kind not in ('strip','core') or not ext.walls or not ext.core_line_cases:
        raise ExtendedInputError('A operação exige paredes físicas e ações por troço já associadas.')
    if not all(isfinite(v) for v in (B,L,ex,ey)) or min(B,L)<=0:
        raise ExtendedInputError('Dimensões e excentricidades inválidas.')
    # Não alterar geometrias com cargas adicionais ou sem referência a coordenadas.
    if ext.supports or ext.global_node:
        raise ExtendedInputError('Implantação automática não disponível com apoios nodais adicionais.')
    segments=[(w,plan_point(entry,coords,w.x1,w.y1),plan_point(entry,coords,w.x2,w.y2)) for w in ext.walls]
    pts=[p for _,a,b in segments for p in (a,b)]
    if align:
        if ext.kind!='strip':raise ExtendedInputError('Orientação pela parede só para sapata corrida reta.')
        vx,vy,deviation=_fit_wall_axis(segments)
        angle=atan2(-vx,vy)  # local Y = (-sinθ, cosθ)
        if deviation>.02+1e-10:
            raise ExtendedInputError(f'As paredes não são colineares (desvio máximo {100*deviation:.2f} cm > 2 cm). Divida em corridas retas ou mantenha a orientação atual.')
    else:angle=radians(float(ext.frame.get('angle_deg',0.0)))
    c,s=cos(angle),sin(angle)
    def rot(p):return (c*p[0]+s*p[1],-s*p[0]+c*p[1])
    local=[rot(p) for p in pts]
    ox=(min(x for x,y in local)+max(x for x,y in local))/2-ex
    oy=(min(y for x,y in local)+max(y for x,y in local))/2-ey
    origin=(c*ox-s*oy,s*ox+c*oy)
    def loc(p):x,y=rot(p);return x-ox,y-oy
    walls=[]
    for w,a,b in segments:
        x1,y1=loc(a);x2,y2=loc(b)
        walls.append(replace(w,x1=x1,y1=y1,x2=x2,y2=y2))
    frame={'origin_x':origin[0],'origin_y':origin[1],'angle_deg':degrees(angle)}
    out=replace(ext,B=B,L=L,walls=walls,frame=frame,wall_x=0.,wall_y=0.)
    validate_extended(out)
    return out


def wall_frame_dimensions(entry,coords,align=False):
    """Dimensão mínima sugerida (sem consola adicional), a partir dos troços físicos."""
    ext=ExtendedProject.from_dict(entry['extended'])
    # frame proposto com base ampla apenas para medir o contorno.
    tmp=fit_wall_frame(entry,coords,align=align,B=50.,L=100.,ex=0.,ey=0.)
    pts=[p for w in tmp.walls for p in wall_rectangle(w)]
    return (2*max(abs(x) for x,y in pts),2*max(abs(y) for x,y in pts))
