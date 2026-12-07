"""Auditoria *geométrica* volumétrica do conjunto sapatas–viga.

Os sólidos são prismas de representação, NÃO elementos finitos 3D. O
modelo resistente real mantém ShellMITC4 + elementos de viga + contacto;
não se inferem trajetórias de compressão, nós STM ou áreas de ancoragem.
Referencial Z=0 na superfície média nominal da placa (hipótese explícita).
"""
from __future__ import annotations

from dataclasses import dataclass, asdict
from math import hypot, isfinite
from .opensees_3d import Mesh3D, _footprint_xy


@dataclass(frozen=True)
class JointSolidReview:
    pad_index: int
    pad_name: str
    pad_thickness_mm: float
    beam_height_mm: float
    beam_width_mm: float
    overlap_xy_m2: float
    overlap_height_mm: float
    overlap_volume_m3: float
    z_mismatch_mm: float
    status: str
    limitations: tuple[str, ...] = (
        'Prismas descritivos sobrepostos: não representam uma ligação monolítica verificada.',
        'A extremidade da viga termina no eixo do pilar neste esquema; a penetração/ancoragem é por definir.',
        'Pontos nas faces exteriores são cargas equivalentes, não centros de tirantes ancorados.',
        'Confirmar cotas reais, recobrimentos, secções nodais e modelo STM 3D segundo EC2.',
    )

    def to_dict(self):
        return asdict(self)


def _area(poly):
    if len(poly)<3:return 0.
    return .5*abs(sum(poly[i][0]*poly[(i+1)%len(poly)][1]-poly[(i+1)%len(poly)][0]*poly[i][1]
                        for i in range(len(poly))))


def _signed(poly):
    return .5*sum(poly[i][0]*poly[(i+1)%len(poly)][1]-poly[(i+1)%len(poly)][0]*poly[i][1]
                   for i in range(len(poly)))


def _clip(subject, boundary):
    """Interseção de polígonos convexos arbitrariamente rodados (Sutherland–Hodgman)."""
    vertices=list(subject)
    if not vertices:return ()
    ccw=1 if _signed(boundary)>0 else -1
    eps=1.e-10
    for k in range(len(boundary)):
        a=boundary[k];b=boundary[(k+1)%len(boundary)]
        def side(p):return ccw*((b[0]-a[0])*(p[1]-a[1])-(b[1]-a[1])*(p[0]-a[0]))
        output=[]
        for i,p in enumerate(vertices):
            q=vertices[i-1];dp=side(p);dq=side(q)
            if (dp>=-eps)!=(dq>=-eps):
                frac=dq/(dq-dp)
                output.append((q[0]+frac*(p[0]-q[0]),q[1]+frac*(p[1]-q[1])))
            if dp>=-eps:output.append(p)
        vertices=output
        if not vertices:break
    return tuple(vertices)


def beam_footprint(mesh:Mesh3D,beam_width_m:float):
    if mesh.beam_line_xy is None or len(mesh.beam_line_xy)!=2:
        raise ValueError('Sólidos: eixo da viga ausente.')
    if not isfinite(beam_width_m) or beam_width_m<=0:
        raise ValueError('Sólidos: largura da viga inválida.')
    p,q=mesh.beam_line_xy
    dx=q[0]-p[0];dy=q[1]-p[1];length=hypot(dx,dy)
    if length<1.e-8:raise ValueError('Sólidos: eixo da viga degenerado.')
    vx,vy=-dy/length*beam_width_m/2,dx/length*beam_width_m/2
    return ((p[0]-vx,p[1]-vy),(q[0]-vx,q[1]-vy),
            (q[0]+vx,q[1]+vy),(p[0]+vx,p[1]+vy))


def audit_joint_solids(mesh:Mesh3D,beam_width_m:float,beam_height_m:float)->dict:
    """Calcula interseção entre prismas nominais, sem assumir união resistente.

    Z do feixe e das placas são centrados em 0, tal como no modelo FE atual.
    Não representa viga prolongada para além dos eixos dos pilares.
    """
    if not isfinite(beam_height_m) or beam_height_m<=0:
        raise ValueError('Sólidos: altura da viga inválida.')
    poly=beam_footprint(mesh,beam_width_m)
    reviews=[]
    for idx,pad in enumerate(mesh.pads):
        intersection=_clip(_footprint_xy(pad,mesh.azimuth_deg),poly)
        a=_area(intersection)
        overlap=min(pad.h,beam_height_m)
        mismatch=max(0.,beam_height_m-pad.h)*500.
        if a<1.e-10:
            status='SEM INTERSEÇÃO EM PLANTA — REVER MODELO'
        elif mismatch>0.05:
            status='VIGA EXCEDE O PRISMA VERTICAL DA SAPATA — VERIFICAR'
        else:
            status='SÓLIDOS NOMINAIS COMPATÍVEIS — STM EC2 PENDENTE'
        reviews.append(JointSolidReview(idx,pad.name,pad.h*1000,beam_height_m*1000,
             beam_width_m*1000,a,overlap*1000,a*overlap,mismatch,status).to_dict())
    return {'schema':'footingsec7.stm.solid_overlap.v1',
            'status':('VOLUMETRIA NOMINAL COMPATÍVEL — RESISTÊNCIA PENDENTE' if all(
                 x['status'].startswith('SÓLIDOS NOMINAIS COMPATÍVEIS') for x in reviews)
                 else 'INCOMPATIBILIDADE GEOMÉTRICA — VERIFICAR'),
            'assumption':'Z=0 na superfície média comum da viga e sapatas; prismas com sobreposição; '
                         'viga entre os eixos dos pilares, sem prolongamento de ancoragem.',
            'pads':reviews,
            'interpretation':'Coincidência de alturas e sobreposição não demonstram caminho de cargas, '
                             'ancoragem, resistência das bielas ou execução monolítica.'}


def export_joint_prisms_vtk(mesh:Mesh3D,beam_width_m:float,beam_height_m:float)->str:
    """Três prismas em VTK legado: duas sapatas (grupos 1/2), viga (grupo 3).

    Os hexaedros sobrepõem-se nas ligações para visualização; NÃO é uma malha
    de sólidos FE e não contém tensões internas do betão.
    """
    audit_joint_solids(mesh,beam_width_m,beam_height_m)
    prisms=[(_footprint_xy(p,mesh.azimuth_deg),p.h) for p in mesh.pads]
    prisms.append((beam_footprint(mesh,beam_width_m),beam_height_m))
    points=[];cells=[]
    for poly,h in prisms:
        if len(poly)!=4:raise ValueError('Sólidos: prisma precisa de quatro cantos.')
        idx=len(points)
        points += [(x,y,-h/2) for x,y in poly]+[(x,y,h/2) for x,y in poly]
        cells.append(list(range(idx,idx+8)))
    lines=['# vtk DataFile Version 3.0','FootingsEC7 nominal prisms; NOT FE solid elements',
           'ASCII','DATASET UNSTRUCTURED_GRID',f'POINTS {len(points)} float']
    lines += [f'{x:.10g} {y:.10g} {z:.10g}' for x,y,z in points]
    lines += [f'CELLS 3 {3*9}']+['8 '+' '.join(map(str,c)) for c in cells]
    lines += ['CELL_TYPES 3','12','12','12','CELL_DATA 3','SCALARS solid_group int 1',
              'LOOKUP_TABLE default','1','2','3']
    return '\n'.join(lines)+'\n'
