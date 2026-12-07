"""Auditoria espacial conservadora de ANCORAGENS RETAS de tirantes STM (EC2 §8.4).

Uma força axial do STM NÃO identifica, por si, o percurso de um varão. O
engenheiro deve confirmar que os dois nós do tirante são pontos sobre o eixo
físico dos varões, e que a continuação retilínea corresponde ao traçado real.
Só se calcula a distância geométrica MÁXIMA até à primeira face livre do prisma
nominal da sapata, reduzido por recobrimento nominal + raio do varão. Não
se assume prolongamento na viga, dobragens, emendas nem espaço no pilar.

Unidades de entrada: m, kN, mm. Geometria local compatível com _footprint_xy.
Resultado sempre 'VERIFICAR', não aprovação EC2 nem comprovativo da ancoragem.
"""
from __future__ import annotations
from dataclasses import dataclass, asdict
from math import cos, sin, radians, isfinite, sqrt
from typing import Any

from .opensees_3d import Mesh3D, _footprint_xy
from .stm_spatial import STMNode3D, STMMember3D
from .stm_ties import STMTieDetail


@dataclass(frozen=True)
class TieBarPathDeclaration:
    member: str
    nominal_cover_mm: float
    axis_is_physical_bar_path: bool


@dataclass(frozen=True)
class TieBarPathResult:
    member: str
    state: str
    max_straight_a_mm: float | None
    max_straight_b_mm: float | None
    declared_a_mm: float | None
    declared_b_mm: float | None
    clearance_to_free_face_mm: float | None
    exceeds_at_a: bool | None
    exceeds_at_b: bool | None
    reason: str

    def to_dict(self):
        return asdict(self)


@dataclass(frozen=True)
class TieBarGeometryAudit:
    status: str
    pad_index: int
    bars: tuple[TieBarPathResult, ...]
    missing_bar_paths: tuple[str, ...]
    notes: tuple[str, ...] = (
        'Avaliação de um percurso de armadura reto e explicitamente confirmado pelo projetista.',
        'Comprimento medido no prisma de UMA sapata reduzido por recobrimento + raio do varão.',
        'Não contabiliza prolongamentos na viga, dobragens, ganchos, emendas ou confinamento.',
        'Acessibilidade geométrica não comprova a aderência, o nó resistente ou o EC2 §8.4.',
        'VERIFICAR — sem aprovação do conjunto EC2/EC7.',
    )

    def to_dict(self):
        return asdict(self)


def _pos(v, what):
    if isinstance(v, bool):
        raise ValueError(f'STM percurso: {what} inválido.')
    try:
        val=float(v)
    except (TypeError, ValueError, OverflowError) as exc:
        raise ValueError(f'STM percurso: {what} inválido.') from exc
    if not isfinite(val) or val<=0:
        raise ValueError(f'STM percurso: {what} deve ser positivo e finito.')
    return val


def parse_bar_paths(raw: list[dict]) -> tuple[TieBarPathDeclaration, ...]:
    if not isinstance(raw,list):
        raise ValueError('STM percurso: bar_paths deve ser lista.')
    try:
        out=tuple(TieBarPathDeclaration(**r) for r in raw)
    except (TypeError, KeyError) as exc:
        raise ValueError('STM percurso: definição bar_paths inválida.') from exc
    names=[]
    for entry in out:
        if not isinstance(entry.member,str) or not entry.member.strip():
            raise ValueError('STM percurso: nome de tirante inválido.')
        names.append(entry.member)
        _pos(entry.nominal_cover_mm,'recobrimento nominal')
        if type(entry.axis_is_physical_bar_path) is not bool:
            raise ValueError('STM percurso: confirmação de eixo tem de ser booleano.')
    if len(set(names))!=len(names):
        raise ValueError('STM percurso: tirante duplicado.')
    return out


def _point_local(xyz, origin, co, si):
    dx,dy=xyz[0]-origin[0],xyz[1]-origin[1]
    return (dx*co+dy*si,-dx*si+dy*co,xyz[2])


def _straight_room(point, direction, limits, *, tol=1.e-9):
    """Extensão unilateral dentro de prisma fechado; 0 se início fora do prisma.

    Se a direção entrar perpendicularmente numa face já em contacto, o raio
    poderá ser positivo. Não se permite saltar através de uma face exterior.
    """
    if any(not isfinite(z) for z in (*point,*direction)):
        raise ValueError('STM percurso: coordenadas não finitas.')
    if any(x < low-tol or x > hi+tol for x,(low,hi) in zip(point,limits)):
        return 0.
    reaches=[]
    for x, d, (low,hi) in zip(point,direction,limits):
        if abs(d)<=1e-13:
            continue
        dist=((hi-x)/d) if d>0 else ((low-x)/d)
        reaches.append(max(0.,dist))
    return max(0.,min(reaches)) if reaches else 0.


def audit_stm_bar_paths(mesh: Mesh3D, pad_index: int,
                        nodes: tuple[STMNode3D,...], members: tuple[STMMember3D,...],
                        details: tuple[STMTieDetail,...],
                        declarations: tuple[TieBarPathDeclaration,...]) -> TieBarGeometryAudit:
    """Compara as declarações de comprimento reto com o espaço geométrico.

    Se não existir percurso confirmado, devolve dados em falta; nunca presume
    que o eixo reticulado é automaticamente o eixo de uma armadura real.
    """
    if pad_index not in (0,1) or len(mesh.pads)!=2:
        raise ValueError('STM percurso: índice de sapata inválido.')
    ni={n.name:n for n in nodes}
    if len(ni)!=len(nodes):
        raise ValueError('STM percurso: nomes de nós duplicados.')
    ms={m.name:m for m in members if m.kind=='tie'}
    declared={d.member:d for d in declarations}
    provided={d.member:d for d in details}
    if len(provided)!=len(details):
        raise ValueError('STM percurso: detalhes de aço duplicados.')
    if any(name not in ms for name in declared):
        raise ValueError('STM percurso: referência a tirante inexistente.')
    if any(name not in ms for name in provided):
        raise ValueError('STM percurso: detalhe associado a tirante inexistente.')
    pad=mesh.pads[pad_index]
    rect=_footprint_xy(pad,mesh.azimuth_deg)
    theta=mesh.azimuth_deg if pad.rotation_deg is None else pad.rotation_deg
    co,si=cos(radians(theta)),sin(radians(theta))
    result=[];missing=[]
    for m in members:
        if m.kind!='tie':continue
        decl=declared.get(m.name)
        detail=provided.get(m.name)
        if decl is None or detail is None:
            missing.append(m.name)
            result.append(TieBarPathResult(m.name,'DADOS DO TRAÇADO EM FALTA — VERIFICAR',
                None,None,None if detail is None else detail.available_straight_a_mm,
                None if detail is None else detail.available_straight_b_mm,None,None,None,
                'Definir bar_paths e tie_details com diâmetro, recobrimento e comprimentos.'))
            continue
        cover=_pos(decl.nominal_cover_mm,'recobrimento nominal')
        diameter=_pos(detail.bar_diameter_mm,'diâmetro')
        setback=(cover+diameter/2)/1000.
        if setback*2>=min(pad.B,pad.L,pad.h):
            result.append(TieBarPathResult(m.name,'SEM ESPAÇO PARA VARÃO — VERIFICAR',
                0.,0.,detail.available_straight_a_mm,detail.available_straight_b_mm,
                1000*setback,True,True,'Recobrimento e raio excedem o volume disponível.'))
            continue
        if not decl.axis_is_physical_bar_path:
            missing.append(m.name)
            result.append(TieBarPathResult(m.name,'PERCURSO NÃO CONFIRMADO — VERIFICAR',
                None,None,detail.available_straight_a_mm,detail.available_straight_b_mm,
                1000*setback,None,None,'O eixo STM não foi confirmado como percurso dos varões.'))
            continue
        if m.a not in ni or m.b not in ni:
            raise ValueError('STM percurso: tirante refere nó inexistente.')
        a=_point_local((ni[m.a].x_m,ni[m.a].y_m,ni[m.a].z_m),rect[0],co,si)
        b=_point_local((ni[m.b].x_m,ni[m.b].y_m,ni[m.b].z_m),rect[0],co,si)
        delta=tuple(b[k]-a[k] for k in range(3))
        length=sqrt(sum(v*v for v in delta))
        if length<=1.e-8:
            raise ValueError('STM percurso: tirante de comprimento nulo.')
        u=tuple(v/length for v in delta)
        limits=((setback,pad.B-setback),(setback,pad.L-setback),
                (-pad.h/2+setback,pad.h/2-setback))
        maxa=1000*_straight_room(a,tuple(-v for v in u),limits)
        maxb=1000*_straight_room(b,u,limits)
        da=float(detail.available_straight_a_mm)
        db=float(detail.available_straight_b_mm)
        if not all(isfinite(v) and v>=0 for v in (da,db)):
            raise ValueError('STM percurso: comprimentos declarados inválidos.')
        bad_a=da>maxa+0.1
        bad_b=db>maxb+0.1
        state=('COMPRIMENTO DECLARADO NÃO CABE NA SAPATA — VERIFICAR' if bad_a or bad_b
               else 'GEOMETRIA DA RETA COMPATÍVEL — RESISTÊNCIA POR VERIFICAR')
        result.append(TieBarPathResult(m.name,state,maxa,maxb,da,db,1000*setback,
            bad_a,bad_b,'Âmbito: prolongamento reto a partir de cada nó, apenas dentro da sapata.'))
    return TieBarGeometryAudit('AUDITORIA GEOMÉTRICA — VERIFICAR',pad_index,tuple(result),
            tuple(sorted(set(missing))))
