"""Contacto de interface 3D EXPERIMENTAL: verificações independentes do solver.

Convenção: Z positivo para cima; reações DO terreno na fundação, kN.
Os parâmetros kn e kt são rigidezes de interface por área (kN/m3).
O coeficiente mu é o atrito na interface sapata-terreno, sem coesão.
A verificação é de CONSISTÊNCIA NUMÉRICA, nunca de resistência GEO.
"""
from __future__ import annotations

from dataclasses import dataclass
from math import hypot, isfinite, sin, cos, radians
from typing import Mapping, TYPE_CHECKING
from .opensees_3d import Mesh3D
if TYPE_CHECKING:
    from .coupled_3d import CoupledLoadPlan


@dataclass(frozen=True)
class FrictionContact3D:
    """Parâmetros documentados, explícitos e independentes para cada sapata."""
    kt_edge_kN_m3: float
    kt_inner_kN_m3: float
    mu_edge: float
    mu_inner: float
    reference: str

    def validate(self) -> None:
        values=(self.kt_edge_kN_m3,self.kt_inner_kN_m3,self.mu_edge,self.mu_inner)
        if (not all(isfinite(float(x)) for x in values)
                or not all(x>0 for x in values[:2])
                or not all(0<x<=2 for x in values[2:])):
            raise ValueError('Contacto 3D: kt>0 e 0<mu<=2 requeridos para cada sapata.')
        if not isinstance(self.reference,str) or not self.reference.strip():
            raise ValueError('Contacto 3D: referência à caracterização geotécnica obrigatória.')

    def kt(self, pad:int) -> float:
        return (self.kt_edge_kN_m3,self.kt_inner_kN_m3)[pad]

    def mu(self, pad:int) -> float:
        return (self.mu_edge,self.mu_inner)[pad]


@dataclass(frozen=True)
class PadGroundWrench:
    """Acções do terreno na placa, relativas ao centro geométrico da sapata.

    Fx,Fy,Fz [kN], Mx,My,Mz [kNm]; forças no referencial XY global,
    momentos relativos ao centro da sapata. NÃO são valores resistentes EC7.
    """
    pad_index: int
    force_kN: tuple[float,float,float]
    moment_about_center_kNm: tuple[float,float,float]
    center_xy_m: tuple[float,float]
    contact_area_m2: float


@dataclass(frozen=True)
class FrictionAudit3D:
    max_pressure_kpa: tuple[float,float]
    contact_percent: tuple[float,float]
    peak_friction_ratio: float
    ground_shear_kN: tuple[float,float]
    # total reação do solo; inclui forças e momentos globais devido aos braços
    reaction_force_kN: tuple[float,float,float]
    reaction_moment_kNm: tuple[float,float,float]
    force_error_kN: tuple[float,float,float]
    moment_error_kNm: tuple[float,float,float]
    # pressões nodais por tag
    pressure_kpa: tuple[tuple[int,float], ...]
    pad_ground_wrenches: tuple[PadGroundWrench, ...] = ()
    # Reações tangenciais por nó de solo (kN), necessárias à auditoria H-Mz.
    ground_shear_nodes: tuple[tuple[int,float,float], ...] = ()


def audit_friction_reactions(mesh:Mesh3D, plan:'CoupledLoadPlan',
                             contact:FrictionContact3D,
                             reactions:Mapping[int, tuple[float,...]]) -> FrictionAudit3D:
    """Audita equilíbrio 6D, unilateralidade e limite de atrito nodal.

    ``reactions`` contém as reações no apoio de solo (ground nodes), i.e.
    esforços que equilibram as cargas globais. Não gera ações ou resistência.
    Um campo incompleto, compressão negativa, sobre-atrito ou falta de fecho
    é sempre ERRO, independentemente da aparência da deformada.
    """
    contact.validate()
    total_load=max(1.,sum(abs(x) for x in plan.force_kN))
    extent=max(1.,max(hypot(n.x,n.y) for n in mesh.nodes))
    ftol=max(.02,.005*total_load)
    mtol=max(.02,.005*total_load*extent)
    forces=[0.]*3; moments=[0.]*3
    peaks=[0.,0.]; attached=[0.,0.]; areas=[0.,0.]
    ratios=[]; qs=[]; shear_nodes=[]
    # Centros na mesma origem XY que os nós da malha e o passaporte 6D.
    ca,sa=cos(radians(mesh.azimuth_deg)),sin(radians(mesh.azimuth_deg))
    centers=tuple((ca*p.center_x-sa*p.center_t,sa*p.center_x+ca*p.center_t)
                  for p in mesh.pads)
    pad_force=[[0.,0.,0.] for _ in mesh.pads]
    pad_moment=[[0.,0.,0.] for _ in mesh.pads]
    for n in mesh.nodes:
        if n.tag not in reactions:
            raise ArithmeticError(f'Contacto 3D: reação de solo ausente, nó {n.tag}.')
        raw=reactions[n.tag]
        if len(raw)<3 or not all(isfinite(float(v)) for v in raw):
            raise ArithmeticError(f'Contacto 3D: reação incompleta/não finita no nó {n.tag}.')
        rx,ry,rz=map(float,raw[:3])
        if rz < -ftol/max(1,len(mesh.nodes)):
            raise ArithmeticError(f'Contacto 3D: reação vertical de tração no nó {n.tag}: {rz:g} kN.')
        normal=max(0.,rz)
        shear=hypot(rx,ry)
        cap=contact.mu(n.pad)*normal
        # O fator relativo admite apenas tolerância de arredondamento, nunca
        # excesso material do limite de Coulomb.
        local_tol=max(1e-6,1e-7*total_load)
        if shear>cap+local_tol:
            raise ArithmeticError(f'Contacto 3D: atrito excedido no nó {n.tag}: '
                                  f'{shear:.6g}>{cap:.6g} kN.')
        if shear>local_tol:
            if normal<=0:
                raise ArithmeticError(f'Contacto 3D: corte transmitido sem compressão no nó {n.tag}.')
            ratios.append(shear/cap)
        shear_nodes.append((n.tag,rx,ry))
        q=normal/n.area
        qs.append((n.tag,q));areas[n.pad]+=n.area
        peaks[n.pad]=max(peaks[n.pad],q)
        if normal>local_tol:attached[n.pad]+=n.area
        forces[0]+=rx;forces[1]+=ry;forces[2]+=rz
        px,py=centers[n.pad]
        pf=pad_force[n.pad];pm=pad_moment[n.pad]
        pf[0]+=rx;pf[1]+=ry;pf[2]+=rz
        pm[0]+=(n.y-py)*rz
        pm[1]-=(n.x-px)*rz
        pm[2]+=(n.x-px)*ry-(n.y-py)*rx
        # Momento de r x R, sem momento concentrado no solo.
        moments[0]+=n.y*rz
        moments[1]+=-n.x*rz
        moments[2]+=n.x*ry-n.y*rx
        # Cada elemento de contacto deve transmitir forças, não binários.
        if len(raw)>=6 and any(abs(float(v))>mtol/max(1,len(mesh.nodes)) for v in raw[3:6]):
            raise ArithmeticError(f'Contacto 3D: momento espúrio no apoio de solo {n.tag}.')
    ferr=tuple(forces[i]+plan.force_kN[i] for i in range(3))
    merr=tuple(moments[i]+plan.moment_kNm[i] for i in range(3))
    if any(abs(v)>ftol for v in ferr) or any(abs(v)>mtol for v in merr):
        raise ArithmeticError('Contacto 3D: equilíbrio espacial não fechado: '
                              f'ΔF={tuple(round(x,4) for x in ferr)} kN; '
                              f'ΔM={tuple(round(x,4) for x in merr)} kNm.')
    pad_wrenches=tuple(PadGroundWrench(i,tuple(pad_force[i]),tuple(pad_moment[i]),
                                        centers[i],areas[i]) for i in range(len(mesh.pads)))
    # Consistência com o equilíbrio 6D global, incluindo braços de alavanca.
    rf=[sum(w.force_kN[j] for w in pad_wrenches) for j in range(3)]
    rm=[sum(w.moment_about_center_kNm[j] for w in pad_wrenches)
        for j in range(3)]
    for w in pad_wrenches:
        x,y=w.center_xy_m;fx,fy,fz=w.force_kN
        rm[0]+=y*fz; rm[1]-=x*fz; rm[2]+=x*fy-y*fx
    if any(abs(rf[j]-forces[j])>1e-7*max(1.,abs(forces[j])) for j in range(3)) or any(
            abs(rm[j]-moments[j])>1e-7*max(1.,abs(moments[j])) for j in range(3)):
        raise ArithmeticError('As resultantes locais das sapatas não reconstituem o contacto 6D.')
    return FrictionAudit3D(tuple(peaks),tuple(100*attached[i]/areas[i] for i in (0,1)),
                           max(ratios,default=0.),(forces[0],forces[1]),tuple(forces),
                           tuple(moments),ferr,merr,tuple(qs),pad_wrenches,tuple(shear_nodes))
