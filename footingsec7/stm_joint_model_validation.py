"""Pré-validação de um STM espacial EXPLÍCITO relativamente à sapata real.

Antes de resolver forças axiais, comprova que as ações nodais propostas
reconstituem o torsor 6D exportado pelo OpenSeesPy e que a topologia, os
apoios e os nós se encontram no prisma geométrico da sapata. Sem resistência
EC2 nem equivalência entre modelo reticulado e campo de tensões real.
"""
from __future__ import annotations
from dataclasses import dataclass,asdict
from math import cos,sin,radians,hypot,isfinite
import numpy as np
from .opensees_3d import Mesh3D,_footprint_xy
from .stm_spatial import STMNode3D,STMMember3D,STMSupport3D
from .stm_joint_geometry import audit_joint_patch_geometry

@dataclass(frozen=True)
class STMJointTopologyAudit:
    status: str
    detail: str
    pad_index: int
    force_residual_kN: tuple[float,float,float]
    moment_residual_kNm: tuple[float,float,float]
    invalid_nodes: tuple[str,...]
    invalid_supports: tuple[str,...]
    needs_tangential_contact_justification: bool
    engineering_pending: tuple[str,...]=(
      'Justificação da topologia resistente tridimensional e dos volumes nodais',
      'Resistência das escoras, nós e tirantes segundo o EC2',
      'Ancoragens, fendilhação, efeitos de confinamento, compatibilidade e regiões D',
      'Resistência do contacto solo-sapata e apoios tangenciais segundo EC7',
    )

    def to_dict(self):return asdict(self)


def audit_explicit_joint_topology(mesh:Mesh3D, pad_index:int, patch:dict,
       nodes:tuple[STMNode3D,...],members:tuple[STMMember3D,...],
       supports:tuple[STMSupport3D,...], *, geometric_tolerance_mm:float=.05,
       relative_equilibrium_tolerance:float=1.e-7) -> STMJointTopologyAudit:
    """Bloqueia STM incompatível ANTES de resolver; não substitui resistência.

    Inclui somente as cargas do patch P1–P4; qualquer outro carregamento
    (peso próprio, ações distribuídas) exige um modelo ampliado e auditado.
    Apenas os apoios verticais de compressão na base são admissíveis neste
    âmbito. O atrito tangencial não é gerado automaticamente.
    """
    if not isfinite(relative_equilibrium_tolerance) or not 0<relative_equilibrium_tolerance<=1e-7:
        raise ValueError('STM: tolerância de equilíbrio inválida.')
    domain=audit_joint_patch_geometry(patch,mesh,pad_index,
                          concrete_edge_tolerance_mm=geometric_tolerance_mm)
    byname={n.name:n for n in nodes}
    if len(byname)!=len(nodes):raise ValueError('STM: nós de topologia duplicados.')
    pad=mesh.pads[pad_index]
    rect=_footprint_xy(pad,mesh.azimuth_deg)
    theta=mesh.azimuth_deg if pad.rotation_deg is None else pad.rotation_deg
    co,si=cos(radians(theta)),sin(radians(theta))
    origin=rect[0]
    tol=geometric_tolerance_mm/1000
    invalid=[]
    for n in nodes:
        if not all(isfinite(float(z)) for z in (n.x_m,n.y_m,n.z_m,n.fx_kN,n.fy_kN,n.fz_kN)):
            raise ValueError('STM: coordenada ou força nodal não finita.')
        dx,dy=n.x_m-origin[0],n.y_m-origin[1]
        u=dx*co+dy*si;v=-dx*si+dy*co
        if not(-tol<=u<=pad.B+tol and -tol<=v<=pad.L+tol and
               -pad.h/2-tol<=n.z_m<=pad.h/2+tol):
            invalid.append(n.name)
    wrong_support=[];horizontal=False
    for s in supports:
        if s.node not in byname:
            wrong_support.append(f'{s.node} (inexistente)');continue
        n=byname[s.node]
        if s.axis in ('x','y'):
            horizontal=True
            wrong_support.append(f'{s.node}/{s.axis} (atrito não documentado)')
        elif s.axis!='z' or s.sense!='positive' or abs(n.z_m+pad.h/2)>tol:
            wrong_support.append(f'{s.node}/{s.axis} (apoio fora da base ou sentido inválido)')
    # Os pontos de introdução P1..P4 devem continuar EXACTAMENTE com os
    # esforços do OpenSees, sem modificar a distribuição e perder torção.
    expected={f'{p["name"]}':p for p in patch['nodes']}
    eqf=np.zeros(3);eqm=np.zeros(3)
    targetf=np.asarray(patch['target_force_kN'],dtype=float)
    targetm=np.asarray(patch['target_moment_kNm'],dtype=float)
    center=np.asarray(patch['center_xyz_m'],dtype=float)
    for n in nodes:
        f=np.array((n.fx_kN,n.fy_kN,n.fz_kN),dtype=float)
        # Check every prescribed point even when its proposed force is zero.
        # Self-equilibrated subsets can disappear without changing the torsor.
        if n.name not in expected:
            if np.any(f):invalid.append(n.name+' (ação não documentada)')
        else:
            p=expected[n.name]
            if np.linalg.norm(np.asarray((n.x_m,n.y_m,n.z_m))-p['xyz_m'],np.inf)>tol:
                invalid.append(n.name+' (ponto de carga deslocado)')
            if np.linalg.norm(f-p['force_kN'],np.inf)>max(1e-7,relative_equilibrium_tolerance*max(1.,np.linalg.norm(p['force_kN'],np.inf))):
                invalid.append(n.name+' (ação de entrada alterada)')
        r=np.array((n.x_m,n.y_m,n.z_m))-center
        eqf+=f;eqm+=np.cross(r,f)
    for name,p in expected.items():
        if name not in byname:invalid.append(name+' (ponto de carga omisso)')
    rf=tuple(map(float,eqf-targetf));rm=tuple(map(float,eqm-targetm))
    bound=max(1e-6,relative_equilibrium_tolerance*max(1.,*(abs(v) for v in (*targetf,*targetm))))
    match=max(*(abs(v) for v in (*rf,*rm)))<=bound
    if domain.status.startswith('PONTOS FORA') or invalid or wrong_support or not match or not members or not supports:
        state='TOPOLOGIA BLOQUEADA — VERIFICAR'
        detail='Pontos fora da sapata, ações 6D incompatíveis ou apoios não justificados.'
    else:
        state='DOMÍNIO GEOMÉTRICO ADMISSÍVEL — RESISTÊNCIA POR VERIFICAR'
        detail='Topologia no prisma nominal, cargas equivalentes conservadas; '
        detail+='equilíbrio axial, nós, ancoragens e resistência ainda não demonstrados.'
    return STMJointTopologyAudit(state,detail,pad_index,rf,rm,tuple(sorted(set(invalid))),
          tuple(sorted(set(wrong_support))),horizontal)
