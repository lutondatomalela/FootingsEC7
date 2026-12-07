"""Auditoria do domínio físico antes de converter cargas 6D em topologia STM.

A secção de quatro pontos da v1.41 representa exclusivamente um torsor
estaticamente equivalente na secção da VIGA (na sua superfície média).
Não é automaticamente uma distribuição de forças admissível no volume da
SAPATA. Uma topologia STM deve permanecer explícita e escolhida pelo engenheiro.

Referencial: XY da malha OpenSees, Z=0 superfície média da placa; a sapata
ocupa [-h/2, +h/2].  As cotas de obra e regiões de apoio precisam de ser
confirmadas separadamente.  Sem aprovação EC2/EC7.
"""
from __future__ import annotations
from dataclasses import dataclass, asdict
from math import cos, sin, radians, isfinite, hypot
import numpy as np
from typing import Any

from .opensees_3d import Mesh3D


@dataclass(frozen=True)
class STMPatchPointReview:
    name: str
    in_plan: bool
    in_thickness: bool
    xy_excess_mm: float
    z_excess_mm: float
    location_xyz_m: tuple[float,float,float]
    z_face_clearance_mm: float = 0.0
    on_external_z_face: bool = False


@dataclass(frozen=True)
class STMJointGeometryReview:
    pad_index: int
    pad_name: str
    status: str
    pad_thickness_mm: float
    beam_height_mm: float
    available_z_min_m: float
    available_z_max_m: float
    points: tuple[STMPatchPointReview,...]
    detail: str
    pending: tuple[str,...] = (
        'Confirmar o volume geométrico real do betão, eventuais desníveis e a posição da viga',
        'Definir superfície de introdução das ações e volumes nodais resistentes',
        'Escolher e justificar a topologia espacial, os apoios e a ancoragem dos tirantes',
        'Verificar EC2 das bielas, dos nós, do confinamento e das armaduras',
    )

    def to_dict(self):
        return asdict(self)


def audit_joint_patch_geometry(patch: dict, mesh: Mesh3D, pad_index: int,
                               *, concrete_edge_tolerance_mm: float = 0.05) -> STMJointGeometryReview:
    """Testa, sem modificar cargas, se os quatro nós P ficam no volume da sapata.

    Tolerância exclusivamente numérica (<=0.5 mm); o recobrimento/apoio real
    não é inferido. A sapata é prismática conforme o modelo ShellMITC4.
    """
    if pad_index not in (0,1) or len(mesh.pads)!=2:
        raise ValueError('STM: índice de sapata inválido.')
    if (not isfinite(concrete_edge_tolerance_mm) or concrete_edge_tolerance_mm<0
        or concrete_edge_tolerance_mm>.5):
        raise ValueError('STM: tolerância geométrica inválida.')
    if not isinstance(patch,dict) or len(patch.get('nodes',[])) != 4:
        raise ValueError('STM: patch 6D tem de conter quatro pontos.')
    # Validar a origem efetiva e a direção da viga, para impedir utilizar
    # patches editados ou transladados sem atualizar o modelo FE.
    joint={n.tag:n for n in mesh.nodes}.get(mesh.centers[pad_index])
    center=np.asarray(patch.get('center_xyz_m'),dtype=float)
    if center.shape!=(3,) or not np.isfinite(center).all() or joint is None or \
        np.linalg.norm(center-np.array((joint.x,joint.y,joint.z)),np.inf)>1e-7:
        raise ValueError('STM: centro do patch não coincide com a ligação real da malha.')
    axis=np.asarray(patch.get('beam_axis_xy'),dtype=float)
    if mesh.beam_line_xy is None or axis.shape!=(2,) or not np.isfinite(axis).all():
        raise ValueError('STM: direção da viga indisponível no patch.')
    a,b=mesh.beam_line_xy
    u=np.asarray((b[0]-a[0],b[1]-a[1]))
    u=u/np.linalg.norm(u)
    if np.linalg.norm(axis-u,np.inf)>1e-7:
        raise ValueError('STM: eixo do patch não coincide com o eixo da viga.')
    target_f=np.asarray(patch.get('target_force_kN'),dtype=float)
    target_m=np.asarray(patch.get('target_moment_kNm'),dtype=float)
    if target_f.shape!=(3,) or target_m.shape!=(3,) or not \
       (np.isfinite(target_f).all() and np.isfinite(target_m).all()):
        raise ValueError('STM: torsor alvo 6D inválido.')
    nodal_f=np.zeros(3)
    nodal_m=np.zeros(3)
    for point in patch['nodes']:
        xyz=np.asarray(point['xyz_m'],dtype=float)
        f=np.asarray(point.get('force_kN'),dtype=float)
        if f.shape!=(3,) or xyz.shape!=(3,) or not np.isfinite(f).all() or not np.isfinite(xyz).all():
            raise ValueError('STM: cargas equivalentes inválidas.')
        nodal_f+=f
        nodal_m+=np.cross(xyz-center,f)
    if max(np.max(np.abs(nodal_f-target_f)),np.max(np.abs(nodal_m-target_m)))>\
         max(1e-6,1e-7*max(1.,np.max(np.abs(target_f)),np.max(np.abs(target_m)))):
        raise ValueError('STM: cargas dos nós não reconstituem o torsor 6D.')
    pad=mesh.pads[pad_index]
    from .opensees_3d import _footprint_xy
    corners=_footprint_xy(pad,mesh.azimuth_deg)
    origin=corners[0]
    angle=mesh.azimuth_deg if pad.rotation_deg is None else pad.rotation_deg
    co,si=cos(radians(angle)),sin(radians(angle))
    xmin,xmax=0.,pad.B
    ymin,ymax=0.,pad.L
    zmin,zmax=-pad.h/2.,pad.h/2.
    tol=concrete_edge_tolerance_mm/1000.
    reviews=[];names=set()
    for item in patch['nodes']:
        if not isinstance(item,dict) or not isinstance(item.get('name'),str):
            raise ValueError('STM: nomes dos pontos inválidos.')
        name=item['name']
        if not name or name in names: raise ValueError('STM: pontos duplicados ou vazios.')
        names.add(name)
        xyz=item.get('xyz_m')
        if not isinstance(xyz,(tuple,list)) or len(xyz)!=3:
            raise ValueError('STM: xyz_m de ponto inválido.')
        x,y,z=map(float,xyz)
        if not all(isfinite(v) for v in (x,y,z)):
            raise ValueError('STM: coordenadas não finitas.')
        dx,dy=x-origin[0],y-origin[1]
        u=dx*co+dy*si
        v=-dx*si+dy*co
        du=max(xmin-u,0.,u-xmax)
        dv=max(ymin-v,0.,v-ymax)
        xyex=hypot(du,dv)
        zex=max(zmin-z,0.,z-zmax)
        z_clear=max(0.,1000.*min(z-zmin,zmax-z))
        at_z_face=zex<=tol and z_clear<=max(.05,concrete_edge_tolerance_mm)
        reviews.append(STMPatchPointReview(name,xyex<=tol,zex<=tol,
              1000*xyex,1000*zex,(x,y,z),z_clear,at_z_face))
    outside=[p for p in reviews if not(p.in_plan and p.in_thickness)]
    beam_h=patch.get('beam_height_m')
    if beam_h is None: raise ValueError('STM: altura da viga em falta no patch.')
    beam_h=float(beam_h)
    if not isfinite(beam_h) or beam_h<=0:
        raise ValueError('STM: altura da viga inválida.')
    state=('PONTOS FORA DO BETÃO — NÃO CONVERTER EM STM' if outside else
           'GEOMETRIA COMPATÍVEL — TOPOLOGIA E RESISTÊNCIA PENDENTES')
    surface=sum(p.on_external_z_face for p in reviews)
    detail=(f'{len(outside)}/4 pontos fora do volume prismático nominal da sapata; '
            'a equivalência 6D é apenas matemática.' if outside else
            f'Pontos dentro do prisma nominal; {surface}/4 nas faces Z exteriores. '
            'Não representam nós de ancoragem com recobrimento, nem provam '
            'trajetória resistente ou admissibilidade da introdução das cargas.')
    return STMJointGeometryReview(pad_index,pad.name,state,
        1000*pad.h,1000*beam_h,zmin,zmax,tuple(reviews),detail)


def audit_strap_joint_patches(patches: dict,mesh: Mesh3D) -> dict:
    """Acrescenta auditoria física ao export existente; preserva cargas originais."""
    if patches.get('schema') != 'footingsec7.stm.joint_patch.3d.v1' or len(patches.get('joints',[]))!=2:
        raise ValueError('STM: dados 6D incompletos ou esquema inválido.')
    audits=[]
    for idx in (0,1):
        matches=[j for j in patches['joints'] if j.get('pad_index')==idx]
        if len(matches)!=1:raise ValueError('STM: sapata ausente/duplicada na exportação.')
        reviews=audit_joint_patch_geometry(matches[0]['patch'],mesh,idx)
        audits.append(reviews.to_dict())
    blocked=any(a['status'].startswith('PONTOS FORA') for a in audits)
    return {'schema':'footingsec7.stm.physical_domain.v1',
        'combination':patches['combination'],
        'status':('BLOQUEADO — GEOMETRIA FÍSICA INCOMPATÍVEL' if blocked
                  else 'GEOMETRIA COMPATÍVEL — STM A DEFINIR'),
        'audits':audits,
        'safe_to_reuse_patch_as_stm_load_nodes':not blocked,
        'safe_to_use_as_reinforcement_anchorage_nodes':False,
        'interpretation':(
          'Mesmo com geometria compatível, as forças equivalentes P1–P4 NÃO são '
          'forças reais nas bielas ou nas armaduras. Um STM requer topologia '
          'e áreas nodais justificadas pelo projetista.'),
    }


def candidate_joint_stm_template(patches: dict, mesh: Mesh3D) -> dict:
    """Gera apenas um ESQUELETO editável, sem inventar escoras, apoios ou resistência.

    Em ligação geometricamente incompatível, não transporta pontos P ao modelo
    resistente: força a correção da secção de transferência previamente.
    """
    review=audit_strap_joint_patches(patches,mesh)
    drafts=[]
    for idx,entry in enumerate(patches['joints']):
        admissible=review['audits'][idx]['status'].startswith('GEOMETRIA COMPATÍVEL')
        source=entry['patch']['nodes'] if admissible else []
        drafts.append({'pad_index':idx,'pad_name':entry['pad_name'],
            'domain':review['audits'][idx],
            'dimension':3,
            'nodes':[{'name':p['name'],
                 'x_m':p['xyz_m'][0],'y_m':p['xyz_m'][1],'z_m':p['xyz_m'][2],
                 'fx_kN':p['force_kN'][0],'fy_kN':p['force_kN'][1],
                 'fz_kN':p['force_kN'][2]} for p in source],
            'members':[], 'supports':[],
            'status':'POR DEFINIR — SEM STM DIMENSIONÁVEL',
            'instructions':('Corrigir primeiro a geometria da interface e definir nova transferência 6D.'
               if not admissible else 'Definir os nós de distribuição, bielas, tirantes e apoios '
                   'dentro do volume resistente; testar estabilidade e nós EC2.')})
    return {'schema':'footingsec7.stm.joint_candidate.v1','source_combination':patches['combination'],
            'engineering_status':'SEM DIMENSIONAMENTO STM — VERIFICAR',
            'overall_geometry':review,'drafts':drafts}
