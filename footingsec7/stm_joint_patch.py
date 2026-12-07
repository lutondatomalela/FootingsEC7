"""Equivalência puramente estática de ações 6D por cargas nodais em secção 3D.

As forças nos quatro pontos da secção NÃO são armaduras, forças em bielas,
nem distribuição de tensões real. Representação de norma mínima, não única.
Não é uma topologia STM ou uma verificação EC2 de ligação.
"""
from __future__ import annotations
from dataclasses import dataclass,asdict
from math import hypot,isfinite
import numpy as np


@dataclass(frozen=True)
class PatchLoadNode:
    name: str
    xyz_m: tuple[float,float,float]
    force_kN: tuple[float,float,float]


@dataclass(frozen=True)
class JointPatch:
    status: str
    center_xyz_m: tuple[float,float,float]
    beam_width_m: float
    beam_height_m: float
    beam_axis_xy: tuple[float,float]
    target_force_kN: tuple[float,float,float]
    target_moment_kNm: tuple[float,float,float]
    nodes: tuple[PatchLoadNode,...]
    residual_force_kN: tuple[float,float,float]
    residual_moment_kNm: tuple[float,float,float]
    detail: str = ('Equivalência estática não única, por mínimo de norma das forças nodais. '
                   'NÃO representa ancoragem, bielas, zonas nodais ou STM resistente.')

    def to_dict(self):return asdict(self)


def equivalent_joint_patch(center_xyz_m, beam_axis_xy, beam_width_m, beam_height_m,
                           force_kN, moment_kNm) -> JointPatch:
    c=np.asarray(center_xyz_m,dtype=float)
    u=np.asarray(beam_axis_xy,dtype=float)
    f=np.asarray(force_kN,dtype=float)
    m=np.asarray(moment_kNm,dtype=float)
    if any(a.shape!=s for a,s in ((c,(3,)),(u,(2,)),(f,(3,)),(m,(3,)))) or not all(np.isfinite(a).all() for a in (c,u,f,m)):
        raise ValueError('STM patch: coordenadas, direção ou ações 6D inválidas.')
    if not all(isfinite(float(v)) and float(v)>0 for v in (beam_width_m,beam_height_m)):
        raise ValueError('STM patch: dimensões transversais inválidas.')
    un=float(np.linalg.norm(u))
    if un<1e-8:raise ValueError('STM patch: eixo de viga degenerado.')
    ux,uy=u/un
    side=np.array([-uy,ux,0.])
    height=np.array([0.,0.,1.])
    corners=np.array([c+sgn_y*float(beam_width_m)/2*side+sgn_z*float(beam_height_m)/2*height
                      for sgn_y,sgn_z in ((-1,-1),(-1,1),(1,-1),(1,1))])
    matrix=np.zeros((6,12))
    for k,r in enumerate(corners-c):
        matrix[:3,k*3:k*3+3]=np.eye(3)
        matrix[3:,k*3:k*3+3]=np.array([[0.,-r[2],r[1]],[r[2],0.,-r[0]],[-r[1],r[0],0.]])
    target=np.concatenate((f,m))
    # A equilibra as 6 componentes; solução de norma mínima, não física.
    singular=np.linalg.svd(matrix,compute_uv=False)
    if singular[-1]<1e-10:raise ValueError('STM patch: geometria incapaz de representar ações 6D.')
    nodal=matrix.T@np.linalg.solve(matrix@matrix.T,target)
    residual=matrix@nodal-target
    tolerance=max(1e-8,1e-9*max(1.,float(np.max(np.abs(target)))))
    if np.max(np.abs(residual))>tolerance:raise ArithmeticError('STM patch: equilíbrio 6D não fechado.')
    loads=tuple(PatchLoadNode(f'P{k+1}',tuple(map(float,corners[k])),
                              tuple(map(float,nodal[3*k:3*k+3]))) for k in range(4))
    return JointPatch('EQUIVALÊNCIA 6D — VERIFICAR',tuple(map(float,c)),float(beam_width_m),
                      float(beam_height_m),(float(ux),float(uy)),tuple(map(float,f)),
                      tuple(map(float,m)),loads,tuple(map(float,residual[:3])),
                      tuple(map(float,residual[3:])))


def prepare_strap_joint_patches(case, mesh, beam_width_m, beam_height_m) -> dict:
    """Usa apenas reações REAIS já calculadas em ELU de uma combinação.

    Não cria barras, apoios, ancoragens, topologia ou estados de aprovação.
    """
    solution=getattr(case,'opensees_3d',None)
    audit=getattr(solution,'joint_transfer_audit',None)
    if getattr(case,'kind',None)!='ELU' or solution is None or not solution.executed:
        raise ValueError('STM patch: requer combinação ELU com OpenSeesPy 3D realmente executado.')
    if audit is None or audit.status!='DIAGNÓSTICO — VERIFICAR' or len(audit.joints)!=2:
        raise ValueError('STM patch: auditoria de transferência nodal completa indisponível.')
    if mesh.beam_line_xy is None or len(mesh.beam_line_xy)!=2:
        raise ValueError('STM patch: eixo da viga não identificado no modelo.')
    a,b=mesh.beam_line_xy
    axis=(b[0]-a[0],b[1]-a[1])
    points={n.tag:n for n in mesh.nodes}
    entries=[]
    for k in (0,1):
        jt=next((j for j in audit.joints if j.pad_index==k),None)
        if jt is None or jt.node_tag not in points:
            raise ValueError('STM patch: sapata ou nó de ligação não identificado.')
        n=points[jt.node_tag]
        patch=equivalent_joint_patch((n.x,n.y,n.z),axis,beam_width_m,beam_height_m,
                                    jt.pad_joint_force_kN,jt.pad_joint_moment_kNm)
        entries.append({'pad_index':k,'pad_name':'Bordo' if k==0 else 'Interior',
                        'action':'pilar + viga sobre placa; referencial XYZ do modelo',
                        'patch':patch.to_dict()})
    payload={'schema':'footingsec7.stm.joint_patch.3d.v1',
            'combination':f'{case.kind} {case.case}/{case.combination}',
            'source':'resultados efetivamente executados pelo OpenSeesPy; ações 6D da ligação',
            'engineering_status':'VERIFICAR — SEM MODELO STM RESISTENTE',
            'limitations':['Cargas nodais equivalentes NÃO são forças nas ancoragens ou bielas.',
                           'Faltam topologia 3D, apoios, nós, áreas resistentes e pormenorização EC2.',
                           'O equilíbrio do patch NÃO valida a segurança da ligação.'],
            'joints':entries}
    # O equilíbrio nodal 6D não garante que os quatro pontos pertençam ao
    # betão da sapata. Auditar a geometria real ANTES de sugerir topologias.
    from dataclasses import asdict
    from .stm_joint_geometry import audit_strap_joint_patches, candidate_joint_stm_template
    payload['mesh_geometry']={
        'pads':[asdict(p) for p in mesh.pads],
        'azimuth_deg':mesh.azimuth_deg,
        'nx':mesh.nx,'ny':mesh.ny,
        'beam_line_xy':mesh.beam_line_xy,
    }
    from .joint_solids import audit_joint_solids
    payload['solid_geometry']=audit_joint_solids(mesh,beam_width_m,beam_height_m)
    payload['physical_domain']=audit_strap_joint_patches(payload,mesh)
    payload['stm_candidate']=candidate_joint_stm_template(payload,mesh)
    return payload
