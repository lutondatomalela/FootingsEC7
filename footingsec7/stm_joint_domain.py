"""Triagem cinemática das ações 6D para decidir se um STM PLANO é defensável.

NÃO converte automaticamente um conjunto tridimensional de forças e momentos
em escoras/tirantes. Só compara componentes fora do plano longitudinal x-z.
A falta de componentes fora do plano NÃO valida a topologia, os nós, o campo
tridimensional de tensões nem a redistribuição da força.
"""
from __future__ import annotations
from dataclasses import dataclass
from math import hypot,isfinite

from .opensees_3d import Mesh3D
from .joint_transfer import JointTransferAudit


@dataclass(frozen=True)
class JointSTMDomainReview:
    pad_index: int
    status: str
    detail: str
    normal_shear_kN: float
    beam_axial_kN: float
    vertical_shear_kN: float
    out_of_plane_bending_kNm: float
    beam_torsion_kNm: float
    in_plane_bending_kNm: float
    outside_force_fraction: float
    outside_moment_fraction: float
    relative_limit: float


def review_joint_stm_domain(mesh:Mesh3D, audit:JointTransferAudit,
                            *, relative_limit:float=0.01,
                            absolute_force_kN:float=0.1,
                            absolute_moment_kNm:float=0.1) -> tuple[JointSTMDomainReview,...]:
    """Mostra componentes excluídas da redução 3D -> 2D do modelo da viga.

    Rotação em XY tratada explicitamente. Limiar relativo é apenas opção de
    rastreio do engenheiro (1% por defeito), NÃO limite regulamentar.
    """
    vals=(relative_limit,absolute_force_kN,absolute_moment_kNm)
    if not all(isfinite(float(v)) for v in vals) or not 0<relative_limit<.25 or min(vals[1:])<0:
        raise ValueError('STM: tolerâncias de triagem inválidas.')
    if mesh.beam_line_xy is None or len(mesh.beam_line_xy)!=2 or audit.status!='DIAGNÓSTICO — VERIFICAR' or len(audit.joints)!=2:
        raise ValueError('STM: geometria 3D ou auditoria nodal não disponível.')
    p,q=mesh.beam_line_xy
    dx=q[0]-p[0];dy=q[1]-p[1];d=hypot(dx,dy)
    if d<=1e-8:raise ValueError('STM: eixo da viga degenerado.')
    ux,uy=dx/d,dy/d
    output=[]
    for k in range(2):
        joint=next((j for j in audit.joints if j.pad_index==k),None)
        if joint is None:raise ValueError('STM: ligação em falta.')
        fx,fy,fz=joint.beam_resisting_force_kN
        mx,my,mz=joint.beam_resisting_moment_kNm
        if not all(isfinite(float(v)) for v in (fx,fy,fz,mx,my,mz)):
            raise ValueError('STM: resultantes de ligação não finitas.')
        longitudinal=ux*fx+uy*fy
        transversal=-uy*fx+ux*fy
        torsion=ux*mx+uy*my
        flexure=-uy*mx+ux*my
        # Momento vertical Mz causa flexão fora do plano longitudinal xz.
        fref=max(1.,hypot(fx,fy),abs(fz))
        mref=max(1.,hypot(mx,my),abs(mz))
        ffrac=abs(transversal)/fref
        mfrac=max(abs(torsion),abs(mz))/mref
        outside=(abs(transversal)>max(absolute_force_kN,relative_limit*fref)
                 or max(abs(torsion),abs(mz))>max(absolute_moment_kNm,relative_limit*mref))
        status=('REDUÇÃO 2D NÃO JUSTIFICADA — VERIFICAR' if outside else
                'REDUÇÃO 2D POSSÍVEL — TOPOLOGIA PENDENTE')
        note=('Ações fora do plano longitudinal relevantes: exigir STM espacial '
              'ou decomposição 3D fundamentada.' if outside else
              'Componentes fora do plano abaixo da tolerância de TRIAGEM; '
              'a geometria resistente e os nós ainda não estão definidos.')
        output.append(JointSTMDomainReview(k,status,
                 note+' Não existe modelo de escoras e tirantes gerado/validado automaticamente.',
                 transversal,longitudinal,fz,mz,torsion,flexure,ffrac,mfrac,relative_limit))
    return tuple(output)
