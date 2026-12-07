"""Auditoria e pré-dimensionamento EC2 a partir de esforços de viga MEF 3D.

UNIDADES: força kN, momento kNm, secções/recobrimentos m.
LocalForce OpenSees = (N,Vy,Vz,T,My,Mz) em i e j. Para vecxz=Z
(viga horizontal) a flexão vertical é My e o corte vertical Vz.

Uma análise ELS NUNCA fornece a verificação STR ELU. Os cálculos abaixo
NÃO cobrem N-M, flexão desviada, torção, regiões D, ancoragens, interfaces,
compatibilidade da fissuração, nem dimensionamento das sapatas. Mesmo um
caso ELU executado devolve apenas PROPOSTA/VERIFICAR, não um OK de projeto.
"""
from __future__ import annotations

from dataclasses import dataclass, asdict
from math import isfinite
from typing import Sequence

from .beam_design import FaceReinforcement, ShearReinforcement, _flexural_face, _shear_design
from .data import Materials
from .opensees_3d import OpenSees3DResult


@dataclass(frozen=True)
class Beam3DEnvelope:
    axial_kN: float
    shear_y_kN: float
    shear_z_kN: float
    torsion_kNm: float
    bending_y_kNm: float
    bending_z_kNm: float
    element_count: int
    critical_elements: tuple[tuple[str, int], ...]


@dataclass(frozen=True)
class Beam3DEC2Review:
    status: str
    detail: str
    combination: str
    envelope: Beam3DEnvelope | None = None
    bottom: FaceReinforcement | None = None
    top: FaceReinforcement | None = None
    shear: ShearReinforcement | None = None
    d_mm: float | None = None
    pending_checks: tuple[str, ...] = ()

    def to_dict(self)->dict:
        return asdict(self)


def beam_3d_envelope(forces:Sequence[tuple[int,tuple[float,...]]])->Beam3DEnvelope:
    """Extrai seis máximos por valor absoluto, sem confundir eixos ou unidades."""
    if not forces:
        raise ValueError('MEF EC2: não existem esforços locais de viga.')
    keys=('axial_kN','shear_y_kN','shear_z_kN','torsion_kNm',
          'bending_y_kNm','bending_z_kNm')
    peaks=[0.]*6
    critical=[0]*6
    seen=set()
    for tag, vec in forces:
        if type(tag)!=int or tag<=0 or tag in seen:
            raise ValueError('MEF EC2: etiquetas de elementos inválidas/duplicadas.')
        seen.add(tag)
        if len(vec)!=12 or not all(isfinite(float(x)) for x in vec):
            raise ValueError(f'MEF EC2: localForce inválido no elemento {tag}.')
        for i in range(6):
            peak=max(abs(float(vec[i])),abs(float(vec[i+6])))
            if peak>=peaks[i]:
                peaks[i]=peak
                critical[i]=tag
    return Beam3DEnvelope(*peaks,len(seen),tuple(zip(keys,critical)))


def review_beam_3d_ec2(result:OpenSees3DResult,*,combination:str,
                        beam_b_m:float,beam_h_m:float,cover_m:float,
                        materials:Materials)->Beam3DEC2Review:
    """Converte esforços num pré-dimensionamento conservador onde o domínio o permite.

    Só solicita EC2 com combinações ELU. A face superior e a inferior recebem
    o máximo absoluto de My (armadura simétrica CONSERVADORA); não se atribui
    sinal de momento a uma face sem reconciliação de eixos da secção.
    """
    base_pending=('Punçoamento/flexão/corte de ambas as sapatas',
                  'Ligações viga–sapata, escoras/tirantes e amarrações',
                  'Torção e interação N–M, se aplicáveis',
                  'ELS fendilhação, deformação e durabilidade',
                  'Validação de malha, parâmetros e modelo do terreno',
                  'EC7 GEO/EQU/ELS independentes')
    if not isinstance(combination,str) or not combination.strip():
        raise ValueError('MEF EC2: identificação da combinação obrigatória.')
    if not all(isfinite(float(x)) for x in (beam_b_m,beam_h_m,cover_m)) or min(beam_b_m,beam_h_m)<=0 or cover_m<0:
        raise ValueError('MEF EC2: dimensões ou recobrimento inválidos.')
    if not combination.upper().startswith('ELU'):
        return Beam3DEC2Review('NÃO APLICÁVEL',
            'Esforços ELS não podem ser usados como valores de cálculo ELU para dimensionamento STR.',
            combination,pending_checks=base_pending)
    if not result.executed or result.status!='EXECUTADO — VERIFICAR':
        return Beam3DEC2Review('NÃO CALCULADO',
            f'Sem análise 3D executada e auditada: {result.status}.',
            combination,pending_checks=base_pending)
    try:
        env=beam_3d_envelope(result.beam_forces_local)
    except ValueError as exc:
        return Beam3DEC2Review('NÃO CALCULADO',str(exc),combination,
                               pending_checks=base_pending)
    d=(beam_h_m-cover_m)*1000.-10.-16.  # envelope de Ø estribo 10 + Ølong 32/2
    if d<=0 or not isfinite(d):
        raise ValueError('MEF EC2: altura útil não positiva.')
    bw=beam_b_m*1000.
    # Componentes de esforços que o pré-dimensionamento uniaxial não resolve.
    # Não lhes atribuir automaticamente um resultado de segurança.
    force_tol=max(.1,.001*max(1.,env.shear_z_kN))
    moment_tol=max(.1,.001*max(1.,env.bending_y_kNm))
    excluded=[]
    if env.axial_kN>force_tol:
        excluded.append(f'N={env.axial_kN:.3f} kN (interação N–M)')
    if env.shear_y_kN>force_tol or env.bending_z_kNm>moment_tol:
        excluded.append('flexão/corte transversal da viga (eixo local z)')
    if env.torsion_kNm>moment_tol:
        excluded.append(f'torção T={env.torsion_kNm:.3f} kNm')
    # Proposta conservadora: mesmos varões topo e fundo para o maior |My|.
    lower=_flexural_face('inferior — envolvente |My|',env.bending_y_kNm,
                         materials,bw,d,cover_m*1000.)
    upper=_flexural_face('superior — envolvente |My|',env.bending_y_kNm,
                         materials,bw,d,cover_m*1000.)
    aslong=min(lower.as_provided_mm2,upper.as_provided_mm2)
    shear=_shear_design(env.shear_z_kN,materials,bw,d,aslong)
    if excluded:
        status='FORA DO DOMÍNIO'
        detail='Existe solicitação 3D não coberta pelo dimensionamento uniaxial: '+ '; '.join(excluded)+'.'
    elif not (lower.feasible and upper.feasible and shear.feasible):
        status='REVER SECÇÃO'
        detail='A proposta de armadura uniaxial não satisfaz pelo menos um critério preliminar.'
    else:
        status='PROPOSTA — VERIFICAR'
        detail='Armaduras preliminares simétricas para o máximo |My|; restantes verificações obrigatórias pendentes.'
    return Beam3DEC2Review(status,detail,combination,env,lower,upper,shear,d,base_pending)
