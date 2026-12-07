"""Triagem resistente de faces nodais de um STM 3D EXPLÍCITO — EC2 §6.5.

NÃO dimensiona ligações: exige áreas EFETIVAS, normals e topologia introduzidas
pelo projetista. Verifica apenas a compressão média em faces nodais declaradas,
com as resistências de referência EC2 §6.5.4(4), sem bonificações de confinamento.
Não verifica fendilhação, espalhamento de tensões, ancoragens ou compatibilidade.

Unidades: m, m², kN, MPa. Uma face com força não normal ou uma face em falta
invalida a verificação nodal; nunca converte ausência de dados em aprovação.
"""
from __future__ import annotations
from dataclasses import dataclass, asdict
from math import isfinite
from typing import Literal
import numpy as np
from .stm_spatial import STMNode3D, STMMember3D, STMSupport3D, STMSpatialResult
from .data import Materials


@dataclass(frozen=True)
class STMCompressionFace:
    name: str
    source: Literal['strut', 'support', 'load']
    effective_area_m2: float
    outward_normal_xyz: tuple[float,float,float]
    member: str | None = None
    axis: str | None = None


@dataclass(frozen=True)
class STMNodeZone:
    node: str
    kind: Literal['CCC', 'CCT', 'CTT']
    faces: tuple[STMCompressionFace,...]


@dataclass(frozen=True)
class STMFaceScreen:
    name: str
    source: str
    force_kN: float | None
    effective_area_m2: float
    sigma_MPa: float | None
    reference_MPa: float
    ratio: float | None
    alignment: float | None
    state: str
    reason: str


@dataclass(frozen=True)
class STMNodeStrengthScreen:
    node: str
    kind: str
    derived_kind: str
    reference_MPa: float
    faces: tuple[STMFaceScreen,...]
    missing_sources: tuple[str,...]
    state: str
    explanation: str


@dataclass(frozen=True)
class STMStrengthReview:
    status: str
    nu_prime: float
    fcd_MPa: float
    zones: tuple[STMNodeStrengthScreen,...]
    unreviewed_nodes: tuple[str,...]
    notes: tuple[str,...] = (
        'Triagem de tensão média EC2 §6.5.4(4) apenas em faces definidas pelo projetista.',
        'Áreas nodais e orientação de faces não são deduzidas do OpenSeesPy.',
        'Não verifica regiões D completas, ancoragem de tirantes, confinamento, fissuração e EC7.',
        'Valores k1/k2/k3 e nu_prime requerem confirmação face ao Anexo Nacional aplicável.',
        'Nunca constitui aprovação global da ligação ou do conjunto de fundações.',
    )

    def to_dict(self):
        return asdict(self)


def _number(x, label: str, *, positive: bool = False) -> float:
    try:
        v=float(x)
    except (ValueError,TypeError,OverflowError) as e:
        raise ValueError(f'STM EC2: {label} deve ser numérico.') from e
    if not isfinite(v) or (positive and v<=0):
        raise ValueError(f'STM EC2: {label} deve ser finito'+(' e positivo' if positive else '')+'.')
    return v


def parse_nodal_zones(data: list[dict]) -> tuple[STMNodeZone,...]:
    if not isinstance(data,list):raise ValueError('STM EC2: nodal_zones deve ser lista.')
    try:
        out=[]
        for z in data:
            faces=tuple(STMCompressionFace(
                name=f['name'],source=f['source'],effective_area_m2=f['effective_area_m2'],
                outward_normal_xyz=tuple(f['outward_normal_xyz']),
                member=f.get('member'),axis=f.get('axis')) for f in z['faces'])
            out.append(STMNodeZone(node=z['node'],kind=z['kind'],faces=faces))
        return tuple(out)
    except (KeyError,TypeError) as e:
        raise ValueError('STM EC2: definição de zona ou face incompleta.') from e


def screen_nodal_faces(nodes: tuple[STMNode3D,...], members: tuple[STMMember3D,...],
                       supports: tuple[STMSupport3D,...], materials: Materials,
                       solution: STMSpatialResult, zones: tuple[STMNodeZone,...], *,
                       coefficients: dict | None=None, alignment_min: float=.995) -> STMStrengthReview:
    """Avalia APENAS faces de compressão de zonas nodais explicitadas no STM.

    compression_vector da barra = força axial vezes direção de a->b no nó a,
    e o oposto no nó b. A normal da face aponta para FORA do volume nodal.
    Uma força compressiva aplicada à face aponta na direção -normal.
    """
    if solution.status != 'EQUILÍBRIO ESTÁTICO 3D — VERIFICAR':
        raise ValueError('STM EC2: requer solução reticulada 3D equilibrada.')
    if not isfinite(alignment_min) or not(.9<=alignment_min<=1):
        raise ValueError('STM EC2: tolerância angular inválida.')
    fck=_number(materials.fck,'fck',positive=True)
    if not(12<=fck<=50):
        raise ValueError('STM EC2: triagem limitada a betões com 12 ≤ fck ≤ 50 MPa.')
    fcd=_number(materials.alpha_cc,'alpha_cc',positive=True)*fck/_number(materials.gamma_c,'gamma_c',positive=True)
    coefficients = {} if coefficients is None else coefficients
    if not isinstance(coefficients,dict):raise ValueError('STM EC2: coeficientes inválidos.')
    nu=_number(coefficients.get('nu_prime',1.-fck/250.),'nu_prime',positive=True)
    ks={k:_number(coefficients.get(k, v),k,positive=True) for k,v in (('CCC',1.),('CCT',.85),('CTT',.75))}
    if nu>1. or any(v>1. for v in ks.values()):
        raise ValueError('STM EC2: parâmetros fora do âmbito conservador (sem bonificação).')
    names={n.name:n for n in nodes}
    if len(names)!=len(nodes):raise ValueError('STM EC2: nós duplicados.')
    bars={m.name:m for m in members}
    forces={m.name:r.force_kN for m,r in zip(members,solution.members)}
    if len(solution.members)!=len(members) or any(r.name!=m.name for m,r in zip(members,solution.members)):
        raise ValueError('STM EC2: forças resolvidas incompatíveis com o modelo.')
    reactions={(n,axis):v for n,axis,v in solution.support_reactions}
    if len(reactions)!=len(solution.support_reactions):raise ValueError('STM EC2: reações duplicadas.')
    node_names=[z.node for z in zones]
    if len(node_names)!=len(set(node_names)):raise ValueError('STM EC2: zona nodal duplicada.')
    if any(z.node not in names for z in zones):raise ValueError('STM EC2: nó inexistente.')
    axes={'x':0,'y':1,'z':2}
    screens=[]
    for zone in zones:
        if zone.kind not in ks:raise ValueError('STM EC2: nó deve ser CCC, CCT ou CTT.')
        node=names[zone.node]
        here=np.array([node.x_m,node.y_m,node.z_m],dtype=float)
        incident=[m for m in members if zone.node in (m.a,m.b)]
        active_ties=[]
        for m in incident:
            if m.kind=='tie' and forces[m.name]>1e-8:
                other=names[m.b if m.a==zone.node else m.a]
                d=np.array([other.x_m,other.y_m,other.z_m],dtype=float)-here
                d/=np.linalg.norm(d)
                if not any(abs(float(np.dot(d,u)))>.999999 for u in active_ties):
                    active_ties.append(d)
        derived='CCC' if not active_ties else 'CCT' if len(active_ties)==1 else 'CTT'
        required={('strut',m.name) for m in incident if m.kind=='strut' and forces[m.name]<-1e-8}
        if (node.fx_kN**2+node.fy_kN**2+node.fz_kN**2)**.5>1e-8:required.add(('load',''))
        for s in supports:
            if s.node==zone.node and reactions.get((s.node,s.axis),0.)!=0:required.add(('support',s.axis))
        covered=set(); faces=[]; face_names=set(); used_sources=set()
        for face in zone.faces:
            if not isinstance(face.name,str) or not face.name.strip() or face.name in face_names:
                raise ValueError('STM EC2: faces com nomes vazios/duplicados.')
            face_names.add(face.name)
            area=_number(face.effective_area_m2,'área efetiva',positive=True)
            normal=np.asarray(face.outward_normal_xyz,dtype=float)
            if normal.shape!=(3,) or not np.isfinite(normal).all() or np.linalg.norm(normal)<1e-9:
                raise ValueError('STM EC2: normal de face inválida.')
            normal=normal/np.linalg.norm(normal)
            source='';vector=None
            if face.source=='strut':
                if face.member not in bars:raise ValueError('STM EC2: escora referida não existe.')
                m=bars[face.member]
                if zone.node not in (m.a,m.b) or m.kind!='strut':
                    raise ValueError('STM EC2: referência a barra não incidente ou não comprimida.')
                f=forces[m.name]
                if f<-1e-8:
                    a=names[m.a]; b=names[m.b]
                    d=np.array([b.x_m-a.x_m,b.y_m-a.y_m,b.z_m-a.z_m],dtype=float)
                    d/=np.linalg.norm(d)
                    vector=f*d if zone.node==m.a else -f*d
                source=f'escora:{m.name}'
                covered.add(('strut',m.name))
            elif face.source=='support':
                if face.axis not in axes or (zone.node,face.axis) not in reactions:
                    raise ValueError('STM EC2: apoio da face inexistente.')
                vector=np.zeros(3);vector[axes[face.axis]]=reactions[(zone.node,face.axis)]
                source=f'apoio:{face.axis}';covered.add(('support',face.axis))
            elif face.source=='load':
                if face.member or face.axis:raise ValueError('STM EC2: face de carga com referência inválida.')
                vector=np.array((node.fx_kN,node.fy_kN,node.fz_kN),dtype=float)
                source='carga nodal';covered.add(('load',''))
            else:raise ValueError('STM EC2: tipo de face inválido.')
            source_key=({'strut':('strut',face.member),'support':('support',face.axis),'load':('load','')})[face.source]
            if source_key in used_sources:
                raise ValueError('STM EC2: mesma ação comprimida declarada em várias faces.')
            used_sources.add(source_key)
            reference=ks[zone.kind]*nu*fcd
            if vector is None or np.linalg.norm(vector)<1e-8:
                faces.append(STMFaceScreen(face.name,source,None,area,None,reference,None,None,
                     'NÃO APLICÁVEL — VERIFICAR','Sem força de compressão efetiva nesta face.'))
                continue
            force=float(np.linalg.norm(vector))
            alignment=float(np.dot(vector/force,-normal))
            if alignment<alignment_min:
                faces.append(STMFaceScreen(face.name,source,force,area,None,reference,None,alignment,
                    'BLOQUEADA — VERIFICAR','Direção da força incompatível com a normal; há esforço tangencial/tração.'))
            else:
                sigma=force/(1000*area);ratio=sigma/reference
                state=('ACIMA DA REFERÊNCIA — VERIFICAR' if ratio>1+1e-10 else 'ABAIXO DA REFERÊNCIA — VERIFICAR')
                faces.append(STMFaceScreen(face.name,source,force,area,sigma,reference,ratio,alignment,state,
                    'Tensão média numa face declarada; área e distribuição devem ser justificadas.'))
        missing=tuple(sorted(f'{typ}:{name}' for typ,name in (required-covered)))
        if zone.kind!=derived:
            state='TIPO NODAL INCOMPATÍVEL — VERIFICAR'
            explanation=f'Tipo declarado {zone.kind}; incidência de tirantes ativos corresponde a {derived}.'
        elif missing or not faces:
            state='DADOS INCOMPLETOS — VERIFICAR'
            explanation='Faltam faces para solicitações comprimidas/cargas/apoios.'
        elif any(f.state.startswith('BLOQUEADA') or f.state.startswith('NÃO APLICÁVEL') for f in faces):
            state='FACES NÃO ADMISSÍVEIS — VERIFICAR';explanation='Direção/solicitação inconsistente com compressão normal.'
        elif any(f.ratio is not None and f.ratio>1+1e-10 for f in faces):
            state='REFERÊNCIA EC2 ULTRAPASSADA — VERIFICAR';explanation='Tensão média superior ao valor de referência para o tipo nodal.'
        else:
            state='TRIAGEM DE COMPRESSÃO SATISFEITA — VERIFICAR'
            explanation='Faces declaradas satisfazem a triagem de tensão média; outras verificações continuam pendentes.'
        screens.append(STMNodeStrengthScreen(zone.node,zone.kind,derived,ks[zone.kind]*nu*fcd,tuple(faces),missing,state,explanation))
    unreviewed=tuple(sorted(set(names)-set(node_names)))
    if not zones or unreviewed or any(z.state!='TRIAGEM DE COMPRESSÃO SATISFEITA — VERIFICAR' for z in screens):
        status='AUDITORIA EC2 INCOMPLETA/DESFAVORÁVEL — VERIFICAR'
    else:
        status='TRIAGENS DE COMPRESSÃO SATISFEITAS — RESISTÊNCIA NÃO DEMONSTRADA'
    return STMStrengthReview(status,nu,fcd,tuple(screens),unreviewed)
