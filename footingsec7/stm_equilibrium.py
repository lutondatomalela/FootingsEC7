"""Motor de equilíbrio para modelos 2D de escoras e tirantes definidos PELO ENGENHEIRO.

NP EN 1992-1-1, §6.5: núcleo ESTÁTICO para modelos explícitos. Não determina
automaticamente a topologia resistente nem verifica nós, bielas fendilhadas,
zonas de ancoragem ou pormenorização. NUNCA devolve aprovação EC2.

Unidades: geometria m; cargas e forças kN; aço mm²; tensão MPa.
Modelo de barras articuladas 2D: forças axiais e apoios pontuais. Não inclui
momentos nodais nem corte transversal; o engenheiro tem de decompor as ações
num sistema de forças estaticamente equivalente e fisicamente justificável.
"""
from __future__ import annotations

from dataclasses import asdict, dataclass
from math import hypot, isfinite
from typing import Literal

import numpy as np
from scipy.optimize import linprog

from .data import Materials


@dataclass(frozen=True)
class STMNode:
    name: str
    x_m: float
    z_m: float
    fx_kN: float = 0.
    fz_kN: float = 0.


@dataclass(frozen=True)
class STMMember:
    name: str
    a: str
    b: str
    kind: Literal['strut','tie','reversible']
    effective_width_m: float | None = None
    effective_thickness_m: float | None = None
    steel_provided_mm2: float | None = None


@dataclass(frozen=True)
class STMSupport:
    node: str
    axis: Literal['x','z']
    sense: Literal['any','positive','negative'] = 'any'


@dataclass(frozen=True)
class STMMemberResult:
    name: str
    kind: str
    force_kN: float   # tensão positiva
    length_m: float
    as_required_mm2: float | None
    as_provided_mm2: float | None
    sigma_compression_MPa: float | None
    sigma_reference_MPa: float | None
    capacity_screen_ratio: float | None


@dataclass(frozen=True)
class STMResult:
    status: str
    detail: str
    members: tuple[STMMemberResult, ...] = ()
    support_reactions: tuple[tuple[str,str,float], ...] = ()
    max_residual_kN: float | None = None
    fx_balance_kN: float | None = None
    fz_balance_kN: float | None = None
    moment_balance_kNm: float | None = None
    pending: tuple[str,...] = (
        'Topologia resistente e hipóteses escolhidas pelo projetista',
        'Representação 3D e transformação das ações 6D',
        'Larguras efetivas, resistências das bielas e nós comprimidos EC2 §6.5',
        'Ancoragens, cintagem, fendilhação e pormenorização EC2 §8',
        'Validação da compatibilidade de deslocamentos e das regiões D reais',
    )

    def to_dict(self)->dict:
        return asdict(self)


def _finite_positive(value, desc):
    if value is None or not isfinite(float(value)) or value<=0:
        raise ValueError('STM: '+desc+' deve ser positivo e finito.')
    return float(value)


def solve_stm_2d(nodes:tuple[STMNode,...], members:tuple[STMMember,...],
                 supports:tuple[STMSupport,...], materials:Materials) -> STMResult:
    """Equilíbrio matricial, com sinais strut<=0 e tie>=0.

    Em modelos hiperestáticos usa programação linear para escolher UMA solução
    de forças que satisfaça equilíbrio e restrições unilaterais. Não é cálculo
    de rigidez, não garante redistribuição, capacidade de nós ou resistência.
    """
    if len(nodes)<3 or len(members)<2 or len(supports)<2:
        raise ValueError('STM: modelo insuficiente (nós, barras ou apoios).')
    names=[n.name for n in nodes]
    if len(set(names))!=len(names) or any(not isinstance(x,str) or not x.strip() for x in names):
        raise ValueError('STM: identificadores de nós vazios ou duplicados.')
    for n in nodes:
        if not all(isfinite(float(v)) for v in (n.x_m,n.z_m,n.fx_kN,n.fz_kN)):
            raise ValueError('STM: coordenadas/ações não finitas.')
    members_names=[m.name for m in members]
    if len(set(members_names))!=len(members_names) or any(not x for x in members_names):
        raise ValueError('STM: barras duplicadas ou sem identificação.')
    i_by_name={n.name:i for i,n in enumerate(nodes)}
    b=np.zeros(2*len(nodes),dtype=float)
    for i,n in enumerate(nodes):
        b[2*i]=-n.fx_kN
        b[2*i+1]=-n.fz_kN
    nc=len(members)+len(supports)
    a=np.zeros((2*len(nodes),nc),dtype=float)
    bounds=[]
    costs=[]
    lengths=[]
    seen_edges=set()
    for j,m in enumerate(members):
        if m.a not in i_by_name or m.b not in i_by_name or m.a==m.b:
            raise ValueError('STM: conectividade de barra inválida.')
        edge=frozenset((m.a,m.b))
        if edge in seen_edges:raise ValueError('STM: barras duplicadas entre os mesmos nós.')
        seen_edges.add(edge)
        if m.kind=='tie' and (m.effective_width_m is not None or m.effective_thickness_m is not None):
            raise ValueError('STM: dimensões de biela fornecidas a tirante.')
        if m.kind!='tie' and m.steel_provided_mm2 is not None:
            raise ValueError('STM: aço de tirante fornecido a biela.')
        if m.kind not in ('strut','tie','reversible'):
            raise ValueError('STM: classificação da barra inválida.')
        u,v=nodes[i_by_name[m.a]],nodes[i_by_name[m.b]]
        dx=v.x_m-u.x_m;dz=v.z_m-u.z_m
        d=hypot(dx,dz)
        if d<=1e-8:raise ValueError('STM: barra de comprimento nulo.')
        ux,uz=dx/d,dz/d
        p,q=i_by_name[m.a],i_by_name[m.b]
        a[2*p,j]=ux;a[2*p+1,j]=uz
        a[2*q,j]=-ux;a[2*q+1,j]=-uz
        bounds.append((None,0.) if m.kind=='strut' else ((0.,None) if m.kind=='tie' else (None,None)))
        # minimiza volume axial indicativo: para escoras, custo negativo por compressão;
        # evita custo de módulos em variáveis livres, pelo que 'reversible' só é
        # permitido em sistemas estaticamente determinados (ver abaixo).
        costs.append(-d if m.kind=='strut' else d if m.kind=='tie' else 0.)
        lengths.append(d)
    seen_support=set()
    for k,s in enumerate(supports):
        if s.node not in i_by_name or s.axis not in ('x','z') or s.sense not in ('any','positive','negative'):
            raise ValueError('STM: apoio ou sentido inválido.')
        key=(s.node,s.axis)
        if key in seen_support:raise ValueError('STM: restrição de apoio duplicada.')
        seen_support.add(key)
        a[2*i_by_name[s.node]+(s.axis=='z'),len(members)+k]=1.
        bounds.append((0.,None) if s.sense=='positive' else (None,0.) if s.sense=='negative' else (None,None))
        costs.append(0.)
    # Barres reversíveis em sistema indeterminado não possuem objetivo único.
    rank=np.linalg.matrix_rank(a,tol=1e-10)
    if any(m.kind=='reversible' for m in members) and rank<nc:
        return STMResult('NÃO RESOLVIDO — VERIFICAR',
             'Barras reversíveis em sistema redundante: solução não única sem critério de seleção de esforços.')
    try:
        solution=linprog(np.array(costs),A_eq=a,b_eq=b,bounds=bounds,
                         method='highs',options={'dual_feasibility_tolerance':1e-8,
                                                 'primal_feasibility_tolerance':1e-8})
    except Exception as exc:
        return STMResult('NÃO RESOLVIDO — VERIFICAR',f'Otimizador indisponível: {exc}')
    if not solution.success or solution.x is None:
        return STMResult('EQUILÍBRIO IMPOSSÍVEL — VERIFICAR',
            'A topologia, as restrições de sinais e os apoios não equilibram as ações: '
            + str(solution.message))
    result=np.asarray(solution.x,dtype=float)
    resid=a@result-b
    scale=max(1.,float(np.max(np.abs(b))))
    residual=float(np.max(np.abs(resid)))
    if not np.all(np.isfinite(result)) or residual>max(1.e-6,1.e-7*scale):
        return STMResult('RESÍDUOS INACEITÁVEIS — VERIFICAR',
                         'O equilíbrio de forças não satisfaz a tolerância numérica.',
                         max_residual_kN=residual)
    fyd=_finite_positive(materials.fyk/materials.gamma_s,'fyd')
    fcd=_finite_positive(materials.alpha_cc*materials.fck/materials.gamma_c,'fcd')
    # Conservador e SÓ indicativo: não substitui ν, k e resistências nodais EC2 §6.5.
    sigma_ref=0.60*max(0.,1.-materials.fck/250.)*fcd
    if sigma_ref<=0:raise ValueError('STM: fck fora de âmbito para a triagem da biela.')
    out=[]
    for j,m in enumerate(members):
        force=float(result[j]);tol=1e-8*scale
        if m.kind=='strut' and force>tol or m.kind=='tie' and force < -tol:
            raise ArithmeticError('STM: violação da restrição de sinal da barra.')
        as_req=as_provided=sigma=sigma_cap=ratio=None
        if m.kind=='tie':
            as_req=max(0.,force)*1000./fyd
            if m.steel_provided_mm2 is not None:
                as_provided=_finite_positive(m.steel_provided_mm2,'área de aço')
                ratio=as_req/as_provided
        elif m.kind=='strut':
            if (m.effective_width_m is None)!=(m.effective_thickness_m is None):
                raise ValueError('STM: largura e espessura efetivas da biela são ambas obrigatórias.')
            if m.effective_width_m is not None:
                width=_finite_positive(m.effective_width_m,'largura efetiva')
                thick=_finite_positive(m.effective_thickness_m,'espessura efetiva')
                sigma=max(0.,-force)/(1000.*width*thick)
                sigma_cap=sigma_ref
                ratio=sigma/sigma_cap
        out.append(STMMemberResult(m.name,m.kind,force,lengths[j],as_req,
                                   as_provided,sigma,sigma_cap,ratio))
    reactions=tuple((s.node,s.axis,float(result[len(members)+i])) for i,s in enumerate(supports))
    fx=sum(n.fx_kN for n in nodes)+sum(r for _,axis,r in reactions if axis=='x')
    fz=sum(n.fz_kN for n in nodes)+sum(r for _,axis,r in reactions if axis=='z')
    # Equilíbrio global de momento em torno da origem x=z=0, sem momentos
    # concentrados. Este modelo 2D não aceita momentos aplicados nos nós.
    moment=sum(n.x_m*n.fz_kN-n.z_m*n.fx_kN for n in nodes)
    moment+=sum((nodes[i_by_name[name]].x_m if axis=='z' else
                 -nodes[i_by_name[name]].z_m)*r for name,axis,r in reactions)
    if abs(moment)>max(1e-6,1e-7*scale*max(1.,max(hypot(n.x_m,n.z_m) for n in nodes))):
        raise ArithmeticError('STM: equilíbrio global de momentos não fechado.')
    # Mesmo com esforços/resistências favoráveis, NÃO há verificação EC2 integral.
    return STMResult('EQUILÍBRIO ESTÁTICO — VERIFICAR',
        'Modelo 2D explícito equilibrado para as condições e topologia introduzidas. '
        'As necessidades de aço e tensões indicativas não aprovam bielas, nós, '
        'ligações, amarrações, compatibilidade ou dimensionamento 3D.',
        tuple(out),reactions,residual,fx,fz,moment)


def model_from_dict(data:dict):
    try:
        ns=tuple(STMNode(**n) for n in data['nodes'])
        ms=tuple(STMMember(**m) for m in data['members'])
        ss=tuple(STMSupport(**s) for s in data['supports'])
        mat=Materials(**data['materials'])
    except (TypeError,KeyError) as exc:
        raise ValueError('STM: estrutura do ficheiro JSON inválida.') from exc
    return ns,ms,ss,mat
