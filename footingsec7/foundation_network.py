"""Rede de fundações rígidas ligadas por vigas elásticas — triagem ELS/ELU vertical.

DOFs por base: (recalque w para baixo, inclinação sx em X, inclinação sy em Y).
Solo Winkler SEM tração, k_s fornecido pelo projetista, com contato por
células. Vigas Euler-Bernoulli no plano vertical + rigidez à torção.

Não simula ações Hx/Hy/Mz, arranque de ancoragens, contacto tangencial,
assentamentos por consolidação, rigidez da placa, fissuração, resistência EC2
ou resistência geotécnica EC7. NÃO representa um modelo OpenSeesPy.
"""
from __future__ import annotations
from dataclasses import dataclass, field, asdict
from math import hypot, isfinite
from typing import Sequence
import numpy as np

class NetworkError(ValueError):
    pass

@dataclass(frozen=True)
class NetworkPad:
    name: str
    x: float
    y: float
    B: float
    L: float
    ks_kN_m3: float
    h: float = .55
    angle_deg: float = 0.0
    gamma_kN_m3: float = 25.0
    Ecm_MPa: float = 31000.0
    nu: float = .2
    footprint_local: tuple[tuple[float,float], ...] | None = None

@dataclass(frozen=True)
class NetworkBeam:
    start: str
    end: str
    b: float
    h: float
    Ecm_MPa: float = 31000.
    nu: float = .2
    gamma_kN_m3: float = 25.0
    # Pontos de ligação físicos opcionais. Se omissos, usa os centros (legado).
    # Coordenadas globais resolvidas a partir do cadastro e nunca inventadas.
    start_node: str | None = None
    end_node: str | None = None
    start_x: float | None = None
    start_y: float | None = None
    end_x: float | None = None
    end_y: float | None = None
    name: str = ''
    # Uma viga interior após união monolítica: só o betão ADICIONAL à placa.
    internal_rib: bool = False

@dataclass(frozen=True)
class NetworkLoad:
    pad: str
    case: str
    kind: str
    N_kN: float
    Mx_kNm: float = 0.0
    My_kNm: float = 0.0
    Hx_kN: float = 0.0
    Hy_kN: float = 0.0
    Mz_kNm: float = 0.0

@dataclass
class NetworkPadResult:
    name: str
    N_applied_kN: float
    R_soil_kN: float
    R_transfer_kN: float
    q_max_kPa: float
    contact_fraction: float
    settlement_mm: float
    slope_x_mrad: float
    slope_y_mrad: float
    status: str

@dataclass
class NetworkCaseResult:
    case: str
    kind: str
    status: str
    reason: str
    pads: list[NetworkPadResult] = field(default_factory=list)
    total_down_kN: float = 0.
    total_up_kN: float = 0.
    residual_N_kN: float | None = None
    residual_Mx_kNm: float | None = None
    residual_My_kNm: float | None = None
    iterations: int = 0
    beam_actions: list[dict] = field(default_factory=list)
    contact_points: list[dict] = field(default_factory=list)  # saída opcional OpenSeesPy, por nó; não usada para aprovação GEO
    applied_loads: list[dict] = field(default_factory=list)  # auditoria das cargas físicas no modelo
    horizontal_audit: dict = field(default_factory=dict)  # contacto Hx/Hy/Mz experimental, nunca aprovação GEO
    plate_elements: list[dict] = field(default_factory=list)  # esforços ShellMITC4 (médias e Gauss)
    plate_sections: list[dict] = field(default_factory=list)  # cortes de triagem, NÃO EC2
    plate_warning: str = ''
    rib_profiles: list[dict] = field(default_factory=list)  # esforços internos por segmento da nervura incremental
    rib_plate_pairs: list[dict] = field(default_factory=list)  # cortes coincidentes, sem soma automática
    subdomain_balance: list[dict] = field(default_factory=list)  # fluxos de fronteira 6D; não EC2
    nodal_equilibrium: dict = field(default_factory=dict)  # auditoria nodal discreta; não EC2
    conforming_cuts: list[dict] = field(default_factory=list)  # cortes conformes e equilibrados; TRIAGEM sem EC2
    physical_section_audit: list[dict] = field(default_factory=list)  # regiões D e cortes de paredes/vigas; sem EC2
    local_control_volumes: list[dict] = field(default_factory=list)  # subdomínios fechados; NÃO EC2

@dataclass
class NetworkResult:
    name: str
    cases: list[NetworkCaseResult]
    status: str = 'VERIFICAR'
    method: str = 'Modelo reduzido: sapatas rígidas + vigas Euler-Bernoulli (corte desprezado) + Winkler unilateral'
    warnings: list[str] = field(default_factory=list)
    union_audit: list[dict] = field(default_factory=list)  # placas físicas consolidadas; GEO/EC2 pendentes
    design_screen: list[dict] = field(default_factory=list)  # candidatos preliminares, sem aprovação EC2
    calculated_at: str = field(default_factory=lambda: __import__("datetime").datetime.now().astimezone().isoformat(timespec="seconds"))
    mesh_audit: dict = field(default_factory=dict)  # nominal solicitada e utilizada, tentativas geométricas


def _validate(pads, beams, loads, *, grid, allow_single_merged=False, continuity_pairs=(), native_nested_groups=()):
    if not ((1 if allow_single_merged else 2) <= len(pads) <= 20) or grid < 4 or grid > 25:
        raise NetworkError('Rede: necessárias 2 a 20 fundações; 4 <= células/eixo <= 25.')
    lookup={p.name:p for p in pads}
    if len(lookup)!=len(pads) or any(not p.name for p in pads):
        raise NetworkError('Rede: nomes de fundações únicos e não vazios.')
    from .network_footprint import footprint_vertices
    for p in pads:
        footprint_vertices(p.footprint_local,p.B,p.L)
        values=(p.x,p.y,p.B,p.L,p.h,p.ks_kN_m3,p.gamma_kN_m3,p.angle_deg,p.Ecm_MPa,p.nu)
        if not all(isfinite(v) for v in values) or min(p.B,p.L,p.h,p.ks_kN_m3,p.gamma_kN_m3,p.Ecm_MPa)<=0 or not 0<p.nu<.49:
            raise NetworkError(f'{p.name}: dimensões, peso volúmico e ks devem ser positivos e finitos; não estimar ks a partir de σadm.')
    # Geometria física real, não a caixa envolvente rectangular: casos
    # de contornos ortogonais recortados não podem gerar falsos positivos.
    # Sobreposição verdadeira continua BLOQUEADA para impedir dupla contagem.
    from .network_interfaces import audit_physical_footprints
    if native_nested_groups:
        from .native_nested import validate_groups
        continuity_pairs = validate_groups(pads, beams, native_nested_groups)
    else:
        audit_physical_footprints(pads)
    if not beams and not continuity_pairs and not (allow_single_merged and len(pads)==1):
        raise NetworkError('Rede sem vigas ou continuidade física declarada: não pode redistribuir esforços.')
    if allow_single_merged and len(pads)==1 and any(not b.internal_rib for b in beams):
        raise NetworkError('Placa única fundida: todas as ligações interiores devem ser faixas/nervuras.')
    links={name:set() for name in lookup}
    for a,z in continuity_pairs:
        if a not in links or z not in links or a==z:raise NetworkError("Continuidade: fundações inválidas.")
        links[a].add(z);links[z].add(a)
    dedup=set()
    for b in beams:
        if b.start not in lookup or b.end not in lookup or (b.start==b.end and not b.internal_rib):
            raise NetworkError('Viga com referências de fundação inválidas.')
        if b.internal_rib and b.start!=b.end:
            raise NetworkError('Nervura interior deve pertencer a uma única placa física.')
        if bool(b.start_node) != bool(b.end_node):
            raise NetworkError('Uma ligação nodal deve identificar AMBOS os nós extremos.')
        if b.start_node:
            if not all(isinstance(t,str) and t.strip() for t in (b.start_node,b.end_node)):
                raise NetworkError('IDs de nós vazios.')
            if any(v is None or not isfinite(v) for v in (b.start_x,b.start_y,b.end_x,b.end_y)):
                raise NetworkError('Viga por nós físicos sem coordenadas globais resolvidas.')
            key=frozenset(((b.start,b.start_node),(b.end,b.end_node)))
            span=hypot(b.end_x-b.start_x,b.end_y-b.start_y)
        else:
            if any(v is not None for v in (b.start_x,b.start_y,b.end_x,b.end_y)):
                raise NetworkError('Não introduza coordenadas de extremidades sem IDs dos dois nós.')
            key=frozenset(((b.start,None),(b.end,None)))
            span=hypot(lookup[b.start].x-lookup[b.end].x,lookup[b.start].y-lookup[b.end].y)
        if key in dedup:raise NetworkError('Viga duplicada entre os mesmos nós físicos (ou centros).')
        dedup.add(key)
        if b.start!=b.end:
            links[b.start].add(b.end);links[b.end].add(b.start)
        if not all(isfinite(v) for v in (b.b,b.h,b.Ecm_MPa,b.nu,b.gamma_kN_m3)) or min(b.b,b.h,b.Ecm_MPa,b.gamma_kN_m3)<=0 or not 0<b.nu<.49:
            raise NetworkError('Secção/material de viga inválidos.')
        if span < .2:
            raise NetworkError('Viga demasiado curta ou nós coincidentes.')
    reached={next(iter(lookup))};stack=list(reached)
    while stack:
        for v in links[stack.pop()]:
            if v not in reached: reached.add(v);stack.append(v)
    if len(reached)!=len(lookup):
        raise NetworkError('Rede desconexa: todas as fundações devem pertencer ao mesmo conjunto.')
    for a in loads:
        if a.pad not in lookup or not a.case or a.kind not in ('ELU','ELS_C','ELS_F','ELS_QP') or not all(isfinite(v) for v in (a.N_kN,a.Mx_kNm,a.My_kNm,a.Hx_kN,a.Hy_kN,a.Mz_kNm)):
            raise NetworkError('Reação sem fundação, combinação, classificação ou valor válido.')
    return lookup


def _beam_matrix(b, p0, p1):
    """Rigidez simétrica w, sx, sy; convenção θ=d(w)/ds."""
    dx,dy=p1.x-p0.x,p1.y-p0.y
    L=hypot(dx,dy);ux,uy=dx/L,dy/L
    EI=(b.Ecm_MPa*1000.)*b.b*b.h**3/12.
    eb=EI/L**3*np.array([[12,6*L,-12,6*L],[6*L,4*L**2,-6*L,2*L**2],
                          [-12,-6*L,12,-6*L],[6*L,2*L**2,-6*L,4*L**2]],float)
    # Torção: inclinação transversal à linha da viga, sem acoplar w.
    short,long=sorted((b.b,b.h))
    J=long*short**3*(1./3.-.21*short/long*(1.-short**4/(12*long**4)))
    G=(b.Ecm_MPa*1000.)/(2.*(1.+b.nu))
    et=G*J/L*np.array([[1.,-1.],[-1.,1.]])
    trans=np.zeros((4,6))
    trans[0,0]=1;trans[1,1:3]=(ux,uy)
    trans[2,3]=1;trans[3,4:6]=(ux,uy)
    twist=np.zeros((2,6))
    twist[0,1:3]=(-uy,ux);twist[1,4:6]=(-uy,ux)
    return trans.T@eb@trans+twist.T@et@twist,L


def _soil_points(p: NetworkPad, n: int):
    # Pontos no centro de cada parcela: pressão tributária kPa × área m².
    gridx=(np.arange(n)+.5)/n*p.B-p.B/2
    gridy=(np.arange(n)+.5)/n*p.L-p.L/2
    a=np.deg2rad(p.angle_deg);c=np.cos(a);s=np.sin(a)
    coords=[]
    for x in gridx:
        for y in gridy:
            dx=c*x-s*y;dy=s*x+c*y
            coords.append((dx,dy))
    return np.asarray(coords,float),p.B*p.L/n**2


def _corners(p):
    a=np.deg2rad(p.angle_deg);c=np.cos(a);s=np.sin(a)
    return np.asarray([(p.x+c*x-s*y,p.y+s*x+c*y)
        for x,y in ((-p.B/2,-p.L/2),(-p.B/2,p.L/2),
                    (p.B/2,p.L/2),(p.B/2,-p.L/2))],float)


def _overlap_area_positive(a,b):
    # SAT em convexos: tangência entre sapatas é permitida, sobreposição não.
    for polygon in (a,b):
        for i in range(4):
            direction=polygon[(i+1)%4]-polygon[i]
            axis=np.array([-direction[1],direction[0]])
            projection_a=a@axis;projection_b=b@axis
            if min(np.max(projection_a),np.max(projection_b)) <= max(np.min(projection_a),np.min(projection_b))+1.e-8:
                return False
    return True


def _preflight_global(pads, N, Mx, My):
    # Condição NECESSÁRIA: resultante vertical dentro da envolvente convexa
    # dos cantos de TODAS as áreas resistentes (não apenas centros de células).
    # Não implica pressões finitas ou deformações compatíveis.
    if N<=1.e-9:return 'SEM COMPRESSÃO GLOBAL: ΣN (incluindo pesos) <= 0; não há solo capaz de resistir à tração.'
    try:
        from scipy.optimize import linprog
        from .network_interfaces import boundary
        points=np.vstack([np.asarray(boundary(p),float) for p in pads])
        A=np.column_stack((np.ones(len(points)),points[:,0],points[:,1])).T
        lp=linprog(np.zeros(len(points)),A_eq=A,b_eq=[N,My,Mx],bounds=(0,None),method='highs')
        if not lp.success:return 'RESULTANTE FORA DA ENVOLVENTE DAS FUNDAÇÕES: campo de pressões só compressivas impossível.'
    except ImportError:
        return 'SciPy indisponível: viabilidade global de contacto não verificada.'
    return None


def solve_network(name: str, pads: Sequence[NetworkPad], beams: Sequence[NetworkBeam],
                  loads: Sequence[NetworkLoad], *, grid: int=10,
                  self_weight_factor: float=1.0, tolerance: float=1e-7,
                  max_iterations: int=80) -> NetworkResult:
    """Calcula os casos completos; falhas locais não interrompem os restantes casos.

    Uma fundação pode ter N<0 mas R_solo>=0 por transferência da viga.
    Se R_solo=0, reporta-se perda total de contacto, NUNCA tração no solo.
    Com Hx/Hy/Mz ≠0, o caso fica BLOQUEADO para não perder esforços 3D.
    """
    lookup=_validate(pads,beams,loads,grid=grid)
    if any(p.footprint_local is not None for p in pads):
        raise NetworkError('Contornos físicos não rectangulares exigem motor OpenSeesPy 3D; '
                           'a rede reduzida usa apenas B × L.')
    if any(b.start_node for b in beams):
        raise NetworkError('Vigas ligadas a nós físicos só podem ser analisadas no motor OpenSeesPy 3D. '
                           'O modelo reduzido liga exclusivamente centros e não representa estes pontos.')
    if not isfinite(self_weight_factor) or self_weight_factor<0:
        raise NetworkError('Coeficiente de peso próprio inválido.')
    index={p.name:i for i,p in enumerate(pads)}
    nd=3*len(pads)
    kb=np.zeros((nd,nd))
    beam_info=[]
    for b in beams:
        i,j=index[b.start],index[b.end]
        k,L=_beam_matrix(b,pads[i],pads[j]);idx=np.array([3*i,3*i+1,3*i+2,3*j,3*j+1,3*j+2])
        kb[np.ix_(idx,idx)]+=k
        beam_info.append((b,idx,k,L))
    coefs=[];ksarea=[];start=[];count=[]
    for i,p in enumerate(pads):
        xy,area=_soil_points(p,grid);gg=np.column_stack((np.ones(len(xy)),xy))
        start.append(len(coefs));count.append(len(gg))
        for g in gg:
            row=np.zeros(nd);row[3*i:3*i+3]=g;coefs.append(row);ksarea.append(p.ks_kN_m3*area)
    S=np.asarray(coefs); stiffness=np.asarray(ksarea)
    base_full=S.T@(stiffness[:,None]*S)
    entries={}
    for a in loads:
        key=(a.case,a.kind)
        collection=entries.setdefault(key,{})
        if a.pad in collection:
            raise NetworkError(f'Duplicação de cargas da fundação {a.pad} na combinação {a.case}.')
        collection[a.pad]=a
    results=[]
    for (case,kind),by_pad in sorted(entries.items()):
        if len(by_pad)!=len(pads):
            missing=[p.name for p in pads if p.name not in by_pad]
            results.append(NetworkCaseResult(case,kind,'BLOQUEADO','Combinação não concomitante ou incompleta: '+', '.join(missing)))
            continue
        if any(abs(a.Hx_kN)+abs(a.Hy_kN)+abs(a.Mz_kNm)>1e-7 for a in by_pad.values()):
            critical='; '.join(f'{a.pad}: Nef={a.N_kN:+.2f} kN, '
                    f'Hx={a.Hx_kN:+.2f} kN, Hy={a.Hy_kN:+.2f} kN, Mz={a.Mz_kNm:+.2f} kNm'
                    for a in by_pad.values() if abs(a.Hx_kN)+abs(a.Hy_kN)+abs(a.Mz_kNm)>1e-7)
            results.append(NetworkCaseResult(case,kind,'BLOQUEADO',
                'Ações fora do modelo: '+critical+'. Não ignorar Hx/Hy/Mz: contacto vertical'
                ' não verifica atrito, deslizamento e torção. Requer 3D com contacto e GEO.'))
            continue
        F=np.zeros(nd);members_down=[]
        for p in pads:
            a=by_pad[p.name];i=index[p.name]
            weight=self_weight_factor*p.B*p.L*p.h*p.gamma_kN_m3
            n=a.N_kN+weight
            F[3*i:3*i+3]+=(n,a.My_kNm,a.Mx_kNm)
            members_down.append(n)
        beam_gravity=[]
        for b,idx,k,L in beam_info:
            # Peso distribuído aproximado por forças verticais nos extremos.
            # Evita duplicar momento: centro da viga a meio do troço.
            weight=self_weight_factor*b.b*b.h*b.gamma_kN_m3*L
            F[idx[0]]+=weight/2;F[idx[3]]+=weight/2
            beam_gravity.append(weight)
        nsum=sum(members_down)+sum(beam_gravity)
        mx=sum(F[3*i+2]+F[3*i]*p.y for i,p in enumerate(pads))
        my=sum(F[3*i+1]+F[3*i]*p.x for i,p in enumerate(pads))
        # Forças verticais distribuídas da viga incluídas nos seus nós.
        reason=_preflight_global(pads,nsum,mx,my)
        if reason:
            results.append(NetworkCaseResult(case,kind,'NÃO OK',reason,total_down_kN=nsum))
            continue
        try:
            d=np.linalg.solve(kb+base_full,F)
        except np.linalg.LinAlgError:
            results.append(NetworkCaseResult(case,kind,'NÃO OK','Matriz singular: mecanismo ou rigidez insuficiente.',total_down_kN=nsum))
            continue
        def state(u):
            penetration=np.maximum(S@u,0.)
            R=stiffness*penetration
            internal=kb@u+S.T@R
            tangent=kb+S.T@((stiffness*(penetration>0))[:,None]*S)
            energy=.5*u@kb@u+.5*np.sum(stiffness*penetration**2)-F@u
            return R,internal,tangent,float(energy)
        converged=False;it=0
        for it in range(1,max_iterations+1):
            Rs,internal,k,energy=state(d)
            resid=internal-F
            if np.max(np.abs(resid))<=tolerance*max(1,np.max(np.abs(F))):converged=True;break
            try: step=np.linalg.solve(k,-resid)
            except np.linalg.LinAlgError:break
            alpha=1.
            for _ in range(45):
                new=d+alpha*step
                if state(new)[3]<energy+1e-4*alpha*(resid@step):
                    d=new;break
                alpha*=.5
            else: break
        if not converged:
            results.append(NetworkCaseResult(case,kind,'NÃO OK',
                'Contacto unilateral não convergiu / matriz singular; não utilizar reações.',total_down_kN=nsum,iterations=it))
            continue
        Rs,internal,_,_=state(d)
        calculated=[];soilN=soilMx=soilMy=0.
        for p,i0,n0,applied in zip(pads,start,count,members_down):
            rr=Rs[i0:i0+n0]
            dxdy=S[i0:i0+n0,3*index[p.name]+1:3*index[p.name]+3]
            r=float(np.sum(rr));xm=float(rr@dxdy[:,0]);ym=float(rr@dxdy[:,1]);f=float(np.count_nonzero(rr>1e-9))/n0
            # R_transfer (para a base) = R_solo - N_local total (pode ser +/-).
            calcstatus='SEM CONTACTO — LEVANTAMENTO LOCAL' if f<1e-7 else 'CONTACTO PARCIAL' if f<.999 else 'CONTACTO TOTAL'
            calculated.append(NetworkPadResult(p.name,applied,r,r-applied,float(max(rr)/(p.B*p.L/n0)),f,
                                   float(1000*d[3*index[p.name]]),float(1000*d[3*index[p.name]+1]),
                                   float(1000*d[3*index[p.name]+2]),calcstatus))
            soilN+=r;soilMy+=r*p.x+xm;soilMx+=r*p.y+ym
        residuals=(soilN-nsum,soilMx-mx,soilMy-my)
        tol=max(1.e-3,1.e-5*max(abs(nsum),abs(mx),abs(my),1.))
        if any(abs(v)>tol for v in residuals):
            results.append(NetworkCaseResult(case,kind,'NÃO OK','Equilíbrio global não fechado: solução numérica rejeitada.',
                                            total_down_kN=nsum,total_up_kN=soilN,
                                            residual_N_kN=residuals[0],residual_Mx_kNm=residuals[1],residual_My_kNm=residuals[2],iterations=it))
            continue
        bf=[]
        for b,idx,k,L in beam_info:
            e=k@d[idx]
            bf.append(dict(start=b.start,end=b.end,span_m=L,
                           end_A=(float(e[0]),float(e[1]),float(e[2])),
                           end_B=(float(e[3]),float(e[4]),float(e[5])),
                           convention='V+ para baixo / momentos conjugados a sx,sy; não é armadura EC2'))
        results.append(NetworkCaseResult(case,kind,'VERIFICAR',
             'Equilíbrio vertical fechado; verificar capacidade do terreno, contacto das placas, ligações, zonas D e EC2/ELS.',
             calculated,nsum,soilN,*residuals,it,bf))
    result=NetworkResult(name,results,status='NÃO OK' if any(r.status=='NÃO OK' for r in results) else 'VERIFICAR')
    result.warnings=['Modelo REDUZIDO de triagem vertical, não OpenSeesPy e não dimensionamento EC2/EC7.',
                     'Fundação isolada em tração pode ser sustentada pela rede apenas se o conjunto fechar o equilíbrio; R_solo nunca pode ser negativa.',
                     'Parâmetros ks devem resultar de caracterização geotécnica; solo não suporta tração.',
                     'Vigas não incluem deformações por esforço transverso, efeitos de fendilhação ou ligações não-rígidas.',
                     'Sem verificação de resistência GEO, deslizamento, punçoamento, flexão biaxial, amarrações, interfaces e ELS completo.',
                     'Preservar os casos ELU/ELS e as combinações concomitantes; os pesos próprios e respectivos coeficientes devem ser auditados.']
    return result


def network_report(r: NetworkResult) -> str:
    lines=[f'REDE DE FUNDAÇÕES — {r.name}',f'ESTADO: {r.status} (apenas TRIAGEM)',r.method,'']
    if r.union_audit:
        lines.append('PLACAS FÍSICAS ÚNICAS — união monolítica declarada (NÃO EC2/GEO):')
        for u in r.union_audit:
            lines.append('  '+u['name']+' = '+', '.join(u['members'])+
                         f' | A físico={u["area_union_m2"]:.4f} m²'+
                         f' | A duplicada eliminada={u["area_overlap_removed_m2"]:.4f} m²')
            for b in u.get('embedded_beams',[]):
                lines.append(f'    FAIXA/NERVURA {b["name"]}: {b["mode"]}; '
                    f'h_placa={b["slab_h_m"]:.3f} m | h_total={b["beam_total_h_m"]:.3f} m | '
                    f'Δh={b["extra_h_m"]:.3f} m | b={b["beam_width_m"]:.3f} m | '
                    f'L={b["length_m"]:.3f} m | ΔV={b["extra_concrete_volume_m3"]:.4f} m³; '
                    'rastreio elástico, não verificação EC2.')
        lines.append('  Os resultados de solo são da placa unida; não atribuir parcelas '
                     'individuais às fundações de origem sem modelo específico.')
        lines.append('')
    for c in r.cases:
        lines.append(f'CASO {c.case} [{c.kind}] — {c.status}: {c.reason}')
        if c.residual_N_kN is not None:
            lines.append(f'  ΣN={c.total_down_kN:.3f} kN | ΣRsolo={c.total_up_kN:.3f} kN | '
                         f'ΔN={c.residual_N_kN:.5f} kN | ΔMx={c.residual_Mx_kNm:.5f} kNm | ΔMy={c.residual_My_kNm:.5f} kNm')
        if c.horizontal_audit and "force_x_kN" in c.horizontal_audit:
            ha=c.horizontal_audit
            lines.append('  CONTACTO 3D EXPERIMENTAL: ' +
                f'Rx={ha["force_x_kN"]:+.3f} kN | Ry={ha["force_y_kN"]:+.3f} kN | '
                f'Mz={ha["torsion_z_kNm"]:+.3f} kNm | '
                f'ΔHx={ha["residual_Hx_kN"]:+.5f} kN | '
                f'ΔHy={ha["residual_Hy_kN"]:+.5f} kN | '
                f'ΔMz={ha["residual_Mz_kNm"]:+.5f} kNm | '
                f'atrito máx. mobilizado={100*ha["peak_friction_ratio"]:.1f}%')
            if ha.get('resultant_friction_ratio') is not None:
                lines.append(f'  Atrito resultante global: {100*ha["resultant_friction_ratio"]:.2f}% | área comprimida saturada: {100*ha["saturated_area_fraction"]:.2f}% | deslocamento horizontal máximo: {ha["horizontal_displacement_max_mm"]:.3f} mm')
            screen=ha.get('ec7_sliding_screen')
            if screen and screen.get('utilization') is not None:
                lines.append(f'  EC7 deslizamento (triagem): Hd={screen["Hd_kN"]:.2f} kN | Rd={screen["Rd_kN"]:.2f} kN | utilização={screen["utilization"]:.3f} | {screen["status"]}; origem DA1 por confirmar.')
                lines.append('    H-Mz: '+screen.get('combined_field_status','POR VERIFICAR'))
        for name,check in c.horizontal_audit.get('els_pressure',{}).items():
            lines.append(f'  {name}: q {check["basis"]} = {check["q_kPa"]:.2f} kPa / σadm={check["limit_kPa"]:.2f} kPa | {check["status"]}')
        if c.applied_loads:
            lines.append(f'  ACÇÕES ESPACIAIS: {len(c.applied_loads)} parcelas nodais auditáveis; exportar CSV de carregamentos.')
        for p in c.pads:
            lines.append(f'  {p.name}: N_apl={p.N_applied_kN:+.2f} kN | Rsolo={p.R_soil_kN:.2f} kN | '
                         f'transf={p.R_transfer_kN:+.2f} kN | q_ef,max={p.q_max_kPa:.2f} kPa | '
                         f'contacto={100*p.contact_fraction:.1f}% | w={p.settlement_mm:+.3f} mm | {p.status}')
        if c.nodal_equilibrium:
            ne = c.nodal_equilibrium
            lines.append('  EQUILÍBRIO NODAL 6D DO MEF (não equivale a esforços de secção EC2): '
                + ne['status'] + f"; equações livres={ne['free_equations_checked']}; "
                + f"pares MPC={ne['tied_groups']}; "
                + f"resíduo livre máx. F={ne['max_free_force_residual_kN']:.3g} kN, "
                + f"M={ne['max_free_moment_residual_kNm']:.3g} kNm.")
            if ne['failing_groups']:
                lines.append('    BLOQUEIO: equações nodais livres sem equilíbrio; rever modelo e cargas.')
        if c.conforming_cuts:
            lines.append('  CORTES CONFORMES À MALHA — RESULTANTES COMBINADAS (TRIAGEM, NÃO EC2):')
            for sec in c.conforming_cuts:
                moment_key = 'combined_cut_Mx_kNm' if sec.get('axis')=='y' else 'combined_cut_My_kNm'
                moment_label = 'Mx' if sec.get('axis')=='y' else 'My'
                lines.append(f'    {sec.get("axis","x")}={sec.get("station_m",sec.get("x_m")):.4f} m | arestas={sec["cut_edges"]} | '
                    f'Fz={sec["combined_cut_Fz_kN"]:+.4f} kN | '
                    f'{moment_label}={sec[moment_key]:+.4f} kNm | '
                    'soma de casca e nervura no equilíbrio discreto; não é VEd/MEd de EC2.')
                lines.append('      Estado EC2: NÃO QUALIFICADO; verificar convergência multi-malha, '
                    'região D, combinação condicionante e largura resistente.')
        if c.physical_section_audit:
            lines.append('  AUDITORIA DAS SECÇÕES FÍSICAS — REGIÕES D / POTENCIAIS B (NÃO EC2):')
            for sec in c.physical_section_audit:
                station = ('sem corte' if sec['station_m'] is None else
                           f"{sec['axis']}={sec['station_m']:.4f} m")
                lines.append(f"    {sec['id']} | {station} | {sec['status']} | {sec['region']}")
                lines.append('      '+sec['reason'])
            lines.append('    Resultantes correspondem ao plano GLOBAL da rede; não à faixa local da parede/viga.')
        if c.local_control_volumes:
            lines.append('  VOLUMES LOCAIS FECHADOS — EQUILÍBRIO DISCRETO 6D (NÃO EC2):')
            for vol in c.local_control_volumes:
                lines.append(f'    {vol["name"]}: {vol["status"]} | '
                    f'células={vol["selected_shells"]}; vigas={vol["selected_beams"]}; '
                    f'arestas={vol["boundary_edges"]}.')
                for side in vol['sides']:
                    lines.append(f'      {side["side"]}: Fz={side["vertical_Fz_kN"]:+.4f} kN; '
                        f'Mt(local)={side["local_resultant_6d"][4]:+.4f} kNm '
                        '(partição nodal fraca; não VEd/MEd EC2).')
                lines.append('      Resíduo interior máximo='+
                    f'{vol["max_interior_nodal_residual"]:.3g}; '
                    f'restrições internas={len(vol["internal_restrained_nodes"])}; '
                    'EC2 NÃO QUALIFICADO.')
        if c.subdomain_balance:
            lines.append('  BALANÇO 6D DOS SUBDOMÍNIOS (malha elástica — NÃO EC2):')
            for sub in c.subdomain_balance:
                lines.append('    '+sub['rib']+': '+sub['status']+
                    '; células Shell='+str(sub.get('shell_cells','—'))+
                    '; elementos nervura='+str(sub.get('rib_elements','—')))
                if sub.get('global_residual_6d') is not None:
                    lines.append('      Resíduo global [Fx,Fy,Fz,Mx,My,Mz]: '+
                        ', '.join(f'{x:+.5f}' for x in sub['global_residual_6d']))
                    lines.append('      Fluxo de fronteira [Fx,Fy,Fz,Mx,My,Mz]: '+
                        ', '.join(f'{x:+.5f}' for x in sub['boundary_transfer_6d']))
                lines.append('      Área do subdomínio / área nominal: '+
                    f'{sub.get("area_vs_nominal_fraction",0.):.3f}; convergência da fronteira NÃO DEMONSTRADA.')
                fixed=sub.get('fixed_physical_control')
                if fixed is not None:
                    lines.append('      Faixa física fixa: largura='+
                        f'{fixed["nominal_width_m"]:.3f} m, comprimento={fixed["nominal_length_m"]:.3f} m; '+
                        f'área intersectada={fixed["physical_intersection_area_m2"]:.4f} m² '+
                        f'(nominal={fixed["nominal_area_m2"]:.4f} m²).')
                    source_info=fixed.get('physical_source_interference')
                    if source_info:
                        lines.append('      Origem física das cargas / contorno: '+source_info['status']+'.')
                        for item in source_info['interferences']:
                            lines.append('        '+item['source']+' ('+item['shape']+'): '+
                                         item['classification']+' — bloqueio local EC2.')
                    lines.append('      Trações médias Shell no bordo fixo [Fx,Fy,Fz,Mx,My,Mz] (TRIAGEM): '+
                        ', '.join(f'{v:+.4f}' for v in fixed['shell_boundary_traction_6d']))
                    lines.append('      Fronteira recuperada: '+
                        f'{fixed["boundary_covered_length_m"]:.3f}/'+
                        f'{fixed["boundary_nominal_length_m"]:.3f} m; '+
                        'não é integração equilibrada de tensões; NÃO EC2.')
                lines.append('      Nota: SEM força de corte resistente EC2; verificar regiões D e convergência local.')
        if c.rib_profiles:
            lines.append(f'  NERVURAS INTERNAS: {len(c.rib_profiles)} perfis elásticos por segmentos; NÃO EC2.')
            for rib in c.rib_profiles:
                peaks=rib['envelopes']
                lines.append(f'    {rib["name"]}: {len(rib["segments"])} segmentos; '
                    f'|My|={peaks["My"]["peak_abs"]:.3f} kNm, '
                    f'|Vz|={peaks["Vz"]["peak_abs"]:.3f} kN, '
                    f'|T|={peaks["T"]["peak_abs"]:.3f} kNm (parcela incremental).')
                kinematic=rib.get('kinematics',{})
                if kinematic.get('stations'):
                    stations=kinematic['stations']
                    lines.append('      CINEMÁTICA COINCIDENTE ShellMITC4+nervura (SEM EC2): '+
                                 '; '.join(f'{100*item["station_ratio"]:.0f}%: '
                                     f'w={item["vertical_disp_mm"]:+.4f} mm, '
                                     f'rotação_t={item["tangent_rotation_rad"]:+.6g} rad'
                                     for item in stations))
                transfer=rib.get('node_transfer',{})
                if transfer:
                    lines.append(f'      TRANSFERÊNCIA NERVURA–PLACA: {len(transfer.get("joints",[]))} nós; '
                                 f'salto resultante máx.={transfer.get("max_jump_force_kN",0.):.3f} kN; '
                                 f'salto de momentos máx.={transfer.get("max_jump_moment_kNm",0.):.3f} kNm; '
                                 'pode resultar da troca física de carga com a casca, não é singularidade comprovada.')
            if c.rib_plate_pairs:
                zone_counts={}
                for pair in c.rib_plate_pairs:
                    st=pair.get('d_region_screen',{}).get('status','INDETERMINADO')
                    zone_counts[st]=zone_counts.get(st,0)+1
                lines.append('    TRIAGEM GEOMÉTRICA: '+', '.join(
                    f'{key}={n}' for key,n in sorted(zone_counts.items()))+
                    '; distâncias de alerta não normativas; verificar regiões D EC2.')
                lines.append('    Referência XYZ: momentos da nervura transportados ao plano médio da placa '
                             'com r×F; SEM soma automática dos momentos ShellMITC4.')
                lines.append(f'    {len(c.rib_plate_pairs)} cortes placa/nervura coincidentes; '
                    'resultantes SEPARADAS, sem soma nem verificação de armaduras.')
                lines.append('    FAIXAS DE AUDITORIA: largura b (largura da nervura) e 2b; '
                             'NÃO são larguras efectivas EC2.')
                for pair in c.rib_plate_pairs[:12]:
                    strips=pair.get('plate_strip_cuts',{})
                    if not strips:continue
                    vals=[]
                    for label in ('1b','2b'):
                        cut=strips.get(label)
                        if cut is None:continue
                        v=cut.get('Mnn_kNm')
                        vals.append(f'{label} {cut.get("width_intersected_m",0):.3f} m, '
                                    f'Mnn={v:+.3f} kNm' if v is not None else f'{label} INDISPONÍVEL')
                        if cut.get('strip_coverage_status')=='TRUNCADA_PELA_BASE':
                            vals.append(f'{label}: faixa truncada pelo contorno real')
                    lines.append('      '+pair['id']+': '+' | '.join(vals))
                if len(c.rib_plate_pairs)>12:
                    lines.append(f'      (+{len(c.rib_plate_pairs)-12} estações; exportar CSV).')
        if c.plate_elements:
            eligible=sum(sec.get('status')=='TRIAGEM' for sec in c.plate_sections)
            lines.append(f'  PLACAS ShellMITC4: {len(c.plate_elements)} elementos; '
                         f'{eligible}/{len(c.plate_sections)} cortes físicos avaliáveis; '
                         'médias de Gauss — NÃO EC2.')
            if c.plate_warning:lines.append('  Nota de placa: '+c.plate_warning)
            for sec in c.plate_sections[:8]:
                if sec.get('status')=='TRIAGEM':
                    lines.append(f'    CORTE {sec["id"]}: L={sec["width_intersected_m"]:.3f} m | '
                                 f'Mnn={sec["Mnn_kNm"]:+.3f} kNm | '
                                 f'Mnt={sec["Mnt_kNm"]:+.3f} kNm | '
                                 f'Vn={sec["Vn_kN"]:+.3f} kN')
                else:
                    lines.append(f'    CORTE {sec["id"]}: NÃO AVALIÁVEL')
            if len(c.plate_sections)>8:
                lines.append(f'    (+{len(c.plate_sections)-8} cortes; exportar CSV integral)')
        for b in c.beam_actions:
            ids=(f' nós {b["node_A"]} → {b["node_B"]}'
                 if b.get('node_A') and b.get('node_B') else ' centros (legado)')
            ref=b.get('name') or f'{b["start"]}–{b["end"]}'
            kind=('FAIXA/NERVURA INTERIOR' if b.get('internal_rib') else 'VIGA')
            lines.append(f'  {kind} {ref}:{ids}; L={b["span_m"]:.3f} m | '
                         f'extremo A={tuple(round(x,2) for x in b["end_A"])} | '
                         f'extremo B={tuple(round(x,2) for x in b["end_B"])}')
            if b.get('internal_rib'):
                lines.append(f'    Δh={b["extra_h_m"]:.3f} m | '
                             f'segmentos={b["rib_segments"]} | '
                             'apenas forças do betão incremental, sem aprovação de resistência.')
        lines.append('')
    lines += ['ADVERTÊNCIAS E LIMITAÇÕES:']+[' • '+note for note in r.warnings]
    return '\n'.join(lines)+'\n'
