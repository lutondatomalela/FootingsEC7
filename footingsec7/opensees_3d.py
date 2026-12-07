"""Modelo *experimental* 3D OpenSeesPy: duas placas, viga espacial e solo sem tração.

**Não constitui dimensionamento EC2/EC7.** As sapatas são placas elásticas não
fendilhadas ShellMITC4; a viga une os centros das placas na sua superfície média;
as molas nodais Winkler ENT atuam só em Z. O solo não transmite corte horizontal,
nem há consolidação, não linearidade do betão, pormenorização ou regiões D.

A malha é gerada e testável sem OpenSees; a solução só é marcada como executada
se o *runtime real* do OpenSeesPy correr com êxito e fechar equilíbrio.
Referências: OpenSees ShellMITC4, ElasticMembranePlateSection, elasticBeamColumn,
zeroLength e material Elastic-No-Tension (ENT): documentação oficial OpenSeesPy.
"""
from __future__ import annotations

from dataclasses import dataclass
from math import cos, sin, radians, isfinite
from typing import Any
from .opensees_runtime import OPENSEES_LOCK, load_opensees


@dataclass(frozen=True)
class Pad3D:
    name: str
    center_x: float  # referencial LOCAL longitudinal, m
    B: float  # comprimento longitudinal, m
    L: float  # largura transversal, m
    h: float  # espessura da placa, m
    ks: float  # kN/m3 fornecido pelo projetista
    center_t: float = 0.0  # offset transversal, no referencial da viga
    rotation_deg: float | None = None  # orientação B em XY global; None = eixo da viga


@dataclass(frozen=True)
class Node3D:
    tag: int
    x: float  # coordenada global, m
    y: float
    z: float
    area: float  # área tributária de contacto, m2
    pad: int
    s: float  # coordenada longitudinal local, m
    t: float  # coordenada transversal local, m


@dataclass(frozen=True)
class Mesh3D:
    nodes: tuple[Node3D, ...]
    quads: tuple[tuple[int, int, int, int, int], ...]  # pad, n1,n2,n3,n4 CCW
    centers: tuple[int, int]  # nós de ligação da viga; centro geométrico quando sem eixo explícito
    pads: tuple[Pad3D, Pad3D]
    azimuth_deg: float
    nx: int
    ny: int
    beam_line_xy: tuple[tuple[float, float], tuple[float, float]] | None = None


@dataclass(frozen=True)
class OpenSees3DResult:
    status: str
    detail: str
    executed: bool = False
    mesh_nodes: int = 0
    mesh_shells: int = 0
    max_pressure_edge_kpa: float | None = None
    max_pressure_inner_kpa: float | None = None
    contact_edge_percent: float | None = None
    contact_inner_percent: float | None = None
    settlement_edge_mm: float | None = None
    settlement_inner_mm: float | None = None
    force_error_kN: float | None = None
    moment_error_kNm: float | None = None
    transverse_moment_error_kNm: float | None = None
    mesh_data: tuple[tuple[float, float, float, float, int], ...] = ()
    beam_forces_local: tuple[tuple[int, tuple[float,...]], ...] = ()
    friction_ratio_peak: float | None = None
    shear_reactions_kN: tuple[float,float] | None = None
    global_force_error_kN: tuple[float,float,float] | None = None
    global_moment_error_kNm: tuple[float,float,float] | None = None
    # tag, índice sapata, 4 pontos Gauss × [N11,N22,N12,M11,M22,M12,Q13,Q23]
    shell_forces_local: tuple[tuple[int,int,tuple[float,...]], ...] = ()
    # Auditoria pilar–viga–placa; opcional, sem aprovação EC2 de ligações.
    joint_transfer_audit: Any | None = None
    # Auditoria EC2 de ancoragem reta e zona D, apenas para ELU auditado.
    d_region_reviews: tuple[Any, ...] = ()
    stm_domain_reviews: tuple[Any, ...] = ()
    # Reações do solo por sapata (contacto com atrito), nunca dimensionamento GEO.
    pad_ground_wrenches: tuple[Any, ...] = ()
    # Reações tangenciais de contacto 3D (tag do nó, Fx, Fy) em kN.
    ground_shear_nodes: tuple[tuple[int,float,float], ...] = ()


def _validate_pad(p: Pad3D):
    vals = (p.center_x, p.center_t, p.B, p.L, p.h, p.ks)
    if p.rotation_deg is not None:
        vals += (p.rotation_deg,)
    if not all(isfinite(v) for v in vals) or min(p.B, p.L, p.h, p.ks) <= 0:
        raise ValueError(f'MEF 3D: geometria/ks inválidos para {p.name}.')


def _footprint_xy(p: Pad3D, azimuth_deg: float) -> tuple[tuple[float,float], ...]:
    """Cantos exatos no sistema XY relativo à origem do eixo da viga."""
    ca, sa = cos(radians(azimuth_deg)), sin(radians(azimuth_deg))
    cx, cy = ca*p.center_x-sa*p.center_t, sa*p.center_x+ca*p.center_t
    angle = azimuth_deg if p.rotation_deg is None else p.rotation_deg
    co, si = cos(radians(angle)), sin(radians(angle))
    return tuple((cx+co*ds-si*dt, cy+si*ds+co*dt) for ds,dt in
                 ((-p.B/2,-p.L/2),(p.B/2,-p.L/2),
                  (p.B/2,p.L/2),(-p.B/2,p.L/2)))


def _rectangles_overlap(a, b, tolerance:float=1e-9) -> bool:
    """Teste SAT: rejeita sobreposição REAL, não mera interseção de projeções."""
    for rect in (a,b):
        for i in (0,1):
            u=rect[i];v=rect[i+1];ax=-(v[1]-u[1]);ay=v[0]-u[0]
            vals1=[x*ax+y*ay for x,y in a]
            vals2=[x*ax+y*ay for x,y in b]
            if max(vals1) <= min(vals2)+tolerance or max(vals2) <= min(vals1)+tolerance:
                return False
    return True


def build_mesh_3d(pads: tuple[Pad3D, Pad3D], *, azimuth_deg: float = 0.,
                  nx: int = 6, ny: int = 4,
                  beam_line_xy: tuple[tuple[float,float],tuple[float,float]] | None = None) -> Mesh3D:
    """Malha com contornos 2D exatos e sapatas independentemente orientadas.

    As coordenadas são XY relativas à origem da viga. Quando há origem global,
    a exportação soma-a uma única vez. Quando ``beam_line_xy`` é fornecido,
    as linhas centrais das duas grelhas passam exatamente pelos pilares:
    ``centers`` torna-se o par de nós de LIGAÇÃO, que pode diferir dos
    centros geométricos. Sem ``beam_line_xy``, mantém-se a grelha uniforme.
    """
    if len(pads) != 2:
        raise ValueError('MEF 3D: são necessárias exatamente duas sapatas.')
    for p in pads: _validate_pad(p)
    if not isfinite(azimuth_deg) or nx < 2 or ny < 2 or nx % 2 or ny % 2 or nx > 24 or ny > 24:
        raise ValueError('MEF 3D: nx e ny devem ser pares entre 2 e 24; ângulo finito.')
    footprints = tuple(_footprint_xy(p, azimuth_deg) for p in pads)
    if _rectangles_overlap(*footprints):
        raise ValueError('MEF 3D: os contornos reais das sapatas estão sobrepostos.')
    if beam_line_xy is not None:
        if len(beam_line_xy)!=2 or any(len(pt)!=2 or not all(isfinite(v) for v in pt)
                                      for pt in beam_line_xy):
            raise ValueError('MEF 3D: extremidades da viga devem ser dois pontos XY finitos.')
        if sum((beam_line_xy[1][i]-beam_line_xy[0][i])**2 for i in (0,1)) < 1e-6:
            raise ValueError('MEF 3D: extremidades da viga coincidentes.')
    ca,sa=cos(radians(azimuth_deg)),sin(radians(azimuth_deg))
    nodes,quads=[],[]
    centers=[]
    for idx,p in enumerate(pads):
        grid={}
        corners=footprints[idx]
        x0,y0=corners[0]
        ux,uy=((corners[1][i]-corners[0][i])/p.B for i in (0,1))
        vx,vy=((corners[3][i]-corners[0][i])/p.L for i in (0,1))
        # A linha central da grelha passa pelo nó REAL do pilar/viga. Assim,
        # não se introduzem barras artificiais entre centros geométricos.
        # As células não uniformes mantêm áreas tributárias e centróides exatos.
        fr_u=fr_v=.5
        if beam_line_xy is not None:
            bx,by=beam_line_xy[idx]
            fr_u=((bx-x0)*ux+(by-y0)*uy)/p.B
            fr_v=((bx-x0)*vx+(by-y0)*vy)/p.L
            if not (1.e-7<fr_u<1.-1.e-7 and 1.e-7<fr_v<1.-1.e-7):
                raise ValueError(f'MEF 3D: o nó da viga/pilar está fora do interior da sapata {p.name}.')
        def grid_positions(n,length,mid):
            return [length*(2.*i/n*mid if i<=n//2
                           else mid+(2.*i/n-1.)*(1.-mid)) for i in range(n+1)]
        xs=grid_positions(nx,p.B,fr_u)
        ys=grid_positions(ny,p.L,fr_v)
        def tributary(coords,i):
            if i==0:return (coords[1]-coords[0])/2.
            if i==len(coords)-1:return (coords[-1]-coords[-2])/2.
            return (coords[i+1]-coords[i-1])/2.
        for i in range(nx+1):
            for j in range(ny+1):
                x=x0+ux*xs[i]+vx*ys[j]
                y=y0+uy*xs[i]+vy*ys[j]
                s=ca*x+sa*y
                t=-sa*x+ca*y
                tag=1+len(nodes)
                area=tributary(xs,i)*tributary(ys,j)
                nodes.append(Node3D(tag,x,y,0.,area,idx,s,t))
                grid[(i,j)]=tag
        centers.append(grid[(nx//2,ny//2)])
        for i in range(nx):
            for j in range(ny):
                quads.append((idx, grid[i,j], grid[i+1,j], grid[i+1,j+1], grid[i,j+1]))
    return Mesh3D(tuple(nodes),tuple(quads),tuple(centers),pads,azimuth_deg,nx,ny,beam_line_xy)


def check_mesh(mesh: Mesh3D) -> dict[str,float]:
    """Verifica áreas, centroides, orientação das células e topologia."""
    out={}
    by_id={n.tag:n for n in mesh.nodes}
    if len(by_id)!=len(mesh.nodes):
        raise ArithmeticError('MEF 3D: etiquetas de nós repetidas.')
    for k,p in enumerate(mesh.pads):
        sub=[n for n in mesh.nodes if n.pad==k]
        A=sum(n.area for n in sub)
        sm=sum(n.area*n.s for n in sub)/A
        tm=sum(n.area*n.t for n in sub)/A
        if abs(A-p.B*p.L)>1.e-9 or abs(sm-p.center_x)>1.e-9 or abs(tm-p.center_t)>1.e-9:
            raise ArithmeticError('MEF 3D: malha/área tributária/centroide inconsistente.')
        out[f'area_{k}']=A
        out[f's_center_{k}']=sm
        out[f't_center_{k}']=tm
    for _,a,b,c,d in mesh.quads:
        x,y,z,w=(by_id[u] for u in (a,b,c,d))
        if (y.x-x.x)*(z.y-x.y)-(y.y-x.y)*(z.x-x.x)<=0:
            raise ArithmeticError('MEF 3D: elemento ShellMITC4 invertido.')
    return out


def solve_strap_3d(*, center_distance:float, beam_b:float, beam_h:float,
                   Ecm_MPa:float, ks_edge:float, ks_inner:float,
                   B_edge:float, L_edge:float, B_inner:float, L_inner:float,
                   h_edge:float, h_inner:float, N_edge:float, N_inner:float,
                   W_edge:float, W_inner:float, M_edge:float, M_inner:float,
                   edge_column_offset:float, beam_weight:float,
                   beam_weight_position:float, azimuth_deg:float = 0.,
                   nx:int=6,ny:int=4,nu:float=.20) -> OpenSees3DResult:
    """Executa uma análise ELS *experimental*. Pressões derivadas de molas ENT.

    Os argumentos da viga coincidem com ``ssi_equivalent_nodal_loads``; a
    discretização 3D das placas e o campo de molas NÃO são equivalentes ao
    modelo analítico de sapatas rígidas. Não aplicar em ELU.
    """
    from .ssi import ssi_equivalent_nodal_loads
    nums=(center_distance,beam_b,beam_h,Ecm_MPa,ks_edge,ks_inner,B_edge,L_edge,
          B_inner,L_inner,h_edge,h_inner,N_edge,N_inner,W_edge,W_inner,
          M_edge,M_inner,edge_column_offset,beam_weight,beam_weight_position,nu)
    if not all(isfinite(float(x)) for x in nums) or min(center_distance,beam_b,beam_h,Ecm_MPa,ks_edge,ks_inner,B_edge,L_edge,B_inner,L_inner,h_edge,h_inner) <= 0:
        raise ValueError('MEF 3D: dados não finitos ou rigidezes/dimensões inválidas.')
    if not 0 < nu < .49:
        raise ValueError('MEF 3D: coeficiente de Poisson fora de 0 < ν < 0,49.')
    if not 0 <= beam_weight_position <= center_distance:
        raise ValueError('MEF 3D: posição do peso da viga fora do vão entre centros.')
    pads=(Pad3D('Bordo',0.,B_edge,L_edge,h_edge,ks_edge),
          Pad3D('Interior',center_distance,B_inner,L_inner,h_inner,ks_inner))
    mesh=build_mesh_3d(pads,azimuth_deg=azimuth_deg,nx=nx,ny=ny)
    check_mesh(mesh)
    try:
        ops = load_opensees()
    except (ImportError,OSError,RuntimeError) as exc:
        return OpenSees3DResult('INDISPONÍVEL',
            'OpenSeesPy não instalado: apenas malha e hipóteses verificadas. '
            'NÃO há análise MEF 3D nem resultados de pressões/assentamentos. '+str(exc),
            mesh_nodes=len(mesh.nodes),mesh_shells=len(mesh.quads))

    F=ssi_equivalent_nodal_loads(center_distance=center_distance,N_edge=N_edge,
        N_inner=N_inner,W_edge=W_edge,W_inner=W_inner,M_edge=M_edge,M_inner=M_inner,
        edge_column_offset=edge_column_offset,beam_weight=beam_weight,
        beam_weight_position=beam_weight_position)
    # F = [V1,M1,V2,M2] (forças positivas para baixo, momentos positivos no
    # eixo transversal local). Conversão 3D do momento sobre e_t=(-sin,cos,0).
    ca,sa=cos(radians(azimuth_deg)),sin(radians(azimuth_deg))
    E=Ecm_MPa*1000.  # MPa -> kN/m2
    G=E/(2*(1+nu))
    A=beam_b*beam_h
    Iy=beam_b*beam_h**3/12
    Iz=beam_h*beam_b**3/12
    short,long=sorted((beam_b,beam_h))
    J=long*short**3*(1/3-.21*short/long*(1-short**4/(12*long**4)))
    if J<=0:raise ValueError('MEF 3D: constante torsional inválida.')

    with OPENSEES_LOCK:
        ops.wipe()
        try:
            ops.model('basic','-ndm',3,'-ndf',6)
            ops.section('ElasticMembranePlateSection',10,E,nu,h_edge,0.)
            ops.section('ElasticMembranePlateSection',11,E,nu,h_inner,0.)
            # Os nós de contacto têm 6 GDL, mas só a mola vertical reage ao terreno.
            for n in mesh.nodes:
                ops.node(n.tag,n.x,n.y,n.z)
                ops.node(n.tag+100000,n.x,n.y,n.z)
                ops.fix(n.tag+100000,1,1,1,1,1,1)
                # Spring oriented ground->pad: u_pad(Z)<0 => ENT in compression.
                ops.uniaxialMaterial('ENT',n.tag+200000,mesh.pads[n.pad].ks*n.area)
                ops.element('zeroLength',n.tag+300000,n.tag+100000,n.tag,
                            '-mat',n.tag+200000,'-dir',3)
            # Fix horizontal rigid-body modes. These are **numerical restraints**;
            # ignore horizontal force capacity of the soil; this solver only receives
            # symmetric in-plane positions and vertical actions/longitudinal moments.
            c1,c2=mesh.centers
            ops.fix(c1,1,1,0,0,0,1)
            ops.fix(c2,1,1,0,0,0,0)
            for elem_id,(idx,n1,n2,n3,n4) in enumerate(mesh.quads, start=1):
                ops.element('ShellMITC4',400000+elem_id,
                            n1,n2,n3,n4,10+idx)
            # vecxz global +Z: a horizontal beam possesses a well-defined local frame.
            ops.geomTransf('Linear',1,0.,0.,1.)
            ops.element('elasticBeamColumn',500000,c1,c2,A,E,G,J,Iy,Iz,1)
            ops.timeSeries('Linear',1)
            ops.pattern('Plain',1,1)
            for i,tag in enumerate(mesh.centers):
                v=float(F[2*i]); m=float(F[2*i+1])
                ops.load(tag,0.,0.,-v,-sa*m,ca*m,0.)
            ops.constraints('Transformation')
            ops.numberer('RCM')
            try:ops.system('UmfPack')
            except Exception:ops.system('SparseGeneral','-piv')
            ops.test('NormUnbalance',max(1.e-7,1.e-8*max(1.,abs(F[0])+abs(F[2]))),80)
            ops.algorithm('Newton')
            ops.integrator('LoadControl',.10)
            ops.analysis('Static')
            ok=ops.analyze(10)
            if ok!=0:
                raise ArithmeticError('OpenSeesPy 3D não convergiu; código '+str(ok))
            pressures=[]
            for n in mesh.nodes:
                d=ops.nodeDisp(n.tag)
                if len(d)<6 or not all(isfinite(float(x)) for x in d):
                    raise ArithmeticError('MEF 3D: deslocamentos não finitos.')
                q=mesh.pads[n.pad].ks*max(0.,-float(d[2]))
                pressures.append((n,q,float(d[2])))
            R=sum(n.area*q for n,q,_ in pressures)
            M=sum(n.area*q*n.s for n,q,_ in pressures)
            Mt=sum(n.area*q*n.t for n,q,_ in pressures)
            target_R=float(F[0]+F[2]);target_M=float(F[1]+F[3]+center_distance*F[2])
            e_R=R-target_R;e_M=M-target_M;e_Mt=Mt
            # Tol based on mesh integration with lumped spring areas, not pointwise
            # shell stress field. Spring force = ks*area*(-uz) in compression.
            tol_R=max(.02,.005*max(1.,abs(target_R)))
            tol_M=max(.02,.005*max(1.,abs(target_M),abs(target_R*center_distance)))
            if abs(e_R)>tol_R or abs(e_M)>tol_M or abs(e_Mt)>tol_M:
                raise ArithmeticError(f'MEF 3D: fecho de equilíbrio falhou '
                                      f'(ΔV={e_R:.3g}kN, ΔMs={e_M:.3g}kNm, ΔMt={e_Mt:.3g}kNm).')
            cf=[];qmax=[]
            for k in (0,1):
                pp=[(n,q) for n,q,_ in pressures if n.pad==k]
                total=sum(n.area for n,q in pp)
                compressed=sum(n.area for n,q in pp if q>1.e-7)
                cf.append(100.*compressed/total)
                qmax.append(max(q for n,q in pp))
            def w_mm(center):return -1000.*float(ops.nodeDisp(center)[2])
            profile=tuple((n.x,n.y,q,-1000*dz,n.pad) for n,q,dz in pressures)
            return OpenSees3DResult('EXECUTADO — VERIFICAR',
                'MEF 3D elástico preliminar; pressão sem tração, sem validação '
                'independente de malha nem verificação regulamentar EC7/EC2.',
                True,len(mesh.nodes),len(mesh.quads),qmax[0],qmax[1],
                cf[0],cf[1],w_mm(c1),w_mm(c2),e_R,e_M,e_Mt,profile)
        finally:
            ops.wipe()


def run_3d_optional(*,model:Any, geometry:dict[str,float], args:dict[str,float], Ecm_MPa:float) -> OpenSees3DResult:
    """Camada de ligação sem simular uma análise quando OpenSees não está disponível."""
    return solve_strap_3d(**args,h_edge=model.h_edge,h_inner=model.h_inner,
                          azimuth_deg=geometry['azimuth_deg'],Ecm_MPa=Ecm_MPa)
