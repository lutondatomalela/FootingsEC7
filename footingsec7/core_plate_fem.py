"""Análise *experimental* de sapatas de núcleo/corridas poligonais, OpenSeesPy.

A placa é RETANGULAR B×L (não a forma das paredes), ShellMITC4 elástico,
com molas nodais ENT unilaterais em Z. Os segmentos reais, oblíquos e em
polilinha, recebem as ações por metro via integração de Gauss e funções de
forma bilineares. A modelação é apenas vertical/flexional, sem Hx/Hy/Mz,
fricção, fendilhação, punçoamento ou certificação de assentamentos.

Saídas: esforços M11/M22/M12/Q13/Q23 nos 4 pontos de Gauss, pressão
Winkler, deslocamentos, e resíduos explícitos dos 3 equilíbrios globais.
NUNCA utilizar a tensão admissível σadm como constante ks do terreno.
"""
from __future__ import annotations
from dataclasses import dataclass, asdict
from math import hypot, isfinite, sqrt
from typing import Any
import hashlib
import json
from .extended import ExtendedProject, LineCase, validate_extended
from .wall_geometry import wall_rectangle
from .opensees_runtime import OPENSEES_LOCK


class CorePlateError(ValueError):
    pass


@dataclass(frozen=True)
class PlateNode:
    tag: int
    x: float
    y: float
    area: float


@dataclass(frozen=True)
class CorePlateMesh:
    nodes: tuple[PlateNode, ...]
    quads: tuple[tuple[int,int,int,int], ...]
    nx: int
    ny: int


@dataclass(frozen=True)
class CorePlateResult:
    status: str
    foundation: str
    case: str
    kind: str
    source: str
    ks_kN_m3: float
    nx: int
    ny: int
    n_nodes: int
    n_shells: int
    applied_N_kN: float
    reaction_N_kN: float
    residual_N_kN: float
    residual_Mx_kNm: float
    residual_My_kNm: float
    qmax_kPa: float
    contact_area_percent: float
    max_settlement_mm: float
    max_abs_M11_kNm_m: float
    max_abs_M22_kNm_m: float
    max_abs_M12_kNm_m: float
    max_abs_Q13_kN_m: float
    max_abs_Q23_kN_m: float
    mesh_data: tuple[tuple[float,float,float,float], ...]
    shell_data: tuple[tuple[int, tuple[float,...]], ...]
    warnings: tuple[str, ...]
    load_audit: dict[str, Any] | None = None
    project_signature: str = ""
    analysis_signature: str = ""
    nodal_actions: tuple[tuple[int,float,float,float,float], ...] = ()
    shell_nodal_forces: tuple[tuple[int,tuple[float,...]], ...] = ()
    nodal_case: str = ""
    surface_dead_kPa: float | None = None

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


def project_signature(p:ExtendedProject) -> str:
    return hashlib.sha256(json.dumps(p.to_dict(),sort_keys=True,allow_nan=False).encode()).hexdigest()


def audit_wall_loads(p:ExtendedProject,mesh:CorePlateMesh,case:str) -> dict[str,Any]:
    """Contraprova das resultantes nodais com integração analítica da linha."""
    _,loads,_,_,_=_gauss_wall_loads(p,mesh,case)
    _,rows=_case_rows(p,case)
    expected=[0.,0.,0.]
    segments=[]
    for wall in p.walls:
        r=rows[wall.source_id];length=hypot(wall.x2-wall.x1,wall.y2-wall.y1)
        force=length*r.N_per_m
        expected[0]+=force
        expected[1]+=force*(wall.y1+wall.y2)/2-length*r.Mx_per_m
        expected[2]+=force*(wall.x1+wall.x2)/2+length*r.My_per_m
        segments.append({'source_id':wall.source_id,'length_m':length,
                         'integration_intervals':len(wall_cell_parameters(wall,p.B,p.L,mesh.nx,mesh.ny))-1})
    actual=[sum(v[0] for v in loads.values()),
            sum(n.y*loads[n.tag][0]-loads[n.tag][1] for n in mesh.nodes),
            sum(n.x*loads[n.tag][0]+loads[n.tag][2] for n in mesh.nodes)]
    return {'method':'Gauss por célula atravessada (3 pontos/intervalo)',
            'components':['N_kN','sum_yN_minus_Mx_kNm','sum_xN_plus_My_kNm'],
            'analytical':expected,'nodal':actual,
            'residual':[a-b for a,b in zip(actual,expected)],'segments':segments,
            'notice':'Apenas cargas de parede; não demonstra equilíbrio de uma região da placa nem resistência.'}


def make_plate_mesh(B: float, L: float, nx: int, ny: int) -> CorePlateMesh:
    if not all(isfinite(v) and v > 0 for v in (B,L)):
        raise CorePlateError('Base de fundação inválida.')
    if not all(isinstance(n,int) and 4 <= n <= 40 for n in (nx,ny)):
        raise CorePlateError('Malha: nx e ny devem estar entre 4 e 40.')
    dx,dy=B/nx,L/ny
    nodes=[]; quads=[]
    def tag(i,j):return 1+i*(ny+1)+j
    for i in range(nx+1):
        x=-B/2+i*dx
        for j in range(ny+1):
            y=-L/2+j*dy
            area=dx*dy*(0.5 if i in (0,nx) else 1.)*(0.5 if j in (0,ny) else 1.)
            nodes.append(PlateNode(tag(i,j),x,y,area))
    for i in range(nx):
        for j in range(ny):
            quads.append((tag(i,j),tag(i+1,j),tag(i+1,j+1),tag(i,j+1)))
    if abs(sum(n.area for n in nodes)-B*L)>1e-9:
        raise CorePlateError('Malha: falha na conservação de área tributária.')
    return CorePlateMesh(tuple(nodes),tuple(quads),nx,ny)


def _case_rows(p:ExtendedProject, case:str) -> tuple[str,dict[str,LineCase]]:
    if not p.core_line_cases:
        raise CorePlateError('O modelo de placa requer ações por metro associadas aos troços.')
    data={}
    for source,rows in p.core_line_cases.items():
        matches=[r for r in rows if r.case==case]
        if len(matches)!=1:
            raise CorePlateError(f'ID {source}: combinação {case} ausente ou repetida.')
        data[source]=matches[0]
    classes={r.kind for r in data.values()}
    if len(classes)!=1:raise CorePlateError('Classificação ELU/ELS inconsistente entre os IDs.')
    return next(iter(classes)),data


def wall_cell_parameters(wall, B:float, L:float, nx:int, ny:int) -> tuple[float,...]:
    """Parâmetros da reta nos cruzamentos com a grelha; extremos incluídos."""
    if any(not isfinite(v) for v in (wall.x1,wall.y1,wall.x2,wall.y2)):
        raise CorePlateError('Coordenadas de parede não finitas.')
    if any(abs(x)>B/2+1e-10 or abs(y)>L/2+1e-10
           for x,y in ((wall.x1,wall.y1),(wall.x2,wall.y2))):
        raise CorePlateError(f'Troço {wall.source_id} ultrapassa o domínio da placa.')
    dx=wall.x2-wall.x1;dy=wall.y2-wall.y1
    if hypot(dx,dy)<=1e-12:
        raise CorePlateError('Troço de parede de comprimento nulo.')
    cuts=[0.,1.]
    for origin,delta,size,count in ((wall.x1,dx,B,nx),(wall.y1,dy,L,ny)):
        if abs(delta)>1e-14:
            for i in range(1,count):
                t=(-size/2+size*i/count-origin)/delta
                if 0.<t<1.:cuts.append(t)
    ordered=sorted(cuts);unique=[ordered[0]]
    for t in ordered[1:]:
        if t-unique[-1]>1e-12:unique.append(t)
    return tuple(unique)


def _gauss_wall_loads(p:ExtendedProject, mesh:CorePlateMesh, case:str):
    """Pares (Fz positivo para baixo, Mx, My) com interpolação bilinear.

    A força total e os primeiros momentos do campo são conservados
    por integração em cada célula, graças à partição da unidade e à reprodução linear das
    funções de forma dos 4 nós do elemento.
    """
    kind,rows=_case_rows(p,case)
    hx=p.B/mesh.nx;hy=p.L/mesh.ny
    loading={n.tag:[0.,0.,0.] for n in mesh.nodes}
    physical_N=physical_Mx=physical_My=0.
    gauss=((-sqrt(3./5.),5./9.),(0.,8./9.),(sqrt(3./5.),5./9.))
    node_by_ij=lambda i,j: 1+i*(mesh.ny+1)+j
    for wall in p.walls:
        r=rows[wall.source_id]
        if max(abs(r.Hx_per_m),abs(r.Hy_per_m),abs(r.Mz_per_m))>1.e-9:
            raise CorePlateError('Ações Hx, Hy ou Mz presentes: o MEF vertical não verifica atrito/torção; análise bloqueada.')
        length=hypot(wall.x2-wall.x1,wall.y2-wall.y1)
        # A função de forma muda ao atravessar cada célula. Integrar a
        # parede inteira com três pontos conserva resultantes, mas subintegra
        # as cargas nodais. Dentro de uma célula N_i(x(t),y(t)) é quadrática.
        cuts=wall_cell_parameters(wall,p.B,p.L,mesh.nx,mesh.ny)
        for start,end in zip(cuts,cuts[1:]):
            for g,w in gauss:
                t=start+(end-start)*(g+1.)/2.
                x=wall.x1+t*(wall.x2-wall.x1)
                y=wall.y1+t*(wall.y2-wall.y1)
                if x < -p.B/2-1.e-8 or x > p.B/2+1.e-8 or y < -p.L/2-1.e-8 or y > p.L/2+1.e-8:
                    raise CorePlateError(f'Troço {wall.source_id} ultrapassa o domínio da placa.')
                ix=min(mesh.nx-1,max(0,int((x+p.B/2)/hx)))
                iy=min(mesh.ny-1,max(0,int((y+p.L/2)/hy)))
                s=min(1.,max(0.,(x-(-p.B/2+ix*hx))/hx))
                v=min(1.,max(0.,(y-(-p.L/2+iy*hy))/hy))
                shape=((ix,iy,(1-s)*(1-v)),(ix+1,iy,s*(1-v)),
                       (ix+1,iy+1,s*v),(ix,iy+1,(1-s)*v))
                increment=length*(end-start)*w/2.
                N=r.N_per_m*increment
                mx=r.Mx_per_m*increment
                my=r.My_per_m*increment
                physical_N+=N
                physical_Mx+=y*N-mx  # equilíbrio: reação de solo momento +x = carga geométrica - binário Mx
                physical_My+=x*N+my  # equilíbrio: reação de solo momento em y com sentido de x
                for a,b,fraction in shape:
                    row=loading[node_by_ij(a,b)]
                    row[0]+=N*fraction
                    row[1]+=mx*fraction
                    row[2]+=my*fraction
    return kind,loading,physical_N,physical_Mx,physical_My


def solve_core_plate(p:ExtendedProject, *, case:str, ks_kN_m3:float,
                     Ecm_MPa:float, nx:int=12, ny:int=12, nu:float=.20,
                     dead_kPa:float=0., source:str='') -> CorePlateResult:
    """Executa UM caso explicitamente selecionado, com ks e origem obrigatórios.

    Fatores de segurança, peso próprio e efeitos geotécnicos não são inferidos:
    `dead_kPa` é introduzido pelo chamador e figura nos resultados.
    """
    validate_extended(p)
    if p.kind not in ('core','strip') or not p.core_line_cases:
        raise CorePlateError('Modelo disponível apenas para núcleo/corrida com ações lineares por troço.')
    if abs(float(p.frame.get("angle_deg",0.0)))>1e-8:
        raise CorePlateError("Base rodada: MEF de placa ainda não validado para o referencial local das ações importadas.")
    vals=(ks_kN_m3,Ecm_MPa,nu,dead_kPa)
    if not all(isfinite(float(v)) for v in vals) or ks_kN_m3<=0 or Ecm_MPa<=0 or not 0<nu<0.49 or dead_kPa<0:
        raise CorePlateError('ks, Ecm, ν ou carga permanente inválidos.')
    if not str(source).strip():
        raise CorePlateError('A origem e o caráter adotado/hipotético do ks devem ser documentados.')
    mesh=make_plate_mesh(p.B,p.L,nx,ny)
    kind,loads,target_N,target_Y,target_X=_gauss_wall_loads(p,mesh,case)
    if target_N < -1e-8:
        raise CorePlateError('Resultante vertical linear é de tração; conferir sinais/reação estrutural.')
    load_audit=audit_wall_loads(p,mesh,case)
    signature=project_signature(p)
    analysis_signature=hashlib.sha256(json.dumps([signature,ks_kN_m3,Ecm_MPa,nu,dead_kPa]).encode()).hexdigest()
    target_N+=dead_kPa*p.B*p.L
    if target_N<=0:raise CorePlateError('Não existem cargas verticais de compressão.')
    for node in mesh.nodes: loads[node.tag][0]+=dead_kPa*node.area
    try:
        import openseespy.opensees as ops
    except (OSError,ImportError) as exc:
        raise CorePlateError('OpenSeesPy real indisponível; sem resultados MEF.') from exc
    with OPENSEES_LOCK:
        ops.wipe()
        try:
            ops.model('basic','-ndm',3,'-ndf',6)
            ops.section('ElasticMembranePlateSection',10,Ecm_MPa*1000.,nu,p.h,0.)
            for node in mesh.nodes:
                g=node.tag+100000
                ops.node(node.tag,node.x,node.y,0.)
                ops.node(g,node.x,node.y,0.)
                ops.fix(g,1,1,1,1,1,1)
                ops.uniaxialMaterial('ENT',200000+node.tag,ks_kN_m3*node.area)
                ops.element('zeroLength',300000+node.tag,g,node.tag,
                            '-mat',200000+node.tag,'-dir',3)
                # Apenas flexão e pressão vertical. Modos rígidos horizontais
                # suprimidos numericamente; NÃO é capacidade de atrito.
                ops.fix(node.tag,1,1,0,0,0,1)
            for i,(a,b,c,d) in enumerate(mesh.quads,1):
                ops.element('ShellMITC4',400000+i,a,b,c,d,10)
            ops.timeSeries('Linear',1)
            ops.pattern('Plain',1,1)
            for tag,(N,mx,my) in loads.items():
                if abs(N)+abs(mx)+abs(my)>1.e-12:
                    ops.load(tag,0.,0.,-N,mx,my,0.)
            ops.constraints('Transformation');ops.numberer('RCM')
            try: ops.system('UmfPack')
            except Exception:ops.system('SparseGeneral','-piv')
            ops.test('NormUnbalance',max(1.e-8,1.e-8*abs(target_N)),80)
            ops.algorithm('Newton')
            ops.integrator('LoadControl',.10)
            ops.analysis('Static')
            if ops.analyze(10)!=0:
                raise CorePlateError('OpenSeesPy: não convergiu; sem resultado válido.')
            profiles=[];reaction=ry=rx=0.; compressed=0.;maxsettle=0.
            for n in mesh.nodes:
                z=float(ops.nodeDisp(n.tag)[2])
                if not isfinite(z): raise CorePlateError('Deslocamentos MEF não finitos.')
                q=ks_kN_m3*max(0.,-z)
                R=q*n.area;reaction+=R;ry+=R*n.y;rx+=R*n.x
                compressed+=n.area if q>1.e-7 else 0.
                maxsettle=max(maxsettle, -1000.*z)
                profiles.append((n.x,n.y,q,-1000.*z))
            errN=reaction-target_N; errMx=ry-target_Y;errMy=rx-target_X
            tN=max(.05,.005*abs(target_N))
            tM=max(.05,.005*max(abs(target_X),abs(target_Y),abs(target_N*max(p.B,p.L))))
            if abs(errN)>tN or abs(errMx)>tM or abs(errMy)>tM:
                raise CorePlateError(f'Equilíbrio MEF não fechado: ΔN={errN:.3g} kN; ΔMx={errMx:.3g}, ΔMy={errMy:.3g} kNm.')
            # Reações dos apoios calculadas diretamente pelo OpenSees.
            # A auditoria de sub-regiões não reconstrói o corte a partir dos Gauss.
            ops.reactions()
            nodal_actions=tuple((n.tag,*loads[n.tag],float(ops.nodeReaction(n.tag+100000,3)))
                                for n in mesh.nodes)
            if any(not all(isfinite(v) for v in row[1:]) for row in nodal_actions):
                raise CorePlateError('Ações/reações nodais não finitas.')
            shells=[]; nodal_forces=[]; envelopes=[0.]*5
            for i,_ in enumerate(mesh.quads,1):
                forces=tuple(float(v) for v in ops.eleForce(400000+i))
                if len(forces)!=24 or not all(isfinite(v) for v in forces):
                    raise CorePlateError('Forças nodais globais ShellMITC4 indisponíveis.')
                nodal_forces.append((i,forces))
                response=ops.eleResponse(400000+i,'stresses')
                if len(response)!=32 or not all(isfinite(float(v)) for v in response):
                    raise CorePlateError('Resultantes de placa indisponíveis ou não finitas.')
                tup=tuple(float(v) for v in response)
                shells.append((i,tup))
                for gp in range(4):
                    for k,key in enumerate((3,4,5,6,7)):
                        envelopes[k]=max(envelopes[k],abs(tup[gp*8+key]))
            return CorePlateResult('EXECUTADO — VERIFICAR',p.name,str(case),kind,source,
                    ks_kN_m3,nx,ny,len(mesh.nodes),len(mesh.quads),
                    target_N,reaction,errN,errMx,errMy,
                    max(x[2] for x in profiles),100.*compressed/(p.B*p.L),maxsettle,
                    *envelopes,tuple(profiles),tuple(shells),
                    ('MEF placa elástica não fendilhada; pressão Winkler depende de ks informado.',
                     'Resultados M11/M22/M12/Q13/Q23 são envolventes de Gauss, não esforços de secções críticas EC2.',
                     'Não inclui transmissão horizontal, Mz, fissuração, ligação parede-base, punçoamento nem EC7 GEO/assentamentos.',
                     f'Peso adicional aplicado: {dead_kPa:.3f} kPa; fator de ação não inferido.'),
                    load_audit,signature,analysis_signature,nodal_actions,tuple(nodal_forces),str(case),float(dead_kPa))
        finally:
            ops.wipe()


def study_core_plate_mesh(p: ExtendedProject, *, case:str, ks_kN_m3:float,
                          Ecm_MPa:float, grids:tuple[int,...]=(6,10,14),
                          nu:float=.20,dead_kPa:float=0.,source:str='') -> dict[str,Any]:
    """Confronta malhas; NÃO certifica convergência nas secções críticas EC2.

    Todas as malhas mantêm paredes e cargas físicas, mas picos Gauss nas
    descontinuidades podem não convergir. A decisão do projetista exige
    estudo adicional de zonas D e secções físicas.
    """
    if len(grids)<2 or len(set(grids))!=len(grids) or any(not isinstance(n,int) or not 4<=n<=40 for n in grids) or any(b<=a for a,b in zip(grids,grids[1:])):
        raise CorePlateError('Estudo de malha: indicar pelo menos duas grelhas distintas (4..40).')
    reports=[solve_core_plate(p,case=case,ks_kN_m3=ks_kN_m3,
                Ecm_MPa=Ecm_MPa,nx=n,ny=n,nu=nu,dead_kPa=dead_kPa,source=source)
             for n in grids]
    fields=('qmax_kPa','max_settlement_mm','max_abs_M11_kNm_m','max_abs_M22_kNm_m',
            'max_abs_M12_kNm_m','max_abs_Q13_kN_m','max_abs_Q23_kN_m')
    comparisons={}
    for field in fields:
        values=[float(getattr(r,field)) for r in reports]
        denom=max(abs(values[-1]),abs(values[-2]),1.e-9)
        comparisons[field]={'values':values,'relative_change_last':abs(values[-1]-values[-2])/denom}
    return {'status':'VERIFICAR — sem aprovação de convergência EC2',
            'foundation':p.name,'case':case,'mesh_sizes':list(grids),
            'results':[r.to_dict() for r in reports],
            'comparisons':comparisons,
            'notice':'O refinamento de M/Q nos pontos Gauss não demonstra secções críticas, '
                     'punçoamento, ancoragens, GEO EC7 ou convergência local das regiões D.'}
