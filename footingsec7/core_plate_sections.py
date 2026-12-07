"""Auditoria GEOMÉTRICA de secções de placa junto de paredes (experimental).

Não é uma verificação de resistência EC2. Os resultados ShellMITC4 são
amostrados por célula usando a média dos quatro Gauss, numa linha de corte
fisicamente localizada na face da parede e a d dessa face. As linhas que
intersetam outras paredes, são parciais ou ficam em regiões D são excluídas.

Unidades: Mnn kNm/m, Qn kN/m, resultantes integradas kNm e kN.
Rotação: n=(-ty,tx); Mnn = nx²M11+ny²M22+2nx ny M12;
Qn = nx Q13+ny Q23. A convenção de sinal vem do ShellMITC4.
"""
from __future__ import annotations
from dataclasses import asdict, dataclass
from math import hypot, isfinite
from typing import Any
from .core_plate_fem import CorePlateResult, CorePlateError, _case_rows
from .extended import ExtendedProject, WallSegment, validate_extended


@dataclass(frozen=True)
class WallSection:
    wall_index: int
    source_id: str
    side: str
    position: str
    offset_from_axis_m: float
    required_length_m: float
    evaluated_length_m: float
    status: str
    reason: str
    sample_count: int
    max_abs_Mnn_kNm_m: float | None = None
    max_abs_Mnt_kNm_m: float | None = None
    max_abs_Qn_kN_m: float | None = None
    integral_Mnn_kNm: float | None = None
    integral_Qn_kN: float | None = None
    critical_x_m: float | None = None
    critical_y_m: float | None = None


@dataclass(frozen=True)
class CoreSectionReview:
    status: str
    foundation: str
    case: str
    kind: str
    d_m: float
    cover_m: float
    phi_mm: float
    nx: int
    ny: int
    sections: tuple[WallSection, ...]
    notes: tuple[str, ...]

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


def _point_segment_distance(x:float,y:float,w:WallSegment)->float:
    dx=w.x2-w.x1;dy=w.y2-w.y1;ll=dx*dx+dy*dy
    if ll<=0:raise CorePlateError('Troço de parede de comprimento nulo.')
    t=max(0.,min(1.,((x-w.x1)*dx+(y-w.y1)*dy)/ll))
    return hypot(x-w.x1-t*dx,y-w.y1-t*dy)



def _segment_distance(a:tuple[float,float],b:tuple[float,float],
                      c:tuple[float,float],d:tuple[float,float])->float:
    """Distância entre SEGMENTOS completos, detetando cruzamentos sub-malha."""
    def cross(o,x,y):return (x[0]-o[0])*(y[1]-o[1])-(x[1]-o[1])*(y[0]-o[0])
    o1,o2,o3,o4=cross(a,b,c),cross(a,b,d),cross(c,d,a),cross(c,d,b)
    if o1*o2<=0 and o3*o4<=0:
        # Com segmentos colineares separados, a condição do produto não basta.
        if (min(a[0],b[0])<=max(c[0],d[0])+1e-12 and
            min(c[0],d[0])<=max(a[0],b[0])+1e-12 and
            min(a[1],b[1])<=max(c[1],d[1])+1e-12 and
            min(c[1],d[1])<=max(a[1],b[1])+1e-12):return 0.
    w1=WallSegment(c[0],c[1],d[0],d[1]);w2=WallSegment(a[0],a[1],b[0],b[1])
    return min(_point_segment_distance(*a,w1),_point_segment_distance(*b,w1),
               _point_segment_distance(*c,w2),_point_segment_distance(*d,w2))

def _cells_along_cut(x0:float,y0:float,x1:float,y1:float, B:float,L:float,
                     nx:int,ny:int):
    """Amostra integral de uma reta, partindo em TODAS as fronteiras de célula.

    Cada média dos quatro pontos Gauss corresponde a uma única célula, sem
    interpolação de valores entre regiões de malha nem extrapolação externa.
    """
    dx=x1-x0;dy=y1-y0;length=hypot(dx,dy)
    if length<1e-10:return []
    edges=[0.,1.]
    if abs(dx)>1e-14:
        for i in range(1,nx):
            t=(-B/2+B*i/nx-x0)/dx
            if 1e-10<t<1-1e-10:edges.append(t)
    if abs(dy)>1e-14:
        for j in range(1,ny):
            t=(-L/2+L*j/ny-y0)/dy
            if 1e-10<t<1-1e-10:edges.append(t)
    ordered=sorted(edges)
    unique=[ordered[0]]
    for t in ordered[1:]:
        if t-unique[-1]>1e-10:unique.append(t)
    output=[]
    for a,b in zip(unique,unique[1:]):
        t=(a+b)/2;x=x0+t*dx;y=y0+t*dy
        if not(-B/2-1e-9<=x<=B/2+1e-9 and -L/2-1e-9<=y<=L/2+1e-9):
            return []
        i=max(0,min(nx-1,int((x+B/2)/(B/nx))))
        j=max(0,min(ny-1,int((y+L/2)/(L/ny))))
        output.append((x,y,(b-a)*length,1+i*ny+j))
    return output


def _sample_section(p:ExtendedProject,result:CorePlateResult,w:WallSegment,
                    index:int,side:int,position:str,d:float,shells:dict[int,tuple[float,...]])->WallSection:
    axis=hypot(w.x2-w.x1,w.y2-w.y1)
    tx=(w.x2-w.x1)/axis;ty=(w.y2-w.y1)/axis
    nx,ny=-ty,tx
    # Secção longitudinal afastada das extremidades (potenciais regiões D):
    # comprimento mínimo é definido por corte explícito de cada ponta.
    end_trim=max(d,w.thickness)
    usable=axis-2*end_trim
    offset=w.thickness/2+(d if position=='corte_a_d' else 0.)
    sid='+' if side>0 else '-'
    kwargs=dict(wall_index=index+1,source_id=w.source_id,side=sid,position=position,
                offset_from_axis_m=offset,required_length_m=max(0.,usable),
                evaluated_length_m=0.,sample_count=0)
    if usable<=1e-8:
        return WallSection(**kwargs,status='NÃO AVALIÁVEL',reason='Troço demasiado curto para excluir extremidades/regiões D.')
    def point(s):
        return (w.x1+tx*s+side*nx*offset,w.y1+ty*s+side*ny*offset)
    x0,y0=point(end_trim);x1,y1=point(axis-end_trim)
    if any(not(-p.B/2+1e-8<=x<=p.B/2-1e-8 and -p.L/2+1e-8<=y<=p.L/2-1e-8)
           for x,y in ((x0,y0),(x1,y1))):
        return WallSection(**kwargs,status='NÃO AVALIÁVEL',reason='Secção física total ou parcialmente fora da base.')
    cells=_cells_along_cut(x0,y0,x1,y1,p.B,p.L,result.nx,result.ny)
    if not cells:
        return WallSection(**kwargs,status='NÃO AVALIÁVEL',reason='Sem células MEF admissíveis ao longo da secção.')
    # Evitar usar resultantes de placa através da zona de influência de
    # outra parede; não substituir um modelo da região D por esforço médio.
    for k,other in enumerate(p.walls):
        if k != index and _segment_distance((x0,y0),(x1,y1),
                     (other.x1,other.y1),(other.x2,other.y2)) < other.thickness/2+d-1e-8:
            return WallSection(**kwargs,status='NÃO AVALIÁVEL',reason='Secção atravessa a região D de outra parede.')
    mmax=mtmax=qmax=im=iq=0.;critical=(x0,y0)
    for x,y,ds,element in cells:
        tup=shells[element]
        # Formato stresses do ShellMITC4: 4 GP × [N11,N22,N12,M11,M22,M12,Q13,Q23]
        m11=sum(tup[8*g+3] for g in range(4))/4.
        m22=sum(tup[8*g+4] for g in range(4))/4.
        m12=sum(tup[8*g+5] for g in range(4))/4.
        q13=sum(tup[8*g+6] for g in range(4))/4.
        q23=sum(tup[8*g+7] for g in range(4))/4.
        mnn=nx*nx*m11+ny*ny*m22+2*nx*ny*m12
        mnt=nx*tx*m11+ny*ty*m22+(nx*ty+ny*tx)*m12
        qn=nx*q13+ny*q23
        im+=mnn*ds;iq+=qn*ds
        if abs(mnn)>mmax:
            mmax=abs(mnn);critical=(x,y)
        mtmax=max(mtmax,abs(mnt));qmax=max(qmax,abs(qn))
    coverage=sum(c[2] for c in cells)
    if abs(coverage-usable)>1e-7*max(1.,usable):
        return WallSection(**kwargs,status='NÃO AVALIÁVEL',reason='Comprimento amostrado não conservado.')
    return WallSection(**{**kwargs,'evaluated_length_m':coverage,'sample_count':len(cells)},
             status='TRIAGEM — VERIFICAR',reason='Média dos Gauss por célula; regiões D/ancoragem não verificadas.',
             max_abs_Mnn_kNm_m=mmax,max_abs_Mnt_kNm_m=mtmax,max_abs_Qn_kN_m=qmax,
             integral_Mnn_kNm=im,integral_Qn_kN=iq,
             critical_x_m=critical[0],critical_y_m=critical[1])


def review_core_plate_sections(p:ExtendedProject,result:CorePlateResult,*,
                               c_nom_m:float,phi_mm:float=10.)->CoreSectionReview:
    """Auditoria numérica ao longo de cortes reais, nunca OK regulamentar.

    Pressupõe armadura Øphi em 2 camadas ortogonais no intradorso e calcula
    a altura útil mais desfavorável. Não dimensiona, verifica ou aprova EC2.
    """
    validate_extended(p)
    from .core_plate_fem import project_signature
    if result.project_signature and result.project_signature!=project_signature(p):
        raise CorePlateError("Projeto alterado desde a análise; repita o MEF.")
    declared_kind,_=_case_rows(p,result.case)
    if result.kind!=declared_kind:raise CorePlateError('Tipo de combinação diferente das ações do projeto; repita o MEF.')
    if result.status!='EXECUTADO — VERIFICAR' or result.foundation!=p.name or result.kind not in ('ELU','ELS_C','ELS_F','ELS_QP'):
        raise CorePlateError('Os resultados do MEF não correspondem à fundação/combinação.')
    if result.n_shells!=result.nx*result.ny or len(result.shell_data)!=result.n_shells:
        raise CorePlateError('Dados dos elementos MEF incompletos; não se podem amostrar secções.')
    if len(result.mesh_data)!=(result.nx+1)*(result.ny+1) or abs(min(v[0] for v in result.mesh_data)+p.B/2)>1e-7 or abs(max(v[0] for v in result.mesh_data)-p.B/2)>1e-7 or abs(min(v[1] for v in result.mesh_data)+p.L/2)>1e-7 or abs(max(v[1] for v in result.mesh_data)-p.L/2)>1e-7:
        raise CorePlateError('A malha do resultado não corresponde à base atual; repita o MEF.')
    if not all(isfinite(float(v)) for v in (c_nom_m,phi_mm)) or c_nom_m<=0 or phi_mm<=0:
        raise CorePlateError('Recobrimento ou diâmetro inválidos.')
    # Duas camadas ortogonais com varão da mesma bitola no intradorso:
    d=p.h-c_nom_m-1.5*phi_mm/1000.
    if d<=0 or d>=p.h:raise CorePlateError('Altura útil insuficiente: confira h, cnom e Ø.')
    shells=dict(result.shell_data)
    if len(shells)!=result.n_shells or set(shells)!=set(range(1,result.n_shells+1)):
        raise CorePlateError('IDs dos elementos ShellMITC4 incompletos/duplicados.')
    if any(len(v)!=32 or not all(isfinite(float(x)) for x in v) for v in shells.values()):
        raise CorePlateError('Resultantes dos pontos de Gauss inválidas.')
    sections=[]
    for index,w in enumerate(p.walls,1):
        for side in (-1,1):
            for position in ('face','corte_a_d'):
                sections.append(_sample_section(p,result,w,index-1,side,position,d,shells))
    count=sum(s.status.startswith('TRIAGEM') for s in sections)
    return CoreSectionReview('SECÇÕES DE DIAGNÓSTICO — VERIFICAR',p.name,result.case,result.kind,
        d,c_nom_m,phi_mm,result.nx,result.ny,tuple(sections),(
        f'{count}/{len(sections)} secções com amostragem elegível; nenhuma constitui verificação resistente EC2.',
        'Momentos e esforços transversos provêm de médias dos 4 Gauss por célula; dependem de malha.',
        'Face da parede: diagnóstico de flexão; afastamento d: diagnóstico de corte unidirecional.',
        'A secção é encurtada em max(d, espessura) junto de cada extremidade: regiões D excluídas.',
        'Não valida punçoamento, secções junto a cantos/interseções, torção, ancoragem, fendilhação ou EC7.',
        'A direção normal é convencionada com a orientação da polilinha; rever os sinais do MEF.',
    ))


def compare_core_section_mesh(p:ExtendedProject, results:list[CorePlateResult],*,
                              c_nom_m:float,phi_mm:float=10.)->dict[str,Any]:
    """Comparação de secções FÍSICAS fixas entre malhas, sem aprovação automática."""
    if len(results)<2 or len({(r.nx,r.ny) for r in results})!=len(results):
        raise CorePlateError('São necessários dois ou mais modelos com malhas distintas.')
    if any(b.nx<a.nx or b.ny<a.ny for a,b in zip(results,results[1:])):
        raise CorePlateError('As malhas devem ser apresentadas por refinamento crescente em X e Y.')
    if len({r.ks_kN_m3 for r in results})!=1 or len({r.analysis_signature for r in results})!=1:
        raise CorePlateError('Comparação exige os mesmos parâmetros, geometria e ações de análise.')
    reviews=[review_core_plate_sections(p,r,c_nom_m=c_nom_m,phi_mm=phi_mm) for r in results]
    if len({(r.foundation,r.case,r.kind) for r in reviews})!=1:
        raise CorePlateError('Comparação exige mesma fundação, caso e tipo de combinação.')
    data=[]
    for j,latest in enumerate(reviews[-1].sections):
        all_sec=[review.sections[j] for review in reviews]
        if any(s.status!='TRIAGEM — VERIFICAR' for s in all_sec):
            data.append({'wall_index':latest.wall_index,'side':latest.side,'position':latest.position,
                         'status':'SEM COMPARAÇÃO — secção inelegível numa malha'})
            continue
        metrics={}
        for attr in ('max_abs_Mnn_kNm_m','max_abs_Mnt_kNm_m','max_abs_Qn_kN_m','integral_Mnn_kNm','integral_Qn_kN'):
            values=[float(getattr(s,attr)) for s in all_sec]
            base=max(abs(values[-1]),abs(values[-2]),1e-9)
            changes=[abs(b-a) for a,b in zip(values,values[1:])]
            relative=[v/max(abs(a),abs(b),1e-9) for a,b,v in zip(values,values[1:],changes)]
            metrics[attr]={'values':values,'relative_change_last':abs(values[-1]-values[-2])/base,
                           'absolute_changes':changes,'relative_changes':relative}

        data.append({'wall_index':latest.wall_index,'side':latest.side,'position':latest.position,
                     'status':'COMPARAÇÃO NUMÉRICA — VERIFICAR','metrics':metrics})
    return {'status':'CONVERGÊNCIA NÃO CERTIFICADA — VERIFICAR',
            'provenance':('REGISTADA' if all(r.analysis_signature for r in results) else 'LEGADA — parâmetros completos não rastreáveis'),
            'case':reviews[-1].case,'meshes':[[r.nx,r.ny] for r in results],
            'd_m':reviews[-1].d_m,'comparisons':data,
            'notes':'Comparar variáveis na mesma secção física é necessário mas não suficiente. '
                    'Requer validação independente das regiões D, corte, punçoamento e EC7.'}

@dataclass(frozen=True)
class OneWayShearScreen:
    wall_index: int
    source_id: str
    side: str
    status: str
    v_ed_max_kN_m: float | None
    v_rdc_kN_m: float | None
    ratio: float | None
    reason: str


@dataclass(frozen=True)
class CoreShearScreenReport:
    status: str
    case: str
    reference: str
    reinforcement_mm2_m: float
    d_mm: float
    screens: tuple[OneWayShearScreen, ...]
    limitations: tuple[str, ...]

    def to_dict(self)->dict[str,Any]:return asdict(self)


def screen_core_one_way_shear(review:CoreSectionReview,*,
                              longitudinal_As_mm2_m:float,materials)->CoreShearScreenReport:
    """EC2 §6.2.2: apenas comparação NUMÉRICA NECESSÁRIA a d da face.

    Exige armadura longitudinal EFETIVAMENTE especificada. Sem ancoragem,
    fendilhação, distribuição de VEd independente ou convergência de malha,
    até rácio inferior a 1 nunca produz aprovação de resistência.
    """
    from .foundation import shear_resistance_vrdc
    if review.kind!='ELU':
        raise CorePlateError('Comparação EC2 de corte apenas para combinações ELU.')
    As=float(longitudinal_As_mm2_m)
    if not isfinite(As) or As<=0 or As>20000:
        raise CorePlateError('As longitudinal efetivamente prevista inválida; informe mm²/m.')
    d_mm=review.d_m*1000.
    if not all(isfinite(float(getattr(materials,k))) and float(getattr(materials,k))>0
               for k in ('fck','fyk','gamma_c')):
        raise CorePlateError('Materiais EC2 inválidos para a triagem de corte.')
    vrdc,_,_=shear_resistance_vrdc(As,d_mm,materials)
    screens=[]
    for s in review.sections:
        if s.position!='corte_a_d':continue
        if s.status!='TRIAGEM — VERIFICAR' or s.max_abs_Qn_kN_m is None:
            screens.append(OneWayShearScreen(s.wall_index,s.source_id,s.side,'NÃO AVALIÁVEL',
                 None,None,None,s.reason))
        else:
            ratio=s.max_abs_Qn_kN_m/vrdc
            label=('EXCEDÊNCIA NUMÉRICA — REVER' if ratio>1. else
                   'SEM EXCEDÊNCIA NUMÉRICA — VERIFICAR')
            screens.append(OneWayShearScreen(s.wall_index,s.source_id,s.side,label,
                 s.max_abs_Qn_kN_m,vrdc,ratio,
                 'Qn de média dos Gauss, não de equilíbrio independente; depende da malha.'))
    if not any(s.ratio is not None for s in screens):overall='NÃO AVALIÁVEL'
    elif any(s.ratio is not None and s.ratio>1 for s in screens):overall='EXCEDÊNCIA INDICATIVA — REVER'
    else:overall='TRIAGEM — VERIFICAR'
    return CoreShearScreenReport(overall,review.case,'NP EN 1992-1-1 §6.2.2 (modelo EC2 utilizado no programa)',
            As,d_mm,tuple(screens),(
            'A armadura informada não teve ancoragem nem disponibilidade ao longo do corte confirmadas.',
            'Os esforços Qn não são VEd obtido de equilíbrio do balanço físico em regime não linear.',
            'A relação numérica <=1 NÃO garante verificação EC2; não se verifica VRd,max, punçoamento nem regiões D.',
            'Pressões/assentamentos e capacidade GEO EC7 não validados pelo modelo de placa.',
            ))
