"""Análise ELS EXPERIMENTAL da interação 3D com contacto vertical unilateral.

As placas ShellMITC4 e a viga elasticBeamColumn formam UM modelo 3D. A malha
é gerada para que os nós da viga coincidam com os pontos reais dos pilares,
mesmo quando as sapatas têm orientação independente e centros excêntricos.
As cargas pontuais verticais e momentos Mx/My são aplicados nesses nós; os
pesos das sapatas são distribuídos pelas áreas tributárias e o peso da viga
no ponto definido pelo projetista sobre a sua linha.

DOMÍNIOS: modo ENT vertical apenas Fz/Mx/My; modo opcional ASDimplex
com atrito (sem coesão), Fx/Fy/Mz sob parâmetros geotécnicos explícitos.
O contacto ASDimplex NÃO é ainda uma validação GEO nem dimensionamento EC2. NÃO é verificação de ELU GEO/STR nem dimensionamento EC2.
As cargas são em kN, kNm, as coordenadas em m; +Z ascendente.
"""
from __future__ import annotations

from dataclasses import dataclass
from math import hypot, isfinite
from typing import Sequence, Callable, Any

from .opensees_3d import Mesh3D, OpenSees3DResult, check_mesh
from .opensees_runtime import OPENSEES_LOCK
from .spatial_actions import PointWrench, resultant_3d, downward_weight
from .contact_friction_3d import FrictionContact3D, audit_friction_reactions
from .joint_transfer import audit_joint_transfer


@dataclass(frozen=True)
class CoupledLoadPlan:
    loads: tuple[tuple[int, tuple[float,float,float,float,float,float]], ...]
    # Resultante de TODAS as cargas (antes de distribuir os pesos)
    force_kN: tuple[float,float,float]
    moment_kNm: tuple[float,float,float]
    beam_midpoint: tuple[float,float] | None
    pad_weight_kN: tuple[float,float]
    beam_weight_kN: float
    beam_weight_tag: int | None


def _beam_midpoint(mesh:Mesh3D, weight_kN:float,
                   weight_xy: tuple[float,float] | None) -> tuple[float,float] | None:
    if weight_kN == 0:
        return None
    if mesh.beam_line_xy is None:
        raise ValueError('MEF 3D: posição da viga não definida.')
    a,b=mesh.beam_line_xy
    px,py = weight_xy if weight_xy is not None else ((a[0]+b[0])/2,(a[1]+b[1])/2)
    vx,vy=b[0]-a[0],b[1]-a[1]
    L2=vx*vx+vy*vy
    if L2<1e-8:raise ValueError('MEF 3D: viga de comprimento nulo.')
    u=((px-a[0])*vx+(py-a[1])*vy)/L2
    dev=abs((px-a[0])*vy-(py-a[1])*vx)/L2**.5
    if not (1e-5<u<1.-1e-5) or dev>1e-7:
        raise ValueError('MEF 3D: peso da viga fora do eixo ou sobre extremidade.')
    return float(px),float(py)


def build_coupled_load_plan(mesh:Mesh3D, *, column_actions:Sequence[PointWrench],
                            pad_weight_kN:tuple[float,float]=(0.,0.),
                            beam_weight_kN:float=0.,
                            beam_weight_xy:tuple[float,float] | None=None) -> CoupledLoadPlan:
    """Plano de montagem testável sem OpenSees: os pesos têm fecho em 6D.

    As cargas de pilares situam-se na posição física indicada pelo eixo da
    viga. Os momentos globais são preservados. Os braços de aplicação em Z
    só se podem reduzir ao plano da fundação se não existirem Fx/Fy.
    """
    check_mesh(mesh)
    if mesh.beam_line_xy is None:
        raise ValueError('MEF 3D conjunto: faltam os dois pontos reais dos pilares.')
    if len(column_actions)!=2 or len(pad_weight_kN)!=2:
        raise ValueError('MEF 3D: requer dois pilares e dois pesos de sapata.')
    all_vals=(*pad_weight_kN,beam_weight_kN)
    if not all(isfinite(float(v)) and float(v)>=0 for v in all_vals):
        raise ValueError('MEF 3D: pesos próprios não finitos ou negativos.')
    mid=_beam_midpoint(mesh,beam_weight_kN,beam_weight_xy)
    nodes={n.tag:n for n in mesh.nodes}
    load_dict:dict[int,list[float]]={}
    wrenches=[]
    def add(tag, vec):
        acc=load_dict.setdefault(tag,[0.]*6)
        for i,x in enumerate(vec):acc[i]+=float(x)
    for idx,(a,tag,xy) in enumerate(zip(column_actions,mesh.centers,mesh.beam_line_xy)):
        if any(not isfinite(float(v)) for vec in (a.point_m,a.force_kN,a.moment_kNm) for v in vec):
            raise ValueError('MEF 3D: ação com valor não finito.')
        if len(a.point_m)!=3 or len(a.force_kN)!=3 or len(a.moment_kNm)!=3:
            raise ValueError('MEF 3D: ações devem ter três componentes.')
        if hypot(a.point_m[0]-xy[0],a.point_m[1]-xy[1])>1e-7:
            raise ValueError('MEF 3D: pilar não coincide com o ponto de aplicação na viga.')
        n=nodes[tag]
        if hypot(n.x-xy[0],n.y-xy[1])>1e-7:
            raise ValueError('MEF 3D: nó estrutural da viga não coincide com o pilar.')
        fx,fy,fz=a.force_kN
        mx,my,mz=a.moment_kNm
        # Transferência estática do nível de ação z ao plano z=0.
        z=a.point_m[2]
        add(tag,(fx,fy,fz,mx-z*fy,my+z*fx,mz))
        wrenches.append(a)
    for k,w in enumerate(pad_weight_kN):
        area=mesh.pads[k].B*mesh.pads[k].L
        for node in mesh.nodes:
            if node.pad==k:
                add(node.tag,(0,0,-w*node.area/area,0,0,0))
        # Centro geométrico calculado diretamente das áreas tributárias.
        sub=[node for node in mesh.nodes if node.pad==k]
        cx=sum(node.area*node.x for node in sub)/area
        cy=sum(node.area*node.y for node in sub)/area
        wrenches.append(downward_weight('Peso sapata '+str(k),w,(cx,cy)))
    tag_mid=700000 if mid is not None else None
    if mid is not None:
        add(tag_mid,(0,0,-beam_weight_kN,0,0,0))
        wrenches.append(downward_weight('Peso viga',beam_weight_kN,mid))
    resultant=resultant_3d(wrenches)
    # Auditoria independente da montagem, incluindo momentos de forças.
    assembled=[]
    for tag,vec in load_dict.items():
        if tag==tag_mid: x,y=mid
        else: x,y=nodes[tag].x,nodes[tag].y
        assembled.append(PointWrench(str(tag),(x,y,0.),vec[:3],vec[3:]))
    assembled_result=resultant_3d(assembled)
    tol=max(1e-7,1e-10*sum(abs(x) for x in resultant.force_kN+resultant.moment_kNm))
    if any(abs(a-b)>tol for a,b in zip(resultant.force_kN+resultant.moment_kNm,
                                        assembled_result.force_kN+assembled_result.moment_kNm)):
        raise ArithmeticError('MEF 3D: montagem das ações não conserva as seis componentes.')
    return CoupledLoadPlan(tuple((tag,tuple(vals)) for tag,vals in sorted(load_dict.items())),
                           resultant.force_kN,resultant.moment_kNm,mid,
                           tuple(float(x) for x in pad_weight_kN),
                           float(beam_weight_kN),tag_mid)


def _finish_unilateral_steps(ops):
    """Complete the proportional load path from the last committed load factor."""
    if ops.analyze(10) == 0:
        return
    step = .05
    while True:
        factor = float(ops.getTime())
        if not isfinite(factor) or not 0 <= factor < 1. + 1e-10:
            raise ArithmeticError('MEF 3D: fator de carga inválido.')
        if factor >= 1. - 1e-10:
            return
        increment = min(step, 1. - factor)
        ops.integrator('LoadControl', increment)
        if ops.analyze(1) != 0:
            step = increment / 2
            if step < .1 / 128:
                raise ArithmeticError(f'MEF 3D: não convergiu a partir de {factor:.1%} da carga.')
        elif abs(float(ops.getTime()) - factor - increment) > 1e-9:
            raise ArithmeticError('MEF 3D: incremento de carga inconsistente.')
        else:
            step = min(.1, 2 * increment)


def solve_coupled_3d(mesh: Mesh3D, *, column_actions:Sequence[PointWrench],
                     Ecm_MPa:float,beam_b:float,beam_h:float,
                     pad_weight_kN:tuple[float,float]=(0.,0.),
                     beam_weight_kN:float=0.,
                     beam_weight_xy:tuple[float,float] | None=None,
                     nu:float=.20,
                     friction_contact:FrictionContact3D | None=None,
                     postprocess_callback: Callable[[Any], None] | None=None) -> OpenSees3DResult:
    """Executa o modelo 3D ELS, sem converter qualquer saída em aprovação EC2/EC7.

    Fx/Fy/Mz bloqueados por defeito; são montados apenas no contacto
    ASDimplex unilateral com atrito parametrizado. Nenhum modo aprova GEO.
    ks e kt exigem caracterização independente, nunca derivar de sigma_adm.
    """
    vals=(Ecm_MPa,beam_b,beam_h,nu)
    if not all(isfinite(float(v)) for v in vals) or min(Ecm_MPa,beam_b,beam_h)<=0 or not 0<nu<.49:
        raise ValueError('MEF 3D: material ou secção da viga inválida.')
    if friction_contact is not None:
        friction_contact.validate()
    plan=build_coupled_load_plan(mesh,column_actions=column_actions,
        pad_weight_kN=pad_weight_kN,beam_weight_kN=beam_weight_kN,
        beam_weight_xy=beam_weight_xy)
    # Guardar mesmo se horizontal resultante total nula: não se podem omitir
    # forças horizontais isoladas que transferem ações entre sapatas.
    bad=any(abs(a.force_kN[0])>1e-9 or abs(a.force_kN[1])>1e-9 or
            abs(a.moment_kNm[2])>1e-9 for a in column_actions)
    if bad and friction_contact is None:
        # Diagnóstico QUANTITATIVO da solicitação, não uma resistência do solo.
        # Mesmo para ΣFx=ΣFy=0, forças opostas nos pilares são transmitidas
        # pela viga e podem induzir esforços internos significativos.
        hx,hy,_=plan.force_kN
        mz=plan.moment_kNm[2]
        indiv='; '.join(
            f'{act.label}: Fx={act.force_kN[0]:.3f}, '
            f'Fy={act.force_kN[1]:.3f} kN, Mz={act.moment_kNm[2]:.3f} kNm'
            for act in column_actions)
        return OpenSees3DResult('NÃO APLICÁVEL',
            'Solicitações individuais: '+indiv+'. '
            f'Resultante global: Fx={hx:.3f}, Fy={hy:.3f} kN, '
            f'Mz={mz:.3f} kNm. '
            'Winkler vertical não fornece rigidez/resistência lateral ou '
            'torcional; não foi executada análise espacial destas ações. '
            'Requer parâmetros do terreno e verificação EC7 GEO.',
            mesh_nodes=len(mesh.nodes),mesh_shells=len(mesh.quads))
    if plan.force_kN[2] >= 0:
        return OpenSees3DResult('NÃO APLICÁVEL',
            'A resultante vertical incluindo os pesos é nula ou ascendente. '
            'Não existe equilíbrio comprimido sem ancoragem.',
            mesh_nodes=len(mesh.nodes),mesh_shells=len(mesh.quads))
    try:
        import openseespy.opensees as ops
    except (ImportError,OSError):
        return OpenSees3DResult('INDISPONÍVEL',
            'OpenSeesPy real não está instalado. Malha e ações foram auditadas, '
            'mas não existem resultados MEF.',
            mesh_nodes=len(mesh.nodes),mesh_shells=len(mesh.quads))

    E=Ecm_MPa*1000.0
    G=E/(2*(1+nu))
    A=beam_b*beam_h
    Iy=beam_b*beam_h**3/12.
    Iz=beam_h*beam_b**3/12.
    small,large=sorted((beam_b,beam_h))
    J=large*small**3*(1./3.-.21*small/large*(1.-small**4/(12*large**4)))
    if J<=0:raise ValueError('MEF 3D: constante de torção inválida.')
    b1,b2=mesh.centers
    # O contacto vertical não restringe os três modos rígidos no plano XY.
    # Fixar X/Y no primeiro apoio e APENAS a componente transversal mais
    # eficaz no segundo elimina a rotação rígida, sem criar encastramento
    # artificial de Rz no primeiro pilar.
    nmap={n.tag:n for n in mesh.nodes}
    dx=nmap[b2].x-nmap[b1].x
    dy=nmap[b2].y-nmap[b1].y
    transverse_dof=2 if abs(dx)>=abs(dy) else 1
    if max(abs(dx),abs(dy))<=1e-6:
        raise ValueError('MEF 3D: a viga não define orientação estável em XY.')
    beam_tags=(500001,500002) if plan.beam_midpoint is not None else (500001,)
    total_load=max(1.,abs(plan.force_kN[2]))
    with OPENSEES_LOCK:
        ops.wipe()
        try:
            ops.model('basic','-ndm',3,'-ndf',6)
            ops.section('ElasticMembranePlateSection',10,E,nu,mesh.pads[0].h,0.)
            ops.section('ElasticMembranePlateSection',11,E,nu,mesh.pads[1].h,0.)
            for n in mesh.nodes:
                # Um nó estrutural + um nó de terreno; nunca repetir a etiqueta.
                ops.node(n.tag,n.x,n.y,0.)
                ground=n.tag+100000
                ops.node(ground,n.x,n.y,0.)
                ops.fix(ground,1,1,1,1,1,1)
                if friction_contact is None:
                    ops.uniaxialMaterial('ENT',n.tag+200000,mesh.pads[n.pad].ks*n.area)
                    ops.element('zeroLength',n.tag+300000,ground,n.tag,
                                '-mat',n.tag+200000,'-dir',3)
                else:
                    # Ligação NORMAL-TANGENCIAL acoplada: sem contacto,
                    # não existe atrito; solo sem coesão por defeito.
                    # ASDimplex suporta nós de casca com 6 GDL em 3D.
                    # O modo IMPL-EX (-intType 1) é necessário para a
                    # convergência do teste real de ação horizontal.
                    # Não dispensa auditoria e validação independente.
                    ops.element('zeroLengthContactASDimplex',n.tag+300000,
                                ground,n.tag,
                                mesh.pads[n.pad].ks*n.area,
                                friction_contact.kt(n.pad)*n.area,
                                friction_contact.mu(n.pad),'-orient',0.,0.,1.,'-intType',1)
            # Restrições cinemáticas mínimas, SEM transmitir ações horizontais.
            # Apenas suprimem os modos de corpo rígido não suportados pelo solo.
            if friction_contact is None:
                ops.fix(b1,1,1,0,0,0,0)
                if transverse_dof==2:
                    ops.fix(b2,0,1,0,0,0,0)
                else:
                    ops.fix(b2,1,0,0,0,0,0)
            # Sem fixações artificiais quando o contacto gera o equilíbrio
            # horizontal; falta de rigidez/escorregamento => não convergência.
            for i,(pad,n1,n2,n3,n4) in enumerate(mesh.quads,1):
                ops.element('ShellMITC4',400000+i,n1,n2,n3,n4,10+pad)
            a,b=mesh.beam_line_xy
            if plan.beam_midpoint is not None:
                ops.node(plan.beam_weight_tag,*plan.beam_midpoint,0.)
                spans=((b1,plan.beam_weight_tag),(plan.beam_weight_tag,b2))
            else:
                spans=((b1,b2),)
            # vecxz vertical define de modo inequívoco os eixos locais.
            ops.geomTransf('Linear',1,0.,0.,1.)
            for tag,(i,j) in zip(beam_tags,spans):
                ops.element('elasticBeamColumn',tag,i,j,A,E,G,J,Iy,Iz,1)
            ops.timeSeries('Linear',1)
            ops.pattern('Plain',1,1)
            for tag,forces in plan.loads:
                if any(abs(f)>1e-14 for f in forces):
                    ops.load(tag,*forces)
            ops.constraints('Transformation')
            ops.numberer('RCM')
            try:ops.system('UmfPack')
            except Exception:ops.system('SparseGeneral','-piv')
            ops.test('NormUnbalance',max(1e-8,1e-9*total_load),100)
            ops.algorithm('Newton')
            ops.integrator('LoadControl',.1)
            ops.analysis('Static')
            _finish_unilateral_steps(ops)
            field=[]
            friction_audit=None
            if friction_contact is not None:
                if not callable(getattr(ops,'reactions',None)) or not callable(getattr(ops,'nodeReaction',None)):
                    raise ArithmeticError('Contacto 3D: API de reações OpenSees indisponível.')
                ops.reactions()
                measured={}
                for n in mesh.nodes:
                    raw=ops.nodeReaction(n.tag+100000)
                    if raw is None:
                        raise ArithmeticError(f'Contacto 3D: reação não disponível no nó {n.tag}.')
                    measured[n.tag]=tuple(float(v) for v in raw)
                friction_audit=audit_friction_reactions(mesh,plan,friction_contact,measured)
            pressure_map=(dict(friction_audit.pressure_kpa)
                          if friction_audit is not None else {})
            for node in mesh.nodes:
                d=ops.nodeDisp(node.tag)
                if len(d)<6 or not all(isfinite(float(x)) for x in d):
                    raise ArithmeticError('MEF 3D: deslocamentos ausentes/não finitos.')
                q=(pressure_map[node.tag] if friction_audit is not None
                   else mesh.pads[node.pad].ks*max(0.,-float(d[2])))
                field.append((node,q,float(d[2])))
            # Efeito da mola vertical no solo: reação ascendente aplicada à sapata.
            Rz=sum(n.area*q for n,q,_ in field)
            Mx=sum(n.area*q*n.y for n,q,_ in field)
            My=-sum(n.area*q*n.x for n,q,_ in field)
            ef=Rz+plan.force_kN[2]
            emx=Mx+plan.moment_kNm[0]
            emy=My+plan.moment_kNm[1]
            extent=max(1.,max(hypot(n.x,n.y) for n in mesh.nodes))
            ftol=max(.02,.005*total_load)
            mtol=max(.02,.005*total_load*extent)
            if friction_audit is None and (abs(ef)>ftol or abs(emx)>mtol or abs(emy)>mtol):
                raise ArithmeticError(f'MEF 3D: resíduos do solo ΔFz={ef:.4g}kN, '
                                      f'ΔMx={emx:.4g}kNm, ΔMy={emy:.4g}kNm.')
            # Avaliar TODOS os apoios artificiais. Um apoio transversal remoto
            # também pode mascarar cargas laterais, mesmo quando o primeiro
            # apoio não tem reação. Nunca converter isto em capacidade GEO.
            if friction_audit is None and hasattr(ops,'reactions') and hasattr(ops,'nodeReaction'):
                ops.reactions()
                for anchor in (b1,b2):
                    r=ops.nodeReaction(anchor)
                    if r is None:
                        continue  # adaptadores de teste antigos sem esta API
                    if len(r)<6 or not all(isfinite(float(v)) for v in r):
                        raise ArithmeticError('MEF 3D: reações numéricas não finitas.')
                    if (abs(float(r[0]))>ftol or abs(float(r[1]))>ftol
                            or abs(float(r[5]))>mtol):
                        raise ArithmeticError('MEF 3D: apoios artificiais absorveram '
                                              'Fx/Fy/Mz não representados pelo terreno.')
            c=[];qs=[]
            for k in (0,1):
                sub=[(node,q) for node,q,_ in field if node.pad==k]
                c.append(100.*sum(n.area for n,q in sub if q>1e-7)/sum(n.area for n,q in sub))
                qs.append(max(q for n,q in sub))
            local_forces=[]
            if hasattr(ops,'eleResponse'):
                for tag in beam_tags:
                    v=ops.eleResponse(tag,'localForce')
                    if v is not None and len(v)==12 and all(isfinite(float(x)) for x in v):
                        local_forces.append((tag,tuple(float(x) for x in v)))
            # Auditar ligação quando existirem ambos os vetores locais e globais.
            # Test doubles antigos podem não fornecer globalForce: sem auditoria,
            # nunca fingir que a transferência foi comprovada.
            beam_global=[]
            if hasattr(ops,'eleResponse'):
                for tag in beam_tags:
                    try:
                        v=ops.eleResponse(tag,'globalForce')
                    except Exception:
                        v=None
                    if v is not None and len(v)==12 and all(isfinite(float(x)) for x in v):
                        beam_global.append((tag,tuple(float(x) for x in v)))
            transfer=audit_joint_transfer(mesh,column_actions,local_forces,beam_global,
                beam_weight_kN=plan.beam_weight_kN,
                beam_midpoint=plan.beam_midpoint,
                beam_midpoint_tag=plan.beam_weight_tag)
            shell_forces=[]
            # ShellMITC4: quatro pontos de Gauss, oito resultantes por ponto.
            # Nunca converter um vetor truncado em cálculo EC2.
            if hasattr(ops,'eleResponse'):
                for i,(pad,*_) in enumerate(mesh.quads,1):
                    try:
                        raw=ops.eleResponse(400000+i,'stresses')
                    except Exception:
                        # Resultantes indisponíveis => SEM dimensionamento
                        # da(s) sapata(s), mas preservar a análise mecânica.
                        raw=None
                    if raw is not None and len(raw)==32 and all(isfinite(float(v)) for v in raw):
                        shell_forces.append((400000+i,pad,tuple(float(v) for v in raw)))
            profile=tuple((n.x,n.y,q,-1000*dz,n.pad) for n,q,dz in field)
            if friction_audit is not None:
                details=('MEF 3D com contacto acoplado ASDimplex sem coesão, '
                         'unilateral e com atrito parametrizado. '
                         f'Fonte declarada: {friction_contact.reference}. '
                         'Modelo experimental, NÃO verifica GEO, STR nem '
                         'assentamentos de longo prazo.')
            else:
                details=('MEF 3D com eixos dos pilares e placas XY originais, molas '
                         'verticais ENT. Inclui os pesos atribuídos; forças internas '
                         'elásticas da viga apenas indicativas. Não substitui EC2/EC7.')
            # Postprocessing only while the real OpenSees domain is still alive.
            # The callback is opt-in (one selected case), not run for all ELS/ELU.
            # A failure in visualization must not convert a validated numerical
            # response into a false successful plot or corrupt the solver state.
            if postprocess_callback is not None:
                postprocess_callback(ops)
            return OpenSees3DResult('EXECUTADO — VERIFICAR',details,True,
                len(mesh.nodes),len(mesh.quads),qs[0],qs[1],c[0],c[1],
                -1000*float(ops.nodeDisp(b1)[2]),-1000*float(ops.nodeDisp(b2)[2]),
                (friction_audit.force_error_kN[2] if friction_audit else ef),
                (friction_audit.moment_error_kNm[1] if friction_audit else emy),
                (friction_audit.moment_error_kNm[0] if friction_audit else emx),
                profile,beam_forces_local=tuple(local_forces),
                friction_ratio_peak=(friction_audit.peak_friction_ratio if friction_audit else None),
                shear_reactions_kN=(friction_audit.ground_shear_kN if friction_audit else None),
                global_force_error_kN=(friction_audit.force_error_kN if friction_audit else None),
                global_moment_error_kNm=(friction_audit.moment_error_kNm if friction_audit else None),
                shell_forces_local=tuple(shell_forces),
                joint_transfer_audit=transfer,
                pad_ground_wrenches=(friction_audit.pad_ground_wrenches if friction_audit else ()),
                ground_shear_nodes=(friction_audit.ground_shear_nodes if friction_audit else ()))
        finally:
            ops.wipe()
