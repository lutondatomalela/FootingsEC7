"""Benchmark INDEPENDENTE de placas ShellMITC4: Navier (Kirchhoff–Love).

Solução analítica de placa rectangular simplesmente apoiada nos quatro bordos
sob q uniforme. Não utiliza fundações, contacto ou resultados MEF no cálculo de
referência; separa erro de discretização, efeito de deformação transversal da
teoria de Mindlin/Reissner e erros de convenção da pós-recuperação.

Fontes: Timoshenko & Woinowsky-Krieger (1959), Theory of Plates and Shells,
2nd ed., cap. 4, soluções de Navier; OpenSees ShellMITC4/ElasticMembranePlateSection
(docs.openseespy.org / SRC/element/shell/ShellMITC4.cpp). As tolerâncias são
critérios de auditoria INTERNA e NÃO limites do EC2/EC7.
"""
from __future__ import annotations
from math import sin, pi, isfinite


def navier_center(*, a_m=4., b_m=4., h_m=.10, E_kN_m2=33e6,
                  nu=.2, q_kN_m2=10., odd_terms=41):
    """w (positivo para baixo), Mxx/Myy de flexão positiva em (a/2,b/2).

    Navier: D∇⁴w=q, w=sum[16q/(π⁶Dmn(m²/a²+n²/b²)²) sin(mπx/a)sin(nπy/b)].
    Momentos positivos segundo Mx=-D(w_xx+nu*w_yy), My análogo.
    """
    vals=(a_m,b_m,h_m,E_kN_m2,nu,q_kN_m2)
    if (not all(isfinite(float(v)) for v in vals) or min(a_m,b_m,h_m,E_kN_m2,q_kN_m2)<=0
            or not -1.<nu<.49 or type(odd_terms)!=int or not 5<=odd_terms<=151):
        raise ValueError('Parâmetros inválidos do benchmark analítico de Navier.')
    D=E_kN_m2*h_m**3/(12*(1-nu**2))
    sw=smx=smy=0.
    for m in range(1,odd_terms+1,2):
        for n in range(1,odd_terms+1,2):
            cross=sin(m*pi/2)*sin(n*pi/2)
            inv=(m/a_m)**2+(n/b_m)**2
            coeff=cross/(m*n*inv*inv)
            sw+=coeff
            smx+=coeff*((m/a_m)**2+nu*(n/b_m)**2)
            smy+=coeff*((n/b_m)**2+nu*(m/a_m)**2)
    return {'w_center_down_m':16*q_kN_m2/(pi**6*D)*sw,
            'Mxx_center_positive_kNm_m':16*q_kN_m2/pi**4*smx,
            'Myy_center_positive_kNm_m':16*q_kN_m2/pi**4*smy,
            'D_kNm':D,'terms_per_dimension':(odd_terms+1)//2,
            'source':'Timoshenko & Woinowsky-Krieger (1959), solução de Navier',
            'reference_theory':'Kirchhoff–Love, sem deformação por corte transversal'}


def run_opensees_ss_plate(*, nx=12, ny=None, a_m=4., b_m=4., h_m=.10,
                           E_kN_m2=33e6, nu=.2, q_kN_m2=10.):
    """Problema MEF SIMPLESMENTE APOIADO, sem solo ou vigas.

    Impõe w=0 no bordo, restringe u/v e rotação drilling Rz em todos os nós;
    deixa Rx/Ry livres. Acções q são repartidas como cargas nodais equivalentes
    numa malha rectangular. As reacções verticais são verificadas globalmente.
    No OpenSees Linear, a consulta de 'forces' ANTES de 'stresses' actualiza a
    resposta do elemento; a regressão impede ler secções nulas/desactualizadas.
    """
    if ny is None:ny=nx
    if any(type(v)!=int or v<4 or v>48 or v%2 for v in (nx,ny)):
        raise ValueError('nx/ny devem ser pares entre 4 e 48.')
    navier_center(a_m=a_m,b_m=b_m,h_m=h_m,E_kN_m2=E_kN_m2,
                  nu=nu,q_kN_m2=q_kN_m2)
    try:
        import openseespy.opensees as ops
    except ImportError as exc:
        raise RuntimeError('OpenSeesPy real indisponível; ensaio não executado.') from exc
    ops.wipe()
    try:
        ops.model('basic','-ndm',3,'-ndf',6)
        ops.section('ElasticMembranePlateSection',1,E_kN_m2,nu,h_m,0.)
        nd={}; el={}; loads={}; edges=[]
        for j in range(ny+1):
            for i in range(nx+1):
                tag=1+i+(nx+1)*j
                ops.node(tag,a_m*i/nx,b_m*j/ny,0.)
                on_edge=(i==0 or i==nx or j==0 or j==ny)
                ops.fix(tag,1,1,int(on_edge),0,0,1)
                nd[i,j]=tag;loads[tag]=0.
                if on_edge:edges.append(tag)
        for j in range(ny):
            for i in range(nx):
                tag=1001+i+nx*j
                corner=(nd[i,j],nd[i+1,j],nd[i+1,j+1],nd[i,j+1])
                ops.element('ShellMITC4',tag,*corner,1)
                el[i,j]=tag
                for node in corner:
                    loads[node]-=q_kN_m2*a_m*b_m/(nx*ny*4)
        ops.timeSeries('Linear',1)
        ops.pattern('Plain',1,1)
        for node,w in loads.items():ops.load(node,0.,0.,w,0.,0.,0.)
        ops.constraints('Plain');ops.numberer('RCM');ops.system('UmfPack')
        ops.test('NormUnbalance',1e-9,40);ops.algorithm('Linear')
        ops.integrator('LoadControl',1.);ops.analysis('Static')
        status=ops.analyze(1)
        if status!=0:raise RuntimeError(f'OpenSeesPy não convergiu: {status}')
        w=-float(ops.nodeDisp(nd[nx//2,ny//2],3))
        mx=my=mxy=0.
        for i in (nx//2-1,nx//2):
            for j in (ny//2-1,ny//2):
                tag=el[i,j]
                # IMPORTANTÍSSIMO: recalcular forças internas antes de ler secções.
                forces=ops.eleResponse(tag,'forces')
                if forces is None or len(forces)!=24 or any(not isfinite(float(v)) for v in forces):
                    raise RuntimeError(f'Element {tag}: resposta interna incompleta.')
                stresses=ops.eleResponse(tag,'stresses')
                if stresses is None or len(stresses)!=32:
                    raise RuntimeError(f'Element {tag}: resposta de Gauss inválida.')
                mx+=sum(float(stresses[8*k+3]) for k in range(4))/16
                my+=sum(float(stresses[8*k+4]) for k in range(4))/16
                mxy+=sum(float(stresses[8*k+5]) for k in range(4))/16
        ops.reactions()
        rz=sum(float(ops.nodeReaction(node,3)) for node in edges)
        result={'mesh':[nx,ny],'w_center_down_m':w,'Mxx_center_signed_kNm_m':mx,
                'Myy_center_signed_kNm_m':my,'Mxy_center_signed_kNm_m':mxy,
                'total_applied_kN':q_kN_m2*a_m*b_m,'reaction_up_kN':rz,
                'relative_vertical_balance':abs(rz-q_kN_m2*a_m*b_m)/(q_kN_m2*a_m*b_m),
                'moment_sign_convention':'ShellMITC4 restitui momento negativo para flecha para baixo neste ensaio'}
        if not all(isfinite(v) for v in result.values() if isinstance(v,(float,int))):
            raise RuntimeError('Resultados não finitos no benchmark OpenSees.')
        return result
    finally:
        ops.wipe()


def compare_navier(*,meshes=(8,12,16),**kwargs):
    """Compara com referencial ANALÍTICO, e não com outro MEF.

    A aceitação verifica apenas este problema elástico simplesmente apoiado.
    Não classifica ligações de fundação ou regiões D.
    """
    if len(meshes)<3 or any(type(x)!=int or x%2 or x<4 for x in meshes) or any(x>=y for x,y in zip(meshes,meshes[1:])):
        raise ValueError('Pelo menos três malhas pares crescentes são obrigatórias.')
    ref=navier_center(**kwargs)
    runs=[]
    for n in meshes:
        r=run_opensees_ss_plate(nx=n,ny=n,**{k:v for k,v in kwargs.items() if k!='odd_terms'})
        r['relative_error_w']=abs(r['w_center_down_m']-ref['w_center_down_m'])/ref['w_center_down_m']
        # OpenSees sign: momento da secção para q negativo é negativo no benchmark.
        r['relative_error_Mxx']=abs(-r['Mxx_center_signed_kNm_m']-ref['Mxx_center_positive_kNm_m'])/ref['Mxx_center_positive_kNm_m']
        r['relative_error_Myy']=abs(-r['Myy_center_signed_kNm_m']-ref['Myy_center_positive_kNm_m'])/ref['Myy_center_positive_kNm_m']
        runs.append(r)
    final=runs[-1]
    checks={'equilibrio':all(r['relative_vertical_balance']<=1e-7 for r in runs),
            'flecha_3pct':final['relative_error_w']<=.03,
            'momento_x_3pct':final['relative_error_Mxx']<=.03,
            'momento_y_3pct':final['relative_error_Myy']<=.03,
            'momento_converge':final['relative_error_Mxx']<runs[0]['relative_error_Mxx'],
            'simetria':all(abs(r['Mxx_center_signed_kNm_m']-r['Myy_center_signed_kNm_m'])<=1e-6 for r in runs)}
    return {'status':'BENCHMARK ELÁSTICO CONFORME' if all(checks.values()) else 'BENCHMARK NÃO CONFORME',
            'reference':ref,'runs':runs,'checks':checks,
            'criteria':'Tolerâncias internas de 3 %; NÃO são parâmetros normativos.',
            'scope':'Placa elástica simplesmente apoiada, sem solo, sem fissuração e sem regiões D.',
            'bibliography_ids':['B1','B2','B3']}
