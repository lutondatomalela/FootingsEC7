"""EC2/EC7 traceable screening of the experimental continuous network.

The rules are first-generation Portuguese editions supplied for the project.
No automatic approval, no conversion of service pressure into GEO resistance.
References are identifiers, not copies of standards. Parameters are explicitly
labelled as normative, project input or internal trial.
"""
from math import isfinite, pi, sqrt, atan, tan, radians, degrees
from collections import Counter
from shapely.geometry import box, Point
from shapely.affinity import rotate, translate
import numpy as np
from .foundation import concrete_properties
from .foundation_network import NetworkError
from .network_continuous_convergence import summarize_case
from .soil_limit import is_sls_limit, validate_limit

EC2='NP EN 1992-1-1:2010 + A1:2019 (Anexo Nacional PT)'
EC7='NP EN 1997-1:2010 + A1:2016 + Errata 1:2019 (Anexo Nacional PT)'


def row(symbol, label, value, unit, standard, clause, expression, origin):
    if isinstance(value,(int,float)) and not isfinite(value):raise ValueError('Parâmetro não finito.')
    return dict(symbol=symbol,label=label,value=value,unit=unit,standard=standard,clause=clause,expression=expression,origin=origin)


def ec2_parameters(mat):
    """Only normal-strength concrete; alpha_ct=1 per EC2 NA.2.2. Material
    safety factors are read from project, not silently imposed."""
    if not 12<=mat.fck<=50 or not all(isfinite(x) and x>0 for x in (mat.fyk,mat.gamma_c,mat.gamma_s,mat.alpha_cc,mat.crack_width_limit_mm)) or mat.alpha_cc>1:
        raise ValueError('EC2: materiais fora do domínio.')
    cp=concrete_properties(mat);nu=1-mat.fck/250;out=[]
    def add(s,l,v,u,c,e,o='EC2 / NA PT'):out.append(row(s,l,v,u,EC2,c,e,o))
    add('fck','Resistência característica à compressão',mat.fck,'MPa','3.1.2; Quadro 3.1','entrada','Projeto')
    add('fyk','Tensão característica de cedência',mat.fyk,'MPa','3.2.2','entrada','Projeto')
    add('gamma_c','Coeficiente parcial do betão',mat.gamma_c,'—','2.4.2.4; Quadro 2.1N','entrada','Projeto; confirmar situação de cálculo')
    add('gamma_s','Coeficiente parcial do aço',mat.gamma_s,'—','2.4.2.4; Quadro 2.1N','entrada','Projeto; confirmar situação de cálculo')
    add('alpha_cc','Coeficiente de resistência à compressão',mat.alpha_cc,'—','3.1.6(1)P; NA.2.2','entrada','Projeto')
    add('fcd','Resistência de cálculo à compressão',cp['fcd'],'MPa','3.1.6(1)P','3.15: alpha_cc fck / gamma_c')
    add('fctm','Resistência média à tração',cp['fctm'],'MPa','3.1.2; Quadro 3.1','0.30 fck^(2/3)')
    add('fctd','Resistência de cálculo à tração',cp['fctd'],'MPa','3.1.6(2)P; NA.2.2','3.16: alpha_ct=1; 0.7 fctm / gamma_c')
    add('fyd','Tensão de cálculo de cedência',cp['fyd'],'MPa','3.2.7','fyk / gamma_s')
    add('nu_prime','Redução de resistência das escoras',nu,'—','6.5.2(2); NA.2.2','6.57N: 1-fck/250')
    add('sigma_strut_cracked','Limite de tensão da escora fendilhada',.6*nu*cp['fcd'],'MPa','6.5.2(2)','6.56: 0.6 nu_prime fcd')
    for key,k,expr,desc in [('CCC',1.,'6.60','Nó comprimido'),('CCT',.85,'6.61','Nó com tirante numa direção'),('CTT',.75,'6.62','Nó com tirantes em várias direções')]:
        add('k_'+key,'Coeficiente nodal '+key,k,'—','6.5.4(4); NA.2.2',expr)
        add('sigma_'+key,desc+' — tensão limite',k*nu*cp['fcd'],'MPa','6.5.4(4); NA.2.2',expr+': k nu_prime fcd')
    add('C_Rdc','Coeficiente da resistência ao corte/punçoamento sem armadura',.18/mat.gamma_c,'—','6.2.2(1); 6.4.4(1); NA.2.2','0.18/gamma_c')
    add('k1_shear','Coeficiente de tensão normal — corte',.15,'—','6.2.2(1); NA.2.2','6.2a, 6.2b')
    add('k1_punch','Coeficiente de tensão normal — punçoamento de lajes',.1,'—','6.4.4(1); NA.2.2','6.47; não transferir para 6.50 de sapatas')
    add('kmax','Fator limitativo de armadura de punçoamento',1.5,'—','6.4.5(1); A1:2019; NA.2.2','6.52: vRd,cs <= kmax vRd,c')
    add('phi_min_footing','Diâmetro mínimo das armaduras de sapatas',10.,'mm','9.8.2.1(1); NA.2.3 k)','10 mm')
    add('wk_lim','Limite de largura de fendas',mat.crack_width_limit_mm,'mm','7.3.1; Quadro 7.1N','entrada','Projeto; exposição e combinação a confirmar')
    return out


def anchorage_reference(mat,phi_mm,eta1,sigma_sd_MPa):
    """EC2 8.2–8.6: tension only, alpha1..5 = 1 (no reductions)."""
    if not all(isfinite(x) for x in (phi_mm,eta1,sigma_sd_MPa)) or not 0<phi_mm<=40 or eta1 not in (.7,1.) or sigma_sd_MPa<0:raise ValueError('EC2: aderência fora do âmbito.')
    cp=concrete_properties(mat)
    if sigma_sd_MPa>cp['fyd']+1e-8:raise ValueError('EC2: tensão superior a fyd.')
    eta2=1. if phi_mm<=32 else (132-phi_mm)/100;fbd=2.25*eta1*eta2*cp['fctd'];lb=phi_mm*sigma_sd_MPa/(4*fbd);minimum=max(.3*lb,10*phi_mm,100.)
    return dict(phi_mm=phi_mm,sigma_sd_MPa=sigma_sd_MPa,eta1=eta1,eta2=eta2,fbd_MPa=fbd,lb_rqd_mm=lb,lb_min_mm=minimum,lbd_mm=max(lb,minimum),alpha=[1.]*5,standard=EC2,clause='8.4.2–8.4.4; NA.4.2 f)',expressions=['8.2','8.3','8.4','8.6'],status='REFERÊNCIA; sem trajeto individual verificado')


def trial_footing(mat,h_m,cover_m,phi_mm,spacing_mm):
    """Uniform orthogonal two-layer trial; not adopted, no demand validation.
    Reference shear and punching strengths with zero axial stress."""
    if not all(isfinite(x) and x>0 for x in (h_m,cover_m,phi_mm,spacing_mm)) or phi_mm<10 or spacing_mm-phi_mm<max(20.,phi_mm,mat.max_aggregate_mm+5):raise ValueError('EC2: armadura experimental inválida.')
    h=h_m*1000;c=cover_m*1000;dx=h-c-phi_mm/2;dy=dx-phi_mm;d=(dx+dy)/2
    if min(dx,dy)<=0 or h-2*(c+2*phi_mm)<max(20.,phi_mm,mat.max_aggregate_mm+5):raise ValueError('EC2: camadas sem espaço.')
    cp=concrete_properties(mat);As=pi*phi_mm**2/4*1000/spacing_mm;rho=min(.02,As/1000/sqrt(dx*dy));k=min(2.,1+sqrt(200/d));vmin=.035*k**1.5*sqrt(mat.fck);vbase=max(.18/mat.gamma_c*k*(100*rho*mat.fck)**(1/3),vmin)
    axes=[]
    for direction,dd in [('X',dx),('Y',dy)]:
        amin=max(.26*cp['fctm']/mat.fyk,.0013)*1000*dd;z=.9*dd;x=As*cp['fyd']/(cp['eta']*cp['fcd']*1000*cp['lambda']);mr=As*cp['fyd']*(dd-cp['lambda']*x/2)/1e6
        kk=min(2.,1+sqrt(200/dd));rr=min(.02,As/(1000*dd));v=max(.18/mat.gamma_c*kk*(100*rr*mat.fck)**(1/3),.035*kk**1.5*sqrt(mat.fck));axes.append(dict(axis=direction,d_mm=dd,As_min_mm2_m=amin,As_mm2_m=As,MRd_pure_bending_kNm_m=mr if x<=.45*dd else None,VRdc_zero_axial_kN_m=v*dd,clause='6.1; 6.2.2(1); 9.2.1.1(1); 9.8.2.1',minimum_area_comparison=As>=amin))
    return dict(phi_mm=phi_mm,spacing_mm=spacing_mm,cover_mm=c,d_mean_mm=d,As_mm2_m=As,rho_l=rho,k=k,vmin_MPa=vmin,vRd_base_MPa=vbase,axes=axes,standard=EC2,clause='6.4.4(1)–(2), 6.47, 6.50',status='ARMADURA DE ENSAIO — NÃO ADOTADA',design_eligible=False)


def punching_contours(field,pad,geo,trial):
    """Actual concrete union clipped around column. Aggregate wrench, not
    beta or a local stress. No use of u0 if support not contained."""
    if geo.column_shape!='rectangular':raise NetworkError('Punçoamento T3: triagem apenas para pilar retangular.')
    face=box(geo.column_offset_x-geo.bx/2,geo.column_offset_y-geo.ly/2,geo.column_offset_x+geo.bx/2,geo.column_offset_y+geo.ly/2)
    face=translate(rotate(face,pad.angle_deg,origin=(0,0)),pad.x,pad.y);origin=np.asarray(face.centroid.coords[0]);base=field.plates[field.by_pad[pad.name]]
    if not base.buffer(1e-8).covers(face):raise NetworkError('Punçoamento T3: face não contida na sapata.')
    d=trial['d_mean_mm']/1000;rows=[]
    for multiple in (.5,1.,1.5,2.):
        a=multiple*d;contour=face.buffer(a,quad_segs=64);region=contour.intersection(field.domain);line=contour.boundary.intersection(field.domain).difference(field.domain.boundary.buffer(1e-8));u=line.length
        if u<=1e-8:raise NetworkError('Punçoamento T3: perímetro interior nulo.')
        ext=field.physical(region,origin);w=ext['applied']+ext['ground_reconstructed'];vr=trial['vRd_base_MPa']*2*d/a;mean=abs(w[2])/(u*d*1000)
        rows.append(dict(a_over_d=multiple,a_m=a,u_physical_m=u,area_m2=region.area,outside_footing_area_m2=region.difference(base).area,vertical_reaction_kN=ext['ground_reconstructed'][2],vertical_applied_kN=ext['applied'][2],external_wrench_at_column=w.tolist(),mean_abs_shear_MPa=mean,vRd_c_reference_MPa=vr,standard=EC2,clause='6.4.2; 6.4.3; 6.4.4(2), 6.48–6.51',status='POR VERIFICAR — beta, tensão normal, armadura e mecanismo resistente não qualificados',design_eligible=False))
    return rows


def geo_parameters(soil):
    """NA PT: DA1 C1/C2; values for buildings, not action-generation proof."""
    if not isfinite(soil.phi_k_deg) or not 0<=soil.phi_k_deg<90:raise ValueError('EC7: ângulo inválido.')
    out=[]
    for combo,g,q,m,cu in [('C1',1.35,1.5,1.,1.),('C2',1.,1.3,1.25,1.4)]:
        out.append(dict(combination=combo,sets='A1+M1+R1' if combo=='C1' else 'A2+M2+R1',gamma_G_unf=g,gamma_G_fav=1.,gamma_Q_unf=q,gamma_Q_fav=0.,gamma_tan_phi=m,gamma_c_effective=m,gamma_cu=cu,gamma_gamma=1.,gamma_Rv=1.,gamma_Rh=1.,phi_d_deg=degrees(atan(tan(radians(soil.phi_k_deg))/m)),standard=EC7,clause='2.4.7.3.4.2; Anexo A Quadros A.3–A.5; NA–2.4.7.3.2(3)P, NA–2.4.7.3.3(2)P, NA–2.4.7.3.4.1(1)P'))
    return out


def coverage(requested, actual):
    w=Counter(tuple(x) for x in requested);a=Counter(tuple(x) for x in actual)
    return dict(expected=sum(w.values()),actual=sum(a.values()),missing=[list(x) for x in sorted((w-a).elements())],unexpected=[list(x) for x in sorted((a-w).elements())],complete=bool(w) and w==a and max(w.values())==1)


def service_screen(summary,soil,*,dry_base_confirmed=False):
    validate_limit(soil)
    if summary['kind'] not in ('ELS_QP','ELS_F','ELS_C'):return []
    out=[]
    for pad,m in summary['metrics'].items():
        if not isfinite(m['q_peak_kPa']) or not isfinite(m['sample_settlement_max_mm']):raise ValueError('EC7: resposta não finita.')
        q=m['q_peak_kPa'];limit=None;status='POR VERIFICAR — base da pressão/limite não demonstrada';comparison=None
        if is_sls_limit(soil) and dry_base_confirmed and soil.sigma_adm_type=='gross':
            limit=soil.sigma_adm_kpa;comparison=q/limit;status='EXCEDE LIMITE INTRODUZIDO — TRIAGEM' if comparison>1 else 'DENTRO DO LIMITE INTRODUZIDO — TRIAGEM'
        out.append(dict(pad=pad,case=summary['case'],kind=summary['kind'],check='Pressão de contacto em ELS',value=q,limit=limit,unit='kPa',utilization=comparison,standard=EC7,clause='6.6.1; critério de serviço definido pelo projeto (não é Rd de 6.5.2)',status=status,design_eligible=False,documented_limit=bool(soil.sigma_adm_source)))
        s=max(0.,m['sample_settlement_max_mm']);sl=soil.settlement_limit_mm
        out.append(dict(pad=pad,case=summary['case'],kind=summary['kind'],check='Assentamento máximo amostrado',value=s,limit=sl if sl>0 else None,unit='mm',utilization=s/sl if sl>0 else None,standard=EC7,clause='6.6.1(5)P,(6),(7)P; 6.6.2; critério do projeto',status=('EXCEDE LIMITE INTRODUZIDO — TRIAGEM' if s>sl else 'DENTRO DO LIMITE INTRODUZIDO — TRIAGEM') if sl>0 else 'POR VERIFICAR',design_eligible=False))
    return out


PENDING=[('Flexão composta e biaxial','6.1','Secções resistentes físicas e armadura comum'),('Esforço transverso e torção','6.2; 6.3','Fluxos locais, armadura transversal e interação'),('Punçoamento','6.4; A1:2019, 6.52','Perímetros resistentes, beta, armadura e mecanismo'),('Regiões D','6.5.2–6.5.4','Topologia STM, áreas nodais, confinamento, equilíbrio de todos os casos'),('Amarração','8.3; 8.4; 9.8.2.2','Trajetos físicos individuais, tensão real e folgas'),('Fendilhação e tensões','7.2; 7.3.4','Estado fendilhado concomitante; ELS QP/C/F e armadura comum'),('Capacidade resistente do terreno','6.5.2; 6.1','Rd independente de sigma_adm; C1/C2 e resistência do terreno'),('Deslizamento','6.5.3; 6.2','Parâmetros de cálculo e referência vertical; atrito MEF não equivale a Rd'),('Assentamento diferencial','6.6.1–6.6.2','Pares físicos e critério de rotação, validação geotécnica e convergência')]


def pending_checks():
    return [dict(check=name,standard=EC2 if i<6 else EC7,clause=c,required=e,status='POR VERIFICAR',design_eligible=False) for i,(name,c,e) in enumerate(PENDING)]


def common_beam_trials(regions,mat,*,cover_mm=75.,stirrup_mm=8.,spacing_mm=100.,diameters=(12.,16.,20.,25.)):
    """Fixed symmetric bar arrangement per port, over the supplied ELU sample.
    Relaxed static longitudinal steel-only diagnostic; compression unlimited.
    Does not combine unqualified cut results with individual anchorage capacity.
    """
    from .joint_nominal_tension import relaxed_bar_equilibrium
    from collections import defaultdict
    grouped=defaultdict(list);cp=concrete_properties(mat)
    for r in regions:
        if r['kind']!='ELU' or not r['all_ports_attributed']:continue
        for p in r['ports']:grouped[(r['pad'],p['beam'],r['extension_m'])].append((r['case'],p))
    out=[]
    for (pad,beam,extension),records in sorted(grouped.items()):
        if len({c for c,_ in records})!=len(records):raise ValueError('ELU repetido na triagem comum.')
        for phi in diameters:
            if not all(isfinite(x) and x>0 for x in (phi,cover_mm,stirrup_mm,spacing_mm)) or phi<10 or spacing_mm-phi<max(20,phi,mat.max_aggregate_mm+5):raise ValueError('Armadura de ensaio inválida.')
            b=records[0][1]['width_m'];h=records[0][1]['height_m'];a=(cover_mm+stirrup_mm+phi/2)/1000;z=h/2-a
            if spacing_mm/1000+a>b/2 or z<=0 or 2*z*1000-phi<max(20,phi,mat.max_aggregate_mm+5):continue
            cap=pi*phi**2/4*cp['fyd']/1000;bars=[(y,z0,cap) for y in (-spacing_mm/1000,0.,spacing_mm/1000) for z0 in (-z,z)];cases=[]
            for case,p in records:
                if p['width_m']!=b or p['height_m']!=h:raise ValueError('Secções incompatíveis.')
                f=p['actions'];r=relaxed_bar_equilibrium(f['N_kN'],f['Mt_kNm'],f['Mz_kNm'],b,h,bars);cases.append(dict(case=case,ratio=r['min_peak_ratio'],lower_bound_kN=r['tension_lower_bound_kN'],residual=r['residual_N_Mt_Mz']))
            gov=max(cases,key=lambda r:r['ratio']);out.append(dict(pad=pad,beam=beam,extension_m=extension,phi_mm=phi,bars_per_face=3,faces=2,spacing_mm=spacing_mm,cover_mm=cover_mm,stirrup_mm=stirrup_mm,steel_area_total_mm2=6*pi*phi**2/4,ratio=gov['ratio'],governing_case=gov['case'],cases=cases,anchorage_reference=anchorage_reference(mat,phi,.7,cp['fyd']),status='EXCEDE LIMITE RELAXADO — TRIAGEM' if gov['ratio']>1 else 'DENTRO DO LIMITE RELAXADO — TRIAGEM',standard=EC2,clause='3.2.7; 6.1; 6.5.3; 8.4',scope='Compressão ilimitada; sem resistência biaxial do betão, sem torção, corte, amarração ou montagem. Torsor discreto não qualificado. Não é dimensionamento.',design_eligible=False))
    return out
