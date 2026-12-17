"""General eight-resultant sandwich comparison (no adoption).
Primary basis NP EN 1992-1-1:2010 §§6.1, 6.2.2, 6.2.3 and F.
Supplementary method EN 1992-2:2005 Annex LL (104)-(114), not a direct
normative requirement for building foundations. Principal transverse shear,
real orthogonal steel, explicit distinct concrete covers and core. No credit
for unanchored longitudinal/transverse steel; no P99, no independent maxima.
The shear check is a sectional B-region comparison, not a local D-region or
physical flux/mesh convergence certificate. No automatic application of
moment shifting on arbitrary shell cuts or favorable axial compression.
"""
from dataclasses import replace
import numpy as np
from .shell_section_resistance import ShellSection,local_vectors,check_batch,SAT,OUT
from .annex_f import half_layer_checks

POLICY='SHELL_NMV_SANDWICH_8_CONDITIONAL_1'
SCOPE=('EC2 §§6.1, 6.2, F; modelo complementar EN 1992-2:2005 Anexo LL. '
       'Oito esforços concomitantes, capas de betão sem crédito do núcleo, corte principal; '
       'sem compressão axial favorável. Comparação de região B, não verificação de região D, '
       'amarração, fluxo contínuo ou independência de malha. Não adota armaduras.')


def covers(section):
    """LL cover reference thickness twice the deepest real steel centroid.
    Concrete belongs to exactly one layer, actual bar depths remain unchanged.
    Both covers must end before the midplane to support existing F check.
    """
    h=section.h;z=np.asarray(section.z);p=np.asarray(section.diameter)
    cb=np.max((1+z[[0,2]])*h/2);ct=np.max((1-z[[1,3]])*h/2)
    tb,tt=2*cb,2*ct;lo=-1+2*tb/h;hi=1-2*tt/h
    if not -1<lo<0<hi<1:raise ValueError('Não há núcleo positivo entre as duas capas de referência.')
    core=h-tb-tt
    cs=replace(section,core_bounds=(float(lo),float(hi)))
    ds=(1+np.abs(z))*h/2
    return cs,dict(bottom_mm=float(tb),top_mm=float(tt),core_mm=float(core),lever_arm_mm=float(h-(tb+tt)/2),d_min_mm=float(ds.min()),d_max_mm=float(ds.max()))


def local_eight(v,angle_deg):
    v=np.asarray(v,float)
    if v.ndim!=2 or v.shape[1]!=8 or not np.isfinite(v).all():raise ValueError('Oito esforços finitos necessários.')
    a=np.radians(angle_deg);c,s=np.cos(a),np.sin(a)
    return np.c_[local_vectors(v,angle_deg),v[:,6]*c+v[:,7]*s,-v[:,6]*s+v[:,7]*c]


def shear_core(v,section,material,*,transverse_density_mm2_m2=0.,cot_theta=1.):
    """Vectorized reference for the principal shear direction LL.109-111.
    Density = actual vertical steel crossing the plate per square metre.
    6.2.2 candidate rho uses the lesser face per direction and larger d in
    its denominator, a deliberate conservative screen. Minimum d for VRdc.
    For reinforced alternative: cot theta fixed or declared within [1,2.5];
    a conservative lever arm bounded by physical core thickness. LL extra
    tie tensor added to total membrane resultant, not also to moment.
    """
    v=np.asarray(v,float)
    if v.ndim!=2 or v.shape[1]!=8 or not np.isfinite(v).all() or not 12<=material.fck<=50:raise ValueError('Campo/material fora do domínio.')
    if not np.isfinite(cot_theta) or not 1<=cot_theta<=2.5:raise ValueError('Ângulo de escora fora do domínio EC2.')
    density=np.broadcast_to(np.asarray(transverse_density_mm2_m2,float),(len(v),))
    if not np.isfinite(density).all() or np.any(density<0):raise ValueError('Armadura transversal inválida.')
    cs,geom=covers(section);d=geom['d_min_mm'];dd=geom['d_max_mm'];V=np.linalg.norm(v[:,6:],axis=1);u=np.divide(v[:,6:],V[:,None],out=np.zeros_like(v[:,6:]),where=V[:,None]>1e-10);u[V<=1e-10,0]=1.
    x,y=u.T;proj=v[:,0]*x*x+v[:,1]*y*y+2*v[:,2]*x*y
    ar=np.asarray(section.area);rho=np.minimum(.02,(min(ar[:2])*x*x+min(ar[2:])*y*y)/(1000*dd));sigma=-proj/section.h
    k=min(2.,1+np.sqrt(200/d));vmin=.035*k**1.5*np.sqrt(material.fck)
    base=np.maximum(vmin,.18/material.gamma_c*k*(100*rho*material.fck)**(1/3))
    rmin=np.maximum(0,vmin+.15*np.minimum(0,sigma))*d;rc=np.maximum(0,base+.15*np.minimum(0,sigma))*d
    # Distinct core: no compressive stress credit from cover concrete.
    z=min(.9*d,geom['lever_arm_mm'],geom['core_mm']);rmax=section.nu*section.fcd*z/(cot_theta+1/cot_theta)
    # For no V, the core check imposes no axial compression restriction.
    zero=V<=1e-10;scope=(sigma<.2*section.fcd)|zero;unreinforced=(V<=rc+1e-7)&(V<=rmax+1e-7)&scope
    minimum=(V<=rmin+1e-7)&(V<=rmax+1e-7)&scope
    transverse_required=~unreinforced&~zero
    # If reinforced, use a truss for the entire shear (not V - VRdc).
    rs=density*z*section.fyd*cot_theta/1e6  # mm2/m2 * mm * N/mm2 / 1e6 -> kN/m
    rho_w_min=.08*np.sqrt(material.fck)/material.fyk
    # Minimum density (vertical links, unit metre strip), as reference §9.2.2.
    min_density=rho_w_min*1e6
    density_req=np.maximum(min_density,V*1e6/(z*section.fyd*cot_theta))
    density_req=np.where(transverse_required,density_req,0.)
    reinforced=transverse_required&scope&(V<=rmax+1e-7)&(V<=rs+1e-7)&(density>=min_density-1e-7)
    delta=(V*cot_theta)[:,None]*np.c_[x*x,y*y,x*y];delta=np.where(transverse_required[:,None],delta,0.)
    return dict(section=cs,geometry=geom,principal_shear_kN_m=V,direction=u,normal_tension_kN_m=proj,sigma_cp_MPa=sigma,rho_candidate=rho,VRdc_candidate_kN_m=rc,VRdc_min_reference_kN_m=rmin,VRdmax_core_kN_m=np.full(len(v),rmax),VRds_kN_m=rs,core_scope=scope,unreinforced=unreinforced,minimum_reference=minimum,transverse_required=transverse_required,transverse_density_required_mm2_m2=density_req,transverse_candidate=reinforced,additional_membrane_kN_m=delta,design_eligible=False)


def check_general(v,section,material,*,transverse_density_mm2_m2=0.,cot_theta=1.,chunk=128):
    """Numerical witness in disjoint concrete layers and shear core.
    Unreinforced branch uses original N/M; reinforced branch adds LL tie
    forces when explicit transverse candidate can carry the full shear.
    No cross-credit or moment diagram substitution; conditional only.
    """
    v=np.asarray(v,float);core=shear_core(v,section,material,transverse_density_mm2_m2=transverse_density_mm2_m2,cot_theta=cot_theta)
    n=len(v);status=np.full(n,'NÃO DEMONSTRADO — NÚCLEO DE CORTE',dtype='<U72');status[~core['core_scope']]='FORA DO DOMÍNIO AXIAL DO CORTE';ok=core['unreinforced']|core['transverse_candidate'];status[core['transverse_required']&~core['transverse_candidate']&core['core_scope']]='ARMADURA TRANSVERSAL NECESSÁRIA OU NÚCLEO INSUFICIENTE'
    # Use separate original full section for exactly zero shear. This is not
    # a limit on the thickness of a physical core at V=0.
    t=v[:,:6].copy();t[core['transverse_candidate'],:3]+=core['additional_membrane_kN_m'][core['transverse_candidate']]
    q=np.full((n,6),np.nan);f_ok=np.zeros(n,bool);solver_status=np.full(n,'NÃO EXECUTADO',dtype='<U72')
    for mask,sec in ((ok&(core['principal_shear_kN_m']<=1e-10),section),(ok&(core['principal_shear_kN_m']>1e-10),core['section'])):
        idx=np.flatnonzero(mask)
        if not len(idx):continue
        result=check_batch(t[idx],sec,chunk=chunk);q[idx]=result['q'];solver_status[idx]=result['status'];status[idx]='NÃO DEMONSTRADO — CAPAS N–M';good=idx[result['status']==SAT]
        if len(good):
            ff=half_layer_checks(q[good],sec)['satisfied'];f_ok[good]=ff;status[good]='NÃO DEMONSTRADO — ANEXO F NAS CAPAS';status[good[ff]]='COMPARAÇÃO N–M–V SATISFEITA — CONDICIONAL'
    return dict(core=core,status=status,solver_status=solver_status,q=q,annex_f_satisfied=f_ok,augmented_NM=t,design_eligible=False,adopted=False,scope=SCOPE,policy=POLICY)


def audit_zone(zone,weighted_rows,member,faces,material,case,kind,*,samples=None):
    if kind!='ELU':return None
    from .individual_field_nm import _samples
    area,tags,gpids,v=samples if samples is not None else _samples(zone,weighted_rows,member);n=len(v)
    base=dict(zone=zone['id'],physical=zone['physical'],element=member['name'],case=case,kind=kind,samples=n,area_m2=area,design_eligible=False,adopted=False,policy=POLICY,scope=SCOPE,counts={})
    try:
        section=ShellSection.from_faces(member['h']*1000,faces,material)
        if section is None:raise ValueError('Gaiola completa indisponível.')
        r=check_general(local_eight(v,member.get('angle_deg',0.)),section,material)
    except (ValueError,TypeError,KeyError,ArithmeticError) as exc:
        return dict(base,counts={'NÃO AVALIÁVEL':n},reason=str(exc),status='NÃO AVALIÁVEL')
    st=r['status'];core=r['core'];keys,ct=np.unique(st,return_counts=True);counts={str(k):int(c) for k,c in zip(keys,ct)}
    ratio=core['principal_shear_kN_m']/np.maximum(core['VRdc_candidate_kN_m'],1e-12);i=int(np.argmax(ratio));point=dict(tag=tags[i],gauss_index=None if gpids[i]<0 else gpids[i],concomitant=v[i].tolist(),local=local_eight(v[i:i+1],member.get('angle_deg',0.))[0].tolist(),V0_kN_m=float(core['principal_shear_kN_m'][i]),VRdc_candidate_kN_m=float(core['VRdc_candidate_kN_m'][i]),VRdmax_core_kN_m=float(core['VRdmax_core_kN_m'][i]),additional_membrane_kN_m=core['additional_membrane_kN_m'][i].tolist(),transverse_density_reference_mm2_m2=float(core['transverse_density_required_mm2_m2'][i]),status=str(st[i]))
    return dict(base,counts=counts,geometry=core['geometry'],shear_candidate_satisfied=int(core['unreinforced'].sum()),shear_minimum_satisfied=int(core['minimum_reference'].sum()),transverse_required=int(core['transverse_required'].sum()),max_V0_kN_m=float(core['principal_shear_kN_m'].max()),governing_shear=point,status='POR VERIFICAR — MODELO SANDWICH')
