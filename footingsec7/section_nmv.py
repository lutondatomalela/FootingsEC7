"""EC2 6.1, 6.2.2(1),(5),(6), 9.2.1.3: coupled one-way strip check.
For members without adopted transverse reinforcement, do not invent a local
N-M-V interaction formula. Use the actual signed M diagram shifted by d,
with the N and V at the checked section of the SAME case and real cage.
The frozen nodal measure gives an exact piecewise affine *discrete* diagram.
Full-width resultant screens are not local continuum checks. No favorable
compression, shear reduction near supports, or credit for unanchored bars.
"""
import numpy as np
from .nodal_cut_reference import EPS,vector
from .foundation import concrete_properties
from .section_nm_batch import nm_batch
from .individual_common_design import _base
from .shell_section_resistance import ShellSection

SCOPE=('EC2 §6.1, §6.2.2(1),(5),(6), §9.2.1.3: tira uniaxial de secção constante, '
       'sem armadura transversal adotada; M transladado desfavoravelmente de d no '
       'diagrama do mesmo caso, N/V na secção, sem redução de V ou compressão favorável. '
       'Resultado integral discreto; uniformidade, região B e amarração por demonstrar.')
POLICY='NMV_ONE_WAY_SHIFT_D_1'

def shifted_moment_bounds(reference,origin,normal,shift_m):
    """All breakpoints and both point-load limits, not sampled endpoints only.
    Between nodal measures the resultant moment is affine in cut abscissa.
    Evaluate both half-spaces independently; no redistribution of moments.
    """
    o=vector(origin,2);n=vector(normal,2);mag=np.linalg.norm(n)
    if mag<=EPS or not np.isfinite(shift_m) or shift_m<0 or not reference.equilibrium or list(reference.indices)!=list(range(6)):raise ValueError('Diagrama N–M–V indisponível.')
    n=n/mag;t=np.array([-n[1],n[0]]);p=(reference.xy-o)@n
    w=reference._at_origin(reference.total,o);ix=np.argsort(p,kind='stable');p=p[ix];w=w[ix];left=np.vstack((np.zeros((1,6)),np.cumsum(w,axis=0)));right=np.vstack((np.cumsum(w[::-1],axis=0)[::-1],np.zeros((1,6))))
    a=max(-shift_m,float(p[0]));b=min(shift_m,float(p[-1]));
    if a>b+EPS:raise ValueError('Secção fora do diagrama físico.')
    x=np.unique(np.r_[a,b,0.,p[(p>a)&(p<b)]]);x=x[(x>=a-EPS)&(x<=b+EPS)]
    i=np.searchsorted(p,x-EPS,side='left');j=np.searchsorted(p,x+EPS,side='right')
    values=[];meta=[]
    for tag,idx in ((1,i),(-1,j)):
        for side,ws in ((-1,left[idx]),(1,right[idx])):
            # translate free moment from origin to shifted cut origin.
            translated=ws[:,3:5]-(x*ws[:,2])[:,None]*np.array([n[1],-n[0]])
            v=-side*(translated@t);values.extend(v.tolist());meta.extend((float(z),side,tag) for z in x)
    lo=int(np.argmin(values));hi=int(np.argmax(values));return dict(M_min_kNm=float(values[lo]),M_max_kNm=float(values[hi]),min_at=meta[lo],max_at=meta[hi],breakpoints=len(x),shift_m=float(shift_m),scope='Diagrama discreto: intervalos afins e limites unilaterais das ações pontuais.')


def check_strip(N,M,V,M_min,M_max,*,h,ab,at,materials,anchorage_demonstrated=False,one_way_demonstrated=False):
    """For one metre width, N tension-positive, M bottom-tension-positive.
    The translated moment demand bounds belong to the same load case.
    Candidate comparison vs anchored comparison are intentionally distinct.
    """
    N,M,V,M_min,M_max=[np.asarray(x,float) for x in (N,M,V,M_min,M_max)];N,M,V,M_min,M_max=np.broadcast_arrays(N,M,V,M_min,M_max)
    if N.ndim!=1 or not np.isfinite(np.stack((N,M,V,M_min,M_max))).all() or np.any(M_min>M+1e-7) or np.any(M_max<M-1e-7) or np.any(V<0):raise ValueError('Solicitações N–M–V incompatíveis.')
    if not 12<=materials.fck<=50:raise ValueError('Classe de betão fora do domínio.')
    d=min(ab['d_mm'],at['d_mm']);rho=min(.02,min(ab['As_mm2_m'],at['As_mm2_m'])/(1000*d));cp=concrete_properties(materials);fcd=cp['fcd'];k=min(2.,1+np.sqrt(200/d));vmin=.035*k**1.5*np.sqrt(materials.fck);vbase=max(vmin,.18/materials.gamma_c*k*(100*rho*materials.fck)**(1/3))
    # Conservative no favorable compression. Tensile N always reduces shear reference.
    sigma=-np.maximum(N,0)/h;v_ref=np.maximum(0,vmin+.15*sigma)*d;v_candidate=np.maximum(0,vbase+.15*sigma)*d;v_max=.5*.6*(1-materials.fck/250)*fcd*d
    low=nm_batch(N,M_min,h=h,at=at['As_mm2_m'],ab=ab['As_mm2_m'],ct=h-at['d_mm'],cb=h-ab['d_mm'],materials=materials);high=nm_batch(N,M_max,h=h,at=at['As_mm2_m'],ab=ab['As_mm2_m'],ct=h-at['d_mm'],cb=h-ab['d_mm'],materials=materials)
    bending=low['ok']&high['ok'];direct=low['axial_valid']&(M>=low['lower']-1e-7)&(M<=low['upper']+1e-7);compression_scope=(-N/h<.2*fcd);candidate_shear=(V<=v_candidate+1e-7)&(V<=v_max+1e-7);reference_shear=(V<=v_ref+1e-7)&(V<=v_max+1e-7)
    conditional=bending&candidate_shear&compression_scope
    # No automatic credit of v_min either when the section itself is not
    # demonstrated. A false result of the conservative candidate is not a
    # proof of failure of all possible designs.
    within_scope=np.full(N.shape,bool(one_way_demonstrated and anchorage_demonstrated))&compression_scope
    return dict(d_mm=d,rho=rho,vmin_MPa=vmin,shear_reference_kN_m=v_ref,shear_candidate_kN_m=v_candidate,shear_max_kN_m=v_max,N_M_direct=direct,N_M_shifted=bending,V_candidate=candidate_shear,V_min_reference=reference_shear,compression_scope=compression_scope,conditional=conditional,within_scope=within_scope,qualified=conditional&within_scope,M_lower=low['lower'],M_upper=low['upper'],scope=SCOPE,design_eligible=False)


def compare_partition(mesh,part,member,faces,materials,*,owner,location,width_m,segments=1):
    out=dict(policy=POLICY,status='NÃO AVALIÁVEL',scope=SCOPE,design_eligible=False,adopted=False,qualified=False)
    if not part.get('equilibrium') or owner!=member.name or segments!=1:return dict(out,reason='Resultante discreta não demonstrada, secção múltipla ou união física.')
    n=np.asarray(part['normal_global']);t=np.array([-n[1],n[0]]);a=np.radians(member.angle_deg);axes=np.array([[np.cos(a),np.sin(a)],[-np.sin(a),np.cos(a)]]);projection=abs(axes@n);j=int(np.argmax(projection));direction=('x','y')[j]
    if projection[1-j]>1e-8:return dict(out,reason='Corte oblíquo relativamente à armadura.')
    # Rectangular prismatic full-width strip only; do not normalize a union or variable width.
    width=member.L if j==0 else member.B
    if member.footprint_local is not None:
        from shapely.geometry import Polygon,box
        p=Polygon(member.footprint_local);expected=box(-member.B/2,-member.L/2,member.B/2,member.L/2)
        if not p.is_valid or p.symmetric_difference(expected).area>1e-7*max(1.,expected.area):return dict(out,reason='Largura variável; diagrama por tira não demonstrado.')
    if width_m is None or not np.isfinite(width_m) or abs(width_m-width)>max(1e-6,1e-6*width):return dict(out,reason='Largura física não coincide com tira prismática.')
    h=member.h*1000
    try:sec=ShellSection.from_faces(h,faces,materials)
    except (ValueError,TypeError,KeyError) as e:return dict(out,reason=str(e))
    if sec is None:return dict(out,reason='Gaiola completa indisponível.')
    ab=_base(faces[direction+'_inf'],h);at=_base(faces[direction+'_sup'],h);shift=max(ab['d_mm'],at['d_mm'])/1000;diagram=shifted_moment_bounds(mesh.ref,part['origin_global'],n,shift)
    rows=[];N=[];M=[];V=[];other=[]
    for lim in part['limits']:
        for side in lim['sides']:
            f=np.asarray(side['element_transfer_global']);N.append(side['N_tension_kN']/width);M.append(side['M_bottom_kNm']/width);V.append(abs(side['Vz_kN'])/width)
            other.append([float(f[:2]@t/width),float(f[3:5]@n/width),float(f[5]/width)])
            rows.append(dict(limit=lim['coincident_nodes_assigned_to'],side=side['side']))
    N=np.asarray(N);M=np.asarray(M);V=np.asarray(V);lo=np.minimum(diagram['M_min_kNm']/width,M);hi=np.maximum(diagram['M_max_kNm']/width,M)
    c=check_strip(N,M,V,lo,hi,h=h,ab=ab,at=at,materials=materials)
    for i,r in enumerate(rows):
        r.update(N_kN_m=float(N[i]),M_bottom_kNm_m=float(M[i]),V_kN_m=float(V[i]),M_shift_min_kNm_m=float(lo[i]),M_shift_max_kNm_m=float(hi[i]),M_lower_kNm_m=float(c['M_lower'][i]) if np.isfinite(c['M_lower'][i]) else None,M_upper_kNm_m=float(c['M_upper'][i]) if np.isfinite(c['M_upper'][i]) else None,VRdc_min_reference_kN_m=float(c['shear_reference_kN_m'][i]),VRdc_candidate_kN_m=float(c['shear_candidate_kN_m'][i]),VRd_max_kN_m=float(c['shear_max_kN_m']),N_M_direct=bool(c['N_M_direct'][i]),N_M_shifted=bool(c['N_M_shifted'][i]),V_candidate=bool(c['V_candidate'][i]),V_min_reference=bool(c['V_min_reference'][i]),compression_scope=bool(c['compression_scope'][i]),conditional=bool(c['conditional'][i]),other_components=other[i])
    return dict(out,status='COMPARAÇÃO N–M–V CONDICIONAL — POR VERIFICAR',reason='Resultante integral; distribuição transversal e região B não demonstradas, sem crédito de Asl ancorada.',location=location,direction=direction,width_m=width,shift_diagram=diagram,samples=len(rows),conditional_satisfied=sum(r['conditional'] for r in rows),direct_satisfied=sum(r['N_M_direct'] for r in rows),shifted_satisfied=sum(r['N_M_shifted'] for r in rows),shear_candidate_satisfied=sum(r['V_candidate'] for r in rows),shear_min_reference_satisfied=sum(r['V_min_reference'] for r in rows),records=rows)
