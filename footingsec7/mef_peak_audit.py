"""Area-weighted diagnostic of shell fields; never modifies design actions."""
from collections import defaultdict
from math import isfinite, fsum

FIELDS=('Mxx_kNm_m','Myy_kNm_m','Mxy_kNm_m','Vx_kN_m','Vy_kN_m')

def weighted_quantile(values, p):
    if not 0<=p<=1 or not values:raise ValueError('Quantil inválido ou amostra vazia.')
    rows=sorted((float(v),float(w)) for v,w in values)
    if any(not isfinite(v) or not isfinite(w) or w<=0 for v,w in rows):raise ValueError('Amostra/área inválida.')
    threshold=p*fsum(w for _,w in rows); acc=0.
    for v,w in rows:
        acc+=w
        if acc>=threshold:return v
    return rows[-1][0]


def shell_peaks(elements):
    groups=defaultdict(list)
    for e in elements:groups[e['pad']].append(e)
    result=[]
    for name,rows in sorted(groups.items()):
        for field in FIELDS:
            vals=[(abs(float(e[field])),float(e['area_m2'])) for e in rows]
            total=fsum(w for _,w in vals); p99=weighted_quantile(vals,.99)
            peak=max(rows,key=lambda e:abs(e[field]))
            result.append(dict(pad=name,field=field,area_m2=total,elements=len(rows),p95=weighted_quantile(vals,.95),p99=p99,maximum=abs(peak[field]),signed_peak=peak[field],peak_element=peak['element'],peak_x_m=peak['center_x_m'],peak_y_m=peak['center_y_m'],area_above_p99=fsum(w for v,w in vals if v>p99)/total,scope='Diagnóstico por área, média Gauss em XY global; não reduz esforços resistentes.'))
    return result


def beam_end_balance(beams):
    result=[]
    for b in beams:
        if b.get('internal_rib'):continue
        a,z=b.get('global_force_A',()),b.get('global_force_B',())
        if len(a)!=6 or len(z)!=6:continue
        x,y=b['global_A'];u,v=b['global_B'];dx,dy=u-x,v-y
        f=[a[i]+z[i] for i in range(3)]
        m=[a[3]+z[3]+dy*z[2],a[4]+z[4]-dx*z[2],a[5]+z[5]+dx*z[1]-dy*z[0]]
        w=b.get('uniform_weight_kN_m')
        if w is not None:
            from math import hypot
            W=float(w)*hypot(dx,dy)
            if not isfinite(W) or W<0:raise ValueError('Carga distribuída da viga inválida.')
            f[2]-=W
            m[0]-=dy*W/2
            m[1]+=dx*W/2
        result.append(dict(beam=b['name'],residual_force_kN=max(map(abs,f)),residual_moment_kNm=max(map(abs,m)),scope='Equilíbrio global da viga incluindo o peso distribuído declarado; resultantes integrais preservadas; não aplicar P99.' if w is not None else 'Elemento elástico sem carga distribuída; resultantes integrais preservadas; não aplicar P99.'))
    return result
