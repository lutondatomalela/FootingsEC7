"""Fixed physical support for a spatial P99 diagnostic (not a resistance rule).

The support is a partition of the nominal exclusive polygon into h x h tiles
in the member's axes, anchored at its local lower bounds. h is frozen geometry,
not the FE mesh size. Clipped edge tiles retain their real area. The statistic
is the area-weighted inverse empirical CDF of tile averages of the piecewise
constant equivalent moment field. It is not a quantile of independent random
observations. No automatic design reduction is qualified by this procedure.
"""
from math import ceil, fsum, isfinite, ulp
from hashlib import sha256
from shapely import STRtree
from shapely.affinity import rotate, translate
from shapely.geometry import box
from shapely.ops import unary_union


POLICY_REVISION = 'P99_PHYSICAL_SUPPORT_1_RAW_GUARD'
POLICY = 'RAW INTEGRAL — P99 SEM QUALIFICAÇÃO RESISTENTE'


def physical_support(zone, member):
    h = float(member['h'])
    if not isfinite(h) or h <= 0:
        raise ValueError('Espessura física inválida para P99.')
    a, x, y = member.get('angle_deg', 0.), member['x'], member['y']
    g = rotate(translate(zone, -x, -y), -a, origin=(0, 0))
    if not g.is_valid or g.is_empty or g.area <= 0:
        raise ValueError('Domínio físico inválido para P99.')
    xmin, ymin, xmax, ymax = g.bounds
    nx, ny = ceil((xmax-xmin)/h), ceil((ymax-ymin)/h)
    if nx*ny > 100_000:
        raise ValueError('Suporte físico P99 demasiado extenso.')
    out = []
    for i in range(nx):
        for j in range(ny):
            p = g.intersection(box(xmin+i*h,ymin+j*h,min(xmin+(i+1)*h,xmax),min(ymin+(j+1)*h,ymax)))
            if p.area > 1e-12:
                out.append((f'{i+1}:{j+1}', translate(rotate(p,a,origin=(0,0)),x,y)))
    if abs(fsum(p.area for _,p in out)-zone.area)>max(1e-8,1e-8*zone.area):
        raise ValueError('Suporte P99 não conserva área.')
    return out


def prepare_support(zone, member, mapping):
    """Bind fixed tiles to source cells. Check actual union as well as area:
    overlapping cells cannot mask an equally large hole in the FE coverage.
    """
    regions=physical_support(zone,member)
    tags=list(mapping); cells=[mapping[t][1] for t in tags]
    if not cells or any(not p.is_valid or p.is_empty or p.area<=0 for p in cells):
        raise ValueError('Células P99 inválidas.')
    tol=max(1e-8,1e-7*zone.area)
    union=unary_union(cells)
    if union.symmetric_difference(zone).area>tol or abs(fsum(p.area for p in cells)-union.area)>tol:
        raise ValueError('Cobertura P99 com lacunas ou sobreposição.')
    tree=STRtree(cells); plan=[]
    for rid,g in regions:
        parts=[]
        for i in tree.query(g,predicate='intersects'):
            w=g.intersection(cells[int(i)]).area
            if w>1e-12:parts.append((tags[int(i)],w))
        area=fsum(w for _,w in parts)
        if abs(area-g.area)>max(1e-9,1e-7*g.area):
            raise ValueError('Suporte P99 sem cobertura integral.')
        plan.append((rid,g.area,tuple(parts)))
    return (sha256(b"".join(g.normalize().wkb for _,g in regions)).hexdigest(), tuple(plan))


def area_quantile(rows, p=.99):
    """Inverse area CDF; ties preserve the same value. Tolerance only for roundoff."""
    if not rows or not 0<=p<=1:raise ValueError("Quantil P99 inválido.")
    rows=sorted((float(v),float(w)) for v,w in rows)
    if any(not isfinite(v) or not isfinite(w) or w<=0 for v,w in rows):raise ValueError("Pesos P99 inválidos.")
    total=fsum(w for _,w in rows);threshold=p*total;acc=0.;correction=0.
    for v,w in rows:
        y=w-correction;new=acc+y;correction=(new-acc)-y;acc=new
        if acc>=threshold-8*ulp(total):return v
    return rows[-1][0]


def fixed_support_stats(plan, values):
    """Piecewise constant field; exact intersection weights, no interpolation.
    A resolution check is separate from mesh convergence. Four effective cells
    per tile and <=1/4 tile area per cell is a methodological screening choice.
    """
    signature,tiles=plan
    if not tiles:raise ValueError('Suporte P99 vazio.')
    rows=[]; resolution=True
    for rid,area,parts in tiles:
        if not parts or area<=0:raise ValueError('Suporte P99 inválido.')
        vals=[(float(values[t]),w) for t,w in parts]
        if any(not isfinite(v) or v<0 or not isfinite(w) or w<=0 for v,w in vals):
            raise ValueError('Campo P99 inválido.')
        total=fsum(w for _,w in vals)
        n=total**2/fsum(w*w for _,w in vals)
        resolution &= n>=4-1e-8 and max(w for _,w in vals)/total<=.25+1e-10
        rows.append((fsum(v*w for v,w in vals)/total,area,rid))
    total=fsum(w for _,w,_ in rows);effective=total**2/fsum(w*w for _,w,_ in rows);largest=max(w for _,w,_ in rows)/total
    q=area_quantile([(v,w) for v,w,_ in rows],.99)
    return dict(physical_support_signature=signature,physical_p99=q,physical_mean=fsum(v*w for v,w,_ in rows)/total,physical_support_max=max(v for v,_,_ in rows),physical_support_count=len(rows),physical_effective_supports=effective,physical_max_support_fraction=largest,physical_tail_resolution=effective>=100-1e-8 and largest<=.01+1e-10,physical_source_resolution=bool(resolution))


def guard_base(st):
    """Mandatory RAW guard. Fixed-support P99 is diagnostic only until a
    separately validated convergence + local mechanism policy exists. Even
    exact synthetic convergence is not a certificate for a real foundation.
    """
    raw,gp=float(st['raw']),float(st['gauss_raw'])
    if not all(isfinite(v) and v>=0 for v in (raw,gp)):raise ValueError('RAW P99 inválido.')
    gauss=gp>=raw
    st.update(base=max(raw,gp),base_tag=st['gauss_tag'] if gauss else st['raw_tag'],base_gauss_index=st['gauss_index'] if gauss else None,base_concomitant=st['gauss_concomitant'] if gauss else st['raw_concomitant'],policy=POLICY,p99_policy_revision=POLICY_REVISION,p99_resistant_qualified=False)
    return st


def compare_support(a,b,*,rtol=.05,atol=.01):
    """Same fixed support required by caller (geometry checked upstream).
    Pair agreement is not a mesh-independent convergence certificate.
    """
    if a['physical_support_signature']!=b['physical_support_signature'] or a['physical_support_count']!=b['physical_support_count'] or not all(isfinite(v) and v>=0 for v in (rtol,atol)):
        raise ValueError('Suportes ou tolerâncias incompatíveis.')
    resolution=all(s['physical_tail_resolution'] and s['physical_source_resolution'] for s in (a,b))
    def within(k):
        u,v=a[k],b[k];return abs(u-v)<=max(atol,rtol*max(abs(u),abs(v)))
    return dict(resolution_both=resolution,p99_within=within('physical_p99'),mean_within=within('physical_mean'),support_max_within=within('physical_support_max'),p99_pair_eligible=resolution and all(within(k) for k in ('physical_p99','physical_mean','physical_support_max')),resistant_qualified=False)


def validate_guarded_stats(rows):
    """Reject pre-guard candidate archives in the current production replay."""
    if not rows:raise ValueError('Estatísticas P99 indisponíveis.')
    for r in rows:
        if r.get('p99_policy_revision')!=POLICY_REVISION or r.get('p99_resistant_qualified') is not False or r.get('policy')!=POLICY:
            raise ValueError('Arquivo P99 anterior à política RAW integral; retoma histórica apenas.')
        if any(type(r.get(k)) not in (int,float) or not isfinite(r[k]) or r[k]<0 for k in ('raw','gauss_raw','base','physical_p99')):
            raise ValueError('Campo P99 arquivado inválido.')
        if r['base']!=max(r['raw'],r['gauss_raw']):raise ValueError('Solicitação base reduzida por P99 sem qualificação.')
        gauss=r['gauss_raw']>=r['raw']
        if r.get('base_tag')!=(r['gauss_tag'] if gauss else r['raw_tag']) or r.get('base_gauss_index')!=(r['gauss_index'] if gauss else None) or r.get('base_concomitant')!=(r['gauss_concomitant'] if gauss else r['raw_concomitant']):
            raise ValueError('Proveniência RAW/Gauss arquivada incoerente.')
