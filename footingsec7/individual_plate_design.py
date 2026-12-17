"""dev.34: nominal shell demands and independent face catalogue screening.

This is a candidate pipeline, not an EC2 approval. OpenSees ShellMITC4
negative M means bottom tension (peak_mechanics.compare_full_cut). Positive
SlabsEC2 M means top tension. Preserve signed concurrent N/M/V and RAW;
P99 is spatial, per case, not a normative reduction. No reduction of integral
forces, no solver dependency changes, no allocation of soil reactions.
"""
from collections import Counter, defaultdict
from dataclasses import replace
from math import cos, sin, radians, fsum, isfinite, pi, sqrt
from shapely.geometry import Polygon, box
from shapely.affinity import rotate, translate
from shapely.ops import unary_union
from .mef_peak_audit import weighted_quantile
from .plate_field_coverage import field_matches
from .network_rebar_search import candidates

FACES=('x_inf','x_sup','y_inf','y_sup')
KINDS=('ELU','ELS_QP','ELS_C','ELS_F')
FIELDS=('Nxx_kN_m','Nyy_kN_m','Nxy_kN_m','Mxx_kNm_m','Myy_kNm_m','Mxy_kNm_m','Vx_kN_m','Vy_kN_m')
SCOPE='Triagem de flexão simples por metro; P99 diagnóstico em suporte físico, base RAW integral; interação N–M, cortes físicos, amarrações, interfaces, convergência e regiões D por verificar; nunca aprovação.'


def rotate_tensor(a,b,t,angle):
    if not all(isfinite(x) for x in (a,b,t,angle)):raise ValueError('Tensor inválido.')
    u,v=cos(angle),sin(angle)
    return a*u*u+b*v*v+2*t*u*v,a*v*v+b*u*u-2*t*u*v,(b-a)*u*v+t*(u*u-v*v)


def wood_armer_branch(mx,my,t):
    """Orthogonal optimized branch, with nonnegative capacities. The residual
    diag(capacity)-M is positive semidefinite (moment equilibrium bound).
    """
    if not all(isfinite(x) for x in (mx,my,t)):raise ValueError('Momento inválido.')
    a=abs(t); x=mx+a; y=my+a
    if x<0:return 0.,max(0.,my-t*t/mx)
    if y<0:return max(0.,mx-t*t/my),0.
    return x,y


def wood_armer_shell(mx,my,t):
    """Order x bottom, x top, y bottom, y top, in ShellMITC4 convention."""
    xi,yi=wood_armer_branch(-mx,-my,t);xs,ys=wood_armer_branch(mx,my,t)
    return xi,xs,yi,ys


def local_resultants(values,angle):
    if len(values)!=8 or not all(isfinite(x) for x in values):raise ValueError('Campo N/M/V inválido.')
    u,v=cos(angle),sin(angle)
    return (*rotate_tensor(*values[:3],angle),*rotate_tensor(*values[3:6],angle),values[6]*u+values[7]*v,-values[6]*v+values[7]*u)


def member_polygon(m):
    g=Polygon(m['footprint_local']) if m.get('footprint_local') is not None else box(-m['B']/2,-m['L']/2,m['B']/2,m['L']/2)
    if not g.is_valid or g.is_empty or g.area<=0:raise ValueError('Polígono nominal inválido.')
    return translate(rotate(g,m.get('angle_deg',0.),origin=(0,0)),m['x'],m['y'])


def partition_members(members,unions):
    """Disjoint exact-membership regions, one physical owner; common areas
    remain explicit. Do not assign a common region's resistance twice."""
    names={m['name']:m for m in members}
    if len(names)!=len(members):raise ValueError('Membro nominal duplicado.')
    owners={n:n for n in names}
    for u in unions:
        for n in u['members']:
            if n not in owners or owners[n]!=n:raise ValueError('União ambígua.')
            owners[n]=u['name']
    grouped=defaultdict(list)
    for n,m in names.items():grouped[owners[n]].append((n,member_polygon(m)))
    zones=[]
    for physical, group in grouped.items():
        parts={}
        for name,g in sorted(group):
            new={};remaining=g
            for key,existing in parts.items():
                common=existing.intersection(g);exclusive=existing.difference(g)
                if exclusive.area>1e-10:new[key]=exclusive
                if common.area>1e-10:new[tuple(sorted((*key,name)))]=common
                remaining=remaining.difference(existing)
            if remaining.area>1e-10:new[(name,)]=remaining
            parts=new
        total=unary_union([g for _,g in group]);area=fsum(g.area for g in parts.values())
        if abs(area-total.area)>max(1e-8,1e-8*total.area):raise ValueError('Partição não conserva área.')
        for key,g in parts.items():
            zones.append(dict(id=key[0] if len(key)==1 else 'COMMON__'+'__'.join(key),members=key,physical=physical,geometry=g))
    for i,z in enumerate(zones):
        for w in zones[:i]:
            if z['physical']!=w['physical'] and z['geometry'].intersection(w['geometry']).area>1e-8:raise ValueError('Sobreposição de proprietários físicos distintos.')
    return zones,owners


def spatial_stats(rows):
    """rows=(WA mean, positive intersection area, MEF tag).
    Require resolution of the 1% tail: at least 100 effective area cells,
    none individually larger than 1%. No claim of independent observations
    or convergence. This legacy statistic is kept for historical comparisons;
    its provisional base must not be used by the production envelope without
    the physical_p99 RAW guard.
    """
    if not rows or len({r[2] for r in rows})!=len(rows):raise ValueError('Campo vazio ou tag duplicada.')
    values=[(float(v),float(w)) for v,w,_ in rows]
    if any(v<0 or w<=0 or not isfinite(v) or not isfinite(w) for v,w in values):raise ValueError('Campo ou pesos inválidos.')
    p99=weighted_quantile(values,.99);area=fsum(w for _,w in values)
    effective=area**2/fsum(w*w for _,w in values);fraction=max(w for _,w in values)/area
    raw,_,tag=max(rows,key=lambda r:r[0]);adequate=effective>=100-1e-8 and fraction<=.01+1e-10
    return dict(raw=raw,raw_tag=tag,p99=p99,base=p99 if adequate else raw,area_m2=area,cell_count=len(rows),effective_cells=effective,max_cell_fraction=fraction,tail_area_m2=fsum(w for v,w in values if v>p99),policy='P99 + RAW LOCAL' if adequate else 'RAW — RESOLUÇÃO INSUFICIENTE')


class IndividualEnvelope:
    """Streaming envelope; retains case statistics and per-cell maxima with
    exact case/tag provenance. Geometry is checked against the solver manifest
    for every case; missing fields never become zero.
    """
    def __init__(self,members,unions,manifest,expected):
        self.members={m['name']:m for m in members};self.zones,self.owners=partition_members(members,unions)
        self.manifest=manifest;expected=list(map(tuple,expected));self.expected=set(expected)
        if len(expected)!=len(self.expected) or not self.expected:raise ValueError('Inventário vazio.')
        self.seen=set();self.coverage=Counter();self.errors=[];self.stats=[];self.common_stats=[];self.common_member_stats=[];self.cells={};self.geometry={};self.mapping={};self.tag_geometry={};self.support_plans={}
        for z in self.zones:
            self.geometry[z['id']]=z['geometry']
        if set(manifest)!=set(self.owners.values()):raise ValueError('Inventário físico/nominal divergente.')
        for physical,mm in manifest.items():
            area=fsum(z['geometry'].area for z in self.zones if z['physical']==physical)
            if abs(area-mm['area_m2'])>max(1e-8,1e-7*mm['area_m2']):raise ValueError('Área nominal/placa física divergente: '+physical)

    def _weights(self,z,rows):
        key=z['id'];g=z['geometry'];bytag={e['element']:e for e in rows}
        if key not in self.mapping:
            mapping={}
            for tag,e in bytag.items():
                cell=Polygon(e['corners']);clip=cell.intersection(g)
                if clip.area>1e-10:mapping[tag]=(clip.area,clip)
            if abs(fsum(w for w,_ in mapping.values())-g.area)>max(1e-8,1e-7*g.area):raise ValueError('Zona sem cobertura geométrica integral.')
            self.mapping[key]=mapping
        mapping=self.mapping[key]
        if not set(mapping)<=set(bytag):raise ValueError('Identificadores de malha alterados.')
        return [(bytag[t],w) for t,(w,_) in mapping.items()]

    def add(self,case,kind,ordinary,adaptive=()):
        ident=(case,kind)
        if ident not in self.expected or ident in self.seen:raise ValueError('Variante inesperada/duplicada.')
        self.seen.add(ident);normal=defaultdict(list);extra=defaultdict(list)
        for r in ordinary:normal[r['pad']].append(r)
        for r in adaptive:extra[r['pad']].append(r)
        valid={}
        for physical,mm in self.manifest.items():
            if normal[physical] and extra[physical]:why='CAMPO DUPLICADO'
            elif not normal[physical] and not extra[physical]:why='CAMPO AUSENTE'
            elif not field_matches(normal[physical] or extra[physical],mm):why='CAMPO INCOERENTE'
            else:
                rows=normal[physical] or extra[physical]
                tags={e['element']:tuple(sorted(tuple(round(float(v),10) for v in point) for point in e['corners'])) for e in rows}
                if physical in self.tag_geometry and tags!=self.tag_geometry[physical]:why='TAG/GEOMETRIA ALTERADAS'
                else:self.tag_geometry[physical]=tags;valid[physical]=rows;continue
            self.errors.append(dict(case=case,kind=kind,physical=physical,reason=why))
        for z in self.zones:
            if z['physical'] not in valid:continue
            try:
                rows=self._weights(z,valid[z['physical']])
                # Common areas are not counted as independent nominal sections.
                if len(z['members'])!=1:
                    # No duplicated resistance: recover common-zone demands in
                    # global XY solely for interface audit. Never size a member
                    # by silently assigning this shared region.
                    # validate only once per physical field below, before credit
                    # (the exclusive zones also validate all Gauss means).
                    for e,_ in rows:
                        gp=e.get('global_gauss');wg=e.get('gauss_area_weights_m2')
                        if gp is None or wg is None or len(gp)!=4 or len(wg)!=4 or any(len(g)!=8 or not all(isfinite(x) for x in g) for g in gp) or any(not isfinite(w) or w<=0 for w in wg):raise ValueError('Gauss inválido em zona comum.')
                        a=fsum(wg)
                        if abs(a-e['area_m2'])>max(1e-9,1e-8*e['area_m2']) or any(abs(fsum(w*g[i] for w,g in zip(wg,gp))/a-float(e[k]))>max(1e-8,1e-9*abs(float(e[k]))) for i,k in enumerate(FIELDS)):raise ValueError('Médias/pesos incoerentes na zona comum.')
                    for i,f in enumerate(FACES):
                        candidates_common=[(wood_armer_shell(*[e[k] for k in FIELDS[3:6]])[i],w,e['element']) for e,w in rows]
                        st=spatial_stats(candidates_common)
                        self.common_stats.append(dict(zone=z['id'],members=z['members'],case=case,kind=kind,face=f,coordinate_system='XY global — não atribuído a membro',raw=st['raw'],raw_tag=st['raw_tag'],gauss_raw=max(wood_armer_shell(*g[3:6])[i] for e,_ in rows for g in e['global_gauss']),area_m2=st['area_m2'],design_eligible=False))
                    from .individual_common_design import common_member_demands
                    self.common_member_stats.extend(common_member_demands(z,rows,self.members,case,kind))
                    self.coverage[z['id'],kind]+=1;continue
                member=z['members'][0];angle=radians(self.members[member].get('angle_deg',0.));rec=[]
                for e,w in rows:
                    loc=local_resultants(tuple(float(e[k]) for k in FIELDS),angle)
                    wa=wood_armer_shell(*loc[3:6]);gp=e.get('global_gauss');weights=e.get('gauss_area_weights_m2')
                    if gp is None or weights is None or len(gp)!=4 or any(len(g)!=8 or not all(isfinite(x) for x in g) for g in gp) or len(weights)!=4 or any(not isfinite(x) or x<=0 for x in weights):raise ValueError('Gauss inválido.')
                    if abs(fsum(weights)-e['area_m2'])>max(1e-9,1e-8*e['area_m2']):raise ValueError('Pesos de Gauss incoerentes.')
                    if any(abs(fsum(wg*g[i] for wg,g in zip(weights,gp))/fsum(weights)-float(e[k]))>max(1e-8,1e-9*abs(float(e[k]))) for i,k in enumerate(FIELDS)):raise ValueError('Média de Gauss incoerente.')
                    localgp=[local_resultants(tuple(g),angle) for g in gp];gpwa=[wood_armer_shell(*g[3:6]) for g in localgp]
                    rawgp=[max(range(4),key=lambda j:gpwa[j][i]) for i in range(4)]
                    rec.append((e,w,loc,wa,localgp,gpwa,rawgp))
                from .physical_p99 import prepare_support,fixed_support_stats,guard_base
                if member not in self.support_plans:self.support_plans[member]=prepare_support(z['geometry'],self.members[member],self.mapping[z['id']])
                for i,face in enumerate(FACES):
                    st=spatial_stats([(r[3][i],r[1],r[0]['element']) for r in rec]);peak=next(r for r in rec if r[0]['element']==st['raw_tag']);gppeak=max(rec,key=lambda r:r[5][r[6][i]][i]);j=gppeak[6][i]
                    shear_index=6 if face.startswith('x') else 7; shearpeak=max(((abs(g[shear_index]),r[0]['element'],j,g) for r in rec for j,g in enumerate(r[4])),key=lambda t:t[0]);st.update(shear_raw=shearpeak[0],shear_tag=shearpeak[1],shear_gauss_index=shearpeak[2],shear_concomitant=shearpeak[3]);st.update(element=member,physical=z['physical'],zone=z['id'],face=face,case=case,kind=kind,raw_concomitant=peak[2],gauss_raw=gppeak[5][j][i],gauss_tag=gppeak[0]['element'],gauss_index=j,gauss_concomitant=gppeak[4][j]);st.update(fixed_support_stats(self.support_plans[member],{r[0]['element']:r[3][i] for r in rec}));st['physical_support_h_m']=self.members[member]['h'];guard_base(st);self.stats.append(st)
                    for e,w,loc,wa,localgp,gpwa,rawgp in rec:
                        tag=e['element'];j=rawgp[i];raw=max(wa[i],gpwa[j][i]);key=(member,face,kind,tag);old=self.cells.get(key)
                        if old is None or raw>old['moment'] or (raw==old['moment'] and case<old['case']):
                            self.cells[key]=dict(moment=raw,case=case,tag=tag,concomitant=localgp[j] if gpwa[j][i]>=wa[i] else loc,gauss_index=j if gpwa[j][i]>=wa[i] else None)
                self.coverage[z['id'],kind]+=1
            except (ValueError,TypeError,KeyError,ArithmeticError) as exc:self.errors.append(dict(case=case,kind=kind,physical=z['physical'],zone=z['id'],reason=str(exc)))

    def coverage_rows(self):
        counts=Counter(k for _,k in self.expected)
        return [dict(zone=z['id'],members=z['members'],physical=z['physical'],area_m2=z['geometry'].area,found={k:self.coverage[z['id'],k] for k in counts},expected=dict(counts),complete=all(self.coverage[z['id'],k]==n for k,n in counts.items()),common=len(z['members'])>1,design_eligible=False) for z in self.zones]

    def demands(self,name,face):
        if self.seen!=self.expected:raise ValueError('Inventário de variantes incompleto.')
        rows=[r for r in self.stats if r['element']==name and r['face']==face]
        result={}
        for group,kinds in [('ELU',('ELU',)),('QP',('ELS_QP',)),('ELS',('ELS_C','ELS_F','ELS_QP'))]:
            expected={x for x in self.expected if x[1] in kinds};actual={(r['case'],r['kind']) for r in rows if r['kind'] in kinds}
            if not expected or actual!=expected:result[group]=None;continue
            rr=sorted((r for r in rows if r['kind'] in kinds),key=lambda r:(r['case'],r['kind']))
            result[group]=dict(base=max(rr,key=lambda r:r['base']),raw=max(rr,key=lambda r:r['raw']),gauss=max(rr,key=lambda r:r['gauss_raw']))
        return result


def _demand_tuple(demands):
    return tuple(demands[g]['base']['base'] if demands[g] else None for g in ('ELU','QP','ELS'))


def _option_key(opt):
    r,d=opt;u=max(d['screen_utilization'],d['cover_utilization']);return (u>1+1e-9,u if u>1+1e-9 else 0.,r.As_provided_mm2_per_m,r.diameter_mm,-r.spacing_mm)


def _face_options(demand,geo,mat,face,lower=0.):
    if demand[0] is None:return []
    return sorted(candidates(*demand,geo,mat,face,lower),key=_option_key)


def select_four_faces(demands,geo,mat,*,score=None):
    """Independent face searches; enumerate both layer orders and all actual
    diameter combinations. Score can include RAW local reinforcement volume.
    Keep viable partial candidates when the cage fails. No unproved approval.
    """
    from functools import lru_cache
    @lru_cache(None)
    def options(face,lower=0.):return _face_options(demands[face],geo,mat,face,lower)
    def rank(face,opt):
        if score is not None:return score(face,opt)
        r,d=opt;u=max(d['screen_utilization'],d['cover_utilization']);return u,r.As_provided_mm2_per_m
    def key(face,opt):
        u,weight=rank(face,opt);r=opt[0];return (u>1+1e-9,u if u>1+1e-9 else 0.,weight,r.diameter_mm,-r.spacing_mm)
    independent={f:min(options(f),key=lambda o:key(f,o),default=None) for f in FACES};face_pairs={}
    for side in ('inf','sup'):
        x,y='x_'+side,'y_'+side;pairs={}
        for outer,inner in ((x,y),(y,x)):
            for a in options(outer):
                ka=key(outer,a)
                for b in options(inner,a[0].diameter_mm):
                    kb=key(inner,b);diameters=(a[0].diameter_mm,b[0].diameter_mm);u=max(ka[1],kb[1]);weight=ka[2]+kb[2]
                    k=(u>1+1e-9,u,weight,outer,diameters);geom=(sum(diameters),max(diameters))
                    if geom not in pairs or k<pairs[geom][0]:pairs[geom]=(k,{outer:a,inner:b},outer)
        face_pairs[side]=pairs
    best=None
    for (a,ma),(ka,pa,oa) in face_pairs['inf'].items():
        for (b,mb),(kb,pb,ob) in face_pairs['sup'].items():
            if geo.h*1000-2*geo.c_nom*1000-a-b<max(20.,mat.max_aggregate_mm+5,ma,mb):continue
            u=max(ka[1],kb[1]);k=(u>1+1e-9,u,ka[2]+kb[2],oa,ob)
            if best is None or k<best[0]:best=(k,{**pa,**pb},(oa,ob))
    if best is None:return independent,False,None
    # True means only that the four layers fit; capacity, ELS and
    # detailing are independent explicit blockers.
    return best[1],True,best[2]


def _demand_at_cell(env,name,face,tag):
    groups=(('ELU',),('ELS_QP',),('ELS_C','ELS_F','ELS_QP'));out=[];provenance=[]
    for ks in groups:
        rows=[env.cells.get((name,face,k,tag)) for k in ks];rows=[r for r in rows if r is not None]
        p=max(rows,key=lambda r:r['moment']) if rows else None;out.append(p['moment'] if p else None);provenance.append(p)
    return tuple(out),provenance


def _record(opt):
    if opt is None:return None
    r,d=opt
    return dict(d_mm=r.d_mm,diameter_mm=r.diameter_mm,spacing_mm=r.spacing_mm,As_mm2_m=r.As_provided_mm2_per_m,As_required_mm2_m=r.As_design_mm2_per_m,**d)


def _matching_option(demand,geo,mat,face,base,spacing):
    """Check one existing family at its actual depth/spacing, even if adverse.
    Same rectangular block and EC2 service model as the existing catalogue.
    """
    from .data import Reinforcement, STANDARD_REBAR_SPACINGS_MM
    from .foundation import concrete_properties
    from .calc import _crack_width,durability_assessment
    M,qp,els=demand
    if M is None or spacing not in STANDARD_REBAR_SPACINGS_MM:return None
    r=base[0];dia=r.diameter_mm;d=r.d_mm;h=geo.h*1000;cp=concrete_properties(mat)
    if spacing-dia<max(20.,dia,mat.max_aggregate_mm+5) or spacing>min(3*h,400):return None
    As=pi*dia**2/4*1000/spacing;amin=max(.26*cp['fctm']/mat.fyk,.0013)*1000*d
    fcd,fyd,lam,eta=(cp[k] for k in ('fcd','fyd','lambda','eta'));x=As*fyd/(eta*fcd*1000*lam)
    if As<amin-1e-8 or As>.04*1000*h or x>.45*d or d<=0:return None
    mr=As*fyd*(d-lam*x/2)/1e6
    disc=d*d-2*M*1e6/(eta*fcd*1000);xr=(d-sqrt(disc))/lam if disc>=0 else None
    req=max(amin,eta*fcd*1000*lam*xr/fyd) if xr is not None and xr<=.45*d else None
    rebar=Reinforcement(face,M,req,amin,req,dia,spacing,As,d,d-lam*x/2,x,min(3*h,400.))
    w=_crack_width(qp,rebar,geo,mat,True) if qp is not None else None
    st=_crack_width(els,rebar,geo,mat,False) if els is not None else None
    util=max([M/mr]+([w['wk_mm']/mat.crack_width_limit_mm] if w else [])+([st['sigma_s_MPa']/(mat.steel_stress_limit_ratio*mat.fyk),st['sigma_c_MPa']/(mat.concrete_stress_limit_ratio*mat.fck)] if st else []))
    return rebar,dict(MRd_kNm_m=mr,wk_mm=w['wk_mm'] if w else None,sigma_s_MPa=st['sigma_s_MPa'] if st else None,sigma_c_MPa=st['sigma_c_MPa'] if st else None,screen_utilization=util,cover_utilization=durability_assessment(geo,mat,dia)['utilization'],service_complete=qp is not None and els is not None)


def _profile_utilizations(demands,geo,mat,opt):
    """Vectorised form of the existing cracked-section model for a fixed
    family. Missing ELS remain NaN inputs and are not credited as verified.
    """
    import numpy as np
    from .calc import _crack_width
    from .foundation import concrete_properties
    r,detail=opt;v=np.asarray(demands,float);M,QP,ELS=v.T
    cr=_crack_width(1.,r,geo,mat,True);fct=concrete_properties(mat)['fctm']
    eps=np.maximum(.6*cr['sigma_s_MPa']*QP,(cr['sigma_s_MPa']*QP-.4*fct/cr['rho_eff']*(1+cr['alpha_e']*cr['rho_eff']))) /200000
    wk=cr['srmax_mm']*np.maximum(0.,eps)
    return np.maximum.reduce([M/detail['MRd_kNm_m'],np.nan_to_num(wk/mat.crack_width_limit_mm,nan=0.),np.nan_to_num(cr['sigma_s_MPa']*ELS/(mat.steel_stress_limit_ratio*mat.fyk),nan=0.),np.nan_to_num(cr['sigma_c_MPa']*ELS/(mat.concrete_stress_limit_ratio*mat.fck),nan=0.),np.full(len(M),detail['cover_utilization'])])


def _straight_reference(phi,mat):
    """Conservative straight reference at fyd, poor bond; not actual lbd."""
    from .foundation import concrete_properties
    cp=concrete_properties(mat);fbd=2.25*.7*(1. if phi<=32 else (132-phi)/100)*cp['fctd']
    return max(phi*cp['fyd']/(4*fbd),10*phi,100.)/1000 if fbd>0 else None


def _straight_geometry(local,nominal_local,face,phi,geo,mat):
    from shapely.geometry import box as rectangle
    lbd=_straight_reference(phi,mat);bounds=list(local.bounds);axis=0 if face.startswith('x') else 1
    extent=list(bounds)
    if lbd is not None:extent[axis]-=lbd;extent[axis+2]+=lbd
    geom=rectangle(*extent)
    # Conservative bounding rectangle within the exclusive domain. Do not
    # assume continuation into an interface or credit unproved hooks.
    margin=geo.c_nom+phi/2000
    fits=lbd is not None and nominal_local.buffer(-margin).buffer(1e-9).covers(geom)
    return lbd,extent,geom,bool(fits)


def _local_score_factory(env,name,geo,mat):
    """Rank only geometrically feasible straight local alternatives; charge
    their complete extended footprint once. Still a screening proxy, not bar
    phase/length, verified bond, or adoption. A failed geometry retains RAW.
    """
    import numpy as np
    from .data import STANDARD_REBAR_SPACINGS_MM
    mapping=env.mapping.get(name,{})
    tags=list(mapping);weights=np.array([mapping[t][0] for t in tags]);area=float(weights.sum());profiles={};cache={};components_cache={};extent_cache={}
    member=env.members[name];angle=member.get('angle_deg',0.)
    def loc(g):return rotate(translate(g,-member['x'],-member['y']),-angle,origin=(0,0))
    local_mapping={t:(w,loc(g)) for t,(w,g) in mapping.items()};nominal_local=loc(env.geometry[name])
    # Precompute physical cell adjacency once. Candidate masks change, not
    # geometry. Component bounding rectangles suffice for straight extents.
    from shapely import STRtree
    from shapely.geometry import box as rectangle
    geoms=[local_mapping[t][1] for t in tags];adj=[[] for _ in tags];bounds=[g.bounds for g in geoms]
    if geoms:
        pairs=STRtree(geoms).query(geoms,predicate='dwithin',distance=1e-8)
        for i,j in zip(*pairs):
            if i!=j:adj[int(i)].append(int(j))
    def regions(mask):
        remaining=set(np.flatnonzero(mask).tolist());out=[]
        while remaining:
            seed=min(remaining);remaining.remove(seed);ids=[seed];stack=[seed]
            while stack:
                for j in adj[stack.pop()]:
                    if j in remaining:remaining.remove(j);ids.append(j);stack.append(j)
            bb=rectangle(min(bounds[i][0] for i in ids),min(bounds[i][1] for i in ids),max(bounds[i][2] for i in ids),max(bounds[i][3] for i in ids))
            out.append((ids,bb))
        return out
    for f in FACES:
        profiles[f]=np.asarray([_demand_at_cell(env,name,f,t)[0] for t in tags],float).reshape(-1,3)
    def score(f,opt):
        r,d=opt;k=f,r.diameter_mm,r.spacing_mm,r.d_mm
        if k in cache:return cache[k]
        u=max(d['screen_utilization'],d['cover_utilization']);base_volume=area*r.As_provided_mm2_per_m
        profile=profiles[f]
        if len(profile):
            ub=_profile_utilizations(profile,geo,mat,opt);exceed=ub>1+1e-9;final=ub.copy();extra=0.
            if exceed.any() and r.spacing_mm/2 in STANDARD_REBAR_SPACINGS_MM:
                stronger=_matching_option((0.,None,None),geo,mat,f,opt,r.spacing_mm/2)
                if stronger:
                    ur=_profile_utilizations(profile,geo,mat,stronger);mask=exceed.tobytes();key=(mask,f[0],r.diameter_mm)
                    if key not in extent_cache:
                        if mask not in components_cache:components_cache[mask]=regions(exceed)
                        covered=[];extents=[]
                        for ids,g in components_cache[mask]:
                            _,_,extent,fits=_straight_geometry(g,nominal_local,f,r.diameter_mm,geo,mat)
                            if fits:covered.extend(ids);extents.append(extent)
                        extent_cache[key]=(covered,unary_union(extents).area if extents else 0.)
                    covered,extended_area=extent_cache[key]
                    if covered:
                        final[covered]=ur[covered];extra=extended_area*(stronger[0].As_provided_mm2_per_m-r.As_provided_mm2_per_m)
            u=max(u,float(final.max()));base_volume+=extra
        cache[k]=(u,base_volume);return cache[k]
    return score


def _components(tags,mapping):
    """Join touching or overlapping exceedance cells; retain true geometry."""
    groups=[]
    for tag in sorted(tags):
        g=mapping[tag][1];hits=[i for i,(_,p) in enumerate(groups) if p.intersects(g) or p.distance(g)<=1e-8]
        ids={tag};geoms=[g]
        for i in reversed(hits):ts,gg=groups.pop(i);ids.update(ts);geoms.append(gg)
        groups.append((ids,unary_union(geoms)))
    return groups


def design_nominal(env,entries,project):
    """Unqualified P99 never reduces base steel. Every cell's RAW/Gauss envelope is
    then checked against the selected base; a same-layer interleaved family
    can be screened only if its effective spacing belongs to the catalogue.
    No local length or anchorage is fabricated: zones are minimum demand
    footprints, reinforcement extension remains pending.
    """
    from .data import STANDARD_REBAR_SPACINGS_MM
    byname={e['name']:e for e in entries};result=[]
    for name,m in env.members.items():
        cover=byname[name].get('geometry',{}).get('c_nom',project.geometry.c_nom)
        geo=replace(project.geometry,B=m['B'],L=m['L'],h=m['h'],c_nom=cover);mat=project.materials
        dd={f:env.demands(name,f) for f in FACES};demands={f:_demand_tuple(dd[f]) for f in FACES}
        score=_local_score_factory(env,name,geo,mat)
        selected,cage,order=select_four_faces(demands,geo,mat,score=score)
        for face in FACES:
            opt=selected[face];row=dict(element=name,physical=env.owners[name],section=face,face=face,status='POR VERIFICAR',design_eligible=False,complete=all(v is not None for v in demands[face]),base_candidate=_record(opt),candidate_cage_compatible=cage,outer_layers=order,demands=dd[face],scope=SCOPE,local_zones=[])
            if opt is None:
                row['candidate_search_state']='SEM_RESPOSTA' if demands[face][0] is None else 'SEM_CANDIDATO_INDIVIDUAL'
                row['reason']='Sem campo integral por face/combinação.' if demands[face][0] is None else 'Sem armadura base no catálogo para a solicitação distribuída; RAW preservado e não verificado.'
                result.append(row);continue
            row['candidate_search_state']='CANDIDATO_INDIVIDUAL' if not _option_key(opt)[0] else 'CANDIDATO_DESFAVORAVEL'
            row['base_plus_local_score_utilization'],row['steel_volume_proxy_mm2_m']=score(face,opt)
            row['cage_screen_satisfied']=bool(cage and all(demands[f][1] is not None and demands[f][2] is not None and selected[f] is not None and score(f,selected[f])[0]<=1+1e-9 for f in FACES))
            row['optimization_scope']='Catálogo por face: base + extensão reta de referência integral, união das envolventes sem dupla área. Sem redução RAW na pesquisa se a extensão não cabe na zona exclusiva; sem prova de fase, aderência ou adoção.'
            mapping=env.mapping.get(name,{})
            # Missing ELS blocks local adoption; no absent demand replaced by a satisfied check.
            needs={};basefail=False
            for tag in mapping:
                demand,prov=_demand_at_cell(env,name,face,tag);test=_matching_option(demand,geo,mat,face,opt,opt[0].spacing_mm)
                if test is None or _option_key(test)[0]:needs[tag]=(demand,prov)
            for tags,g in _components(needs,mapping):
                demand=tuple(max((needs[t][0][i] for t in tags if needs[t][0][i] is not None),default=None) for i in range(3));prov=[next((needs[t][1][i] for t in sorted(tags) if needs[t][0][i]==demand[i]),None) for i in range(3)]
                spacing=opt[0].spacing_mm/2;reinforced=_matching_option(demand,geo,mat,face,opt,spacing) if spacing in STANDARD_REBAR_SPACINGS_MM else None
                local=rotate(translate(g,-m['x'],-m['y']),-m.get('angle_deg',0.),origin=(0,0));adequate=reinforced is not None and not _option_key(reinforced)[0] and all(v is not None for v in demand)
                phi=opt[0].diameter_mm;nominal_local=rotate(translate(env.geometry[name],-m['x'],-m['y']),-m.get('angle_deg',0.),origin=(0,0))
                lbd,extent,extent_geom,fits=_straight_geometry(local,nominal_local,face,phi,geo,mat)
                row['local_zones'].append(dict(straight_lbd_reference_m=lbd,straight_extent_local_m=extent,straight_extent_fits=bool(fits),straight_extent_area_m2=extent_geom.area,straight_extent_scope='Hipótese reta a fyd, aderência desfavorável η1=0,7, margem de centro do varão cnom+Ø/2, sem atravessar área comum; sem crédito de dobra ou ancoragem efetiva.',tags=sorted(tags),area_m2=g.area,local_bounds_m=list(local.bounds),geometry_wkt_global=g.wkt,orientation_deg=m.get('angle_deg',0.)+(90 if face.startswith('y') else 0),demand=dict(zip(('ELU','QP','ELS'),demand)),governing=prov,combined_candidate=_record(reinforced),additional_family=dict(diameter_mm=opt[0].diameter_mm,spacing_mm=opt[0].spacing_mm,offset_mm=spacing) if reinforced else None,capacity_screen_satisfied=adequate,anchorage='POR VERIFICAR — extensão fora da zona de solicitação por definir',status='CANDIDATO LOCAL — NÃO ADOTADO' if adequate else 'SEM CANDIDATO LOCAL DEMONSTRADO'))
                basefail=basefail or not adequate or not fits
            row['local_capacity_screen_satisfied']=all(z['capacity_screen_satisfied'] for z in row['local_zones']) and row['complete'];row['local_combined_screen_satisfied']=not basefail and row['complete'];row['local_straight_extent_demonstrated']=bool(row['local_zones']) and all(z['straight_extent_fits'] for z in row['local_zones']);row['reason']='Sem aprovação: '+SCOPE
            if not row['complete']:row['reason']+=' ELS/ELU incompleto.'
            if not cage:row['reason']+=' Gaiola comum não demonstrada.'
            if any(z['common'] and name in z['members'] for z in env.coverage_rows()):row['reason']+=' Zona comum e continuidade de armaduras por compatibilizar.'
            if basefail:row['reason']+=' Existem zonas RAW sem capacidade ou extensão reta de referência suficiente.'
            result.append(row)
    return result
