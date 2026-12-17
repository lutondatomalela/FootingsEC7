"""Uniaxial EC2 N-M section diagnostic by strain compatibility.
Rectangular concrete, fck <= 50 MPa, parabola-rectangle diagram (§3.1.7),
steel with horizontal yield branch (§3.2.7), no tension concrete. Explicit
provided steel at both levels; no credit for unmodelled reinforcement.
Does NOT cover transverse stress, torsion, punching, ELS or regions D.
"""
from math import isfinite,sqrt,cos,sin,radians
import numpy as np
from .foundation import concrete_properties

SCOPE='EC2 §§3.1.7, 3.2.7, 6.1 — interação uniaxial N-M, secção retangular, aço por face declarado; armadura distribuída idealizada. Sem interação 3D, amarração, regiões D ou ELS.'


def nm_capacity(*,b_mm,h_mm,As_top_mm2,As_bottom_mm2,a_top_mm,a_bottom_mm,materials,N_tension_kN,M_bottom_kNm,apply_min_eccentricity=False):
    b,h,at,ab,ct,cb,N,M=map(float,(b_mm,h_mm,As_top_mm2,As_bottom_mm2,a_top_mm,a_bottom_mm,N_tension_kN,M_bottom_kNm))
    if not all(isfinite(x) for x in (b,h,at,ab,ct,cb,N,M)) or min(b,h,ct,cb)<=0 or min(at,ab)<0 or ct+cb>=h or at+ab>=b*h or not 12<=materials.fck<=50:raise ValueError('Secção N-M fora do domínio.')
    cp=concrete_properties(materials);fcd,fyd=cp['fcd'],cp['fyd'];Es=200000.
    if not all(isfinite(x) and x>0 for x in (fcd,fyd)):raise ValueError('Materiais N-M inválidos.')
    ec2=.002;ecu=.0035
    # Compression strain and stress positive; tensile axial force positive in output.
    def stress(e):
        u=np.clip(np.asarray(e)/ec2,0.,1.);return fcd*(2*u-u*u)
    def state(x,areas,levels):
        if x==0.:
            fs=-fyd*areas;return -fs.sum()/1000.,float(np.dot(fs,h/2-levels))/1e6
        if np.isinf(x):
            eps=np.full(2,ec2);Fc=fcd*b*h;Mc=0.
        else:
            e_top=ecu if x<=h else ec2/(1.-3*h/(7*x));eps=e_top*(1.-levels/x)
            # Breakpoints where strains pass ec2 and zero, so 2-point Gauss
            # integrates stress (degree 2) and first moment (degree 3) exactly.
            cuts=sorted(set([0.,h,*[v for v in (x,x*(1.-ec2/e_top)) if 0.<v<h]]));Fc=Mc=0.
            for lo,hi in zip(cuts,cuts[1:]):
                y=(lo+hi)/2+np.array([-1.,1.])*(hi-lo)/(2*sqrt(3.));f=b*stress(e_top*(1.-y/x))*(hi-lo)/2
                Fc+=float(f.sum());Mc+=float(np.dot(f,h/2-y))
        # Avoid double-counting concrete displaced by steel.
        fs=(np.clip(Es*eps,-fyd,fyd)-stress(eps))*areas
        return -(Fc+float(fs.sum()))/1000.,(Mc+float(np.dot(fs,h/2-levels)))/1e6
    def limit(areas,levels):
        # x = h*u/(1-u), u from 0 to 1, all-tension to uniform compression.
        nt,mt=state(0.,areas,levels);nc,mc=state(np.inf,areas,levels)
        tol=max(1e-8,1e-9*max(abs(nt),abs(nc),1.))
        if N>nt+tol or N<nc-tol:return None
        if N>=nt-tol:return mt
        if N<=nc+tol:return mc
        lo,hi=0.,1.
        for _ in range(90):
            u=(lo+hi)/2;x=h*u/(1-u);nf,mf=state(x,areas,levels)
            if nf>N:lo=u
            else:hi=u
            if abs(nf-N)<=tol:return mf
        return state(h*((lo+hi)/2)/(1-(lo+hi)/2),areas,levels)[1]
    areas=np.array([at,ab]);levels=np.array([ct,h-cb]);nt=(at+ab)*fyd/1000.;nc=state(np.inf,areas,levels)[0]
    upper=limit(areas,levels);reverse=limit(areas[::-1],h-levels[::-1]);lower=None if reverse is None else -reverse
    if upper is None or lower is None:
        return dict(status='CANDIDATO DESFAVORÁVEL',N_tension_kN=N,M_bottom_kNm=M,N_min_kN=nc,N_max_kN=nt,M_min_kNm=None,M_max_kNm=None,reason='Esforço axial fora do domínio resistente.',scope=SCOPE)
    if lower>upper+1e-7:raise ValueError('Domínio N-M degenerado/inconsistente.')
    # §6.1(4): for symmetric reinforcement in compression, verify both
    # signs if the applied bending is smaller than the minimum eccentricity.
    # Keep the original load distinct from the supplemental design moment.
    symmetric=abs(at-ab)<=1e-8*max(1.,at,ab) and abs(ct-cb)<=1e-8*max(ct,cb)
    e0=max(h/30.,20.) if apply_min_eccentricity and N<0 and symmetric else 0.
    min_moment=-N*e0/1000.
    demands=[M] if abs(M)>=min_moment else [-min_moment,min_moment]
    ok=all(lower-1e-7<=m<=upper+1e-7 for m in demands)
    return dict(minimum_eccentricity_mm=e0,design_moments_kNm=demands,minimum_eccentricity_checked=bool(apply_min_eccentricity and N<0 and symmetric),status='COMPARAÇÃO N-M SATISFEITA — POR VERIFICAR' if ok else 'CANDIDATO DESFAVORÁVEL',N_tension_kN=N,M_bottom_kNm=M,N_min_kN=nc,N_max_kN=nt,M_min_kNm=lower,M_max_kNm=upper,scope=SCOPE)


def attach_nm(result,config,materials):
    """Use actual candidate reinforcement, including distinct face areas; no invented steel.
    Width must be complete and contiguous, normal aligned with member bars.
    Mz, Ft, Mn and shear remain separate, not ignored in final qualification.
    """
    from .section_trace import OK
    pads={p['name']:p for p in config.get('members',[])}
    from collections import defaultdict
    candidates=defaultdict(list)
    for v in result.design_screen:
        if v.get('section','').startswith(('x —','y —')):
            candidates[v['element'],v['section'][0]].append(v)
    individual=getattr(result,'mesh_audit',{}).get('individual_design')
    if individual:
        from .network_individual_design import plate_candidates
        faces=plate_candidates(result)
    for case in result.cases:
        if case.kind!='ELU' or case.status!='VERIFICAR':continue
        for row in case.horizontal_audit.get('complementary_partitions',[]):
            v=row.get('local_trace',{});out=dict(status='POR VERIFICAR',scope=SCOPE,candidate_complete=False,comparison_performed=False,blocker='TRACE')
            row['local_nm']=out
            try:
                if v.get('status')!=OK or not v.get('width_complete') or v.get('N_tension_kN') is None:raise ValueError('Traço local incompleto ou componentes horizontais indisponíveis.')
                out['blocker']='GEOMETRY'
                if row['physical_element']!=row['member']:raise ValueError('Placa unida: distribuição e continuidade reais de armaduras por faixa não demonstradas.')
                p=pads[row['member']];n=np.asarray(row['normal_global'],float);a=radians(p.get('angle_deg',0.));x=np.array([cos(a),sin(a)]);y=np.array([-sin(a),cos(a)])
                norm=float(np.linalg.norm(n))
                if n.shape!=(2,) or not np.isfinite(n).all() or norm<=1e-9 or not isfinite(a):raise ValueError('Normal ou orientação inválida.')
                n/=norm;dx,dy=abs(n@x),abs(n@y)
                if max(dx,dy)<1.-1e-8:raise ValueError('Corte não alinhado com uma direção de armadura.')
                direction='x' if dx>=dy else 'y';out.update(direction=direction,blocker='REINFORCEMENT')
                if individual:
                    low=faces.get((row['member'],direction+'_inf'));high=faces.get((row['member'],direction+'_sup'))
                    if low is None or high is None:raise ValueError('Candidatos físicos das duas faces indisponíveis.')
                    rows=[low]
                else:rows=candidates.get((row['member'],direction),[])
                if len(rows)>1:raise ValueError('Armaduras candidatas duplicadas; não selecionar implicitamente.')
                if not rows:raise ValueError('Armadura candidata indisponível: sem registo para esta direção.')
                c=rows[0];out['candidate_source_reason']=c.get('reason','')
                if not all(isinstance(c.get(k),(float,int)) and not isinstance(c[k],bool) and isfinite(c[k]) and c[k]>0 for k in ('As_provided','d_mm')):
                    raise ValueError('Armadura candidata indisponível: sem área ou altura útil válida.')
                out['blocker']='SECTION'
                width=v['width_intersected_m'];h=float(p['h'])*1000.;A=c['As_provided']*width;cover=h-c['d_mm'];At=high['As_provided']*width if individual else A;ct=h-high['d_mm'] if individual else cover
                out.update(nm_capacity(b_mm=width*1000,h_mm=h,As_top_mm2=At,As_bottom_mm2=A,a_top_mm=ct,a_bottom_mm=cover,materials=materials,N_tension_kN=v['N_tension_kN'],M_bottom_kNm=v['M_bottom_kNm'],apply_min_eccentricity=True),direction=direction,As_top_mm2=At,As_bottom_mm2=A,bar_diameter_mm=c.get('bar_diameter_mm'),bar_spacing_mm=c.get('bar_spacing_mm'),candidate_complete=bool(c.get('complete')),comparison_performed=True,blocker=None if c.get('complete') else 'COVERAGE',other_actions_6d=v['local_6d'],limitation='Armadura contínua por metro, não contagem real de varões; convergência, interação 3D, ancoragem e regiões D pendentes.')
            except (ValueError,TypeError,KeyError,ArithmeticError) as exc:out['reason']=str(exc)


def export_rows(result):
    for c in result.cases:
        for r in c.horizontal_audit.get('complementary_partitions',[]):
            if 'local_nm' in r:yield dict(caso=c.case,tipo=c.kind,member=r['member'],id=r['id'],**r['local_nm'])
