"""Transfer of moment on an actual open perimeter.
General EC2 6.39/6.40 uses centroid transport exactly once. For arbitrary
clipped shapes, this is a comparison, not an extension of the code scope.
"""
from math import hypot, isfinite, pi


def general_open(seg, x, y, b, l, dmm, V, Mx, My, W, k, circular=False):
    lengths=[hypot(z[0]-a[0],z[1]-a[1]) for a,z in seg]
    u=sum(lengths)
    if u<=1e-10:raise ValueError('Contorno degenerado.')
    gx=sum(s*(a[0]+z[0])/2 for s,(a,z) in zip(lengths,seg))/u
    gy=sum(s*(a[1]+z[1])/2 for s,(a,z) in zip(lengths,seg))/u
    mx,my=Mx-V*(gy-y),My-V*(gx-x)
    wx,wy=W(seg,1,gy),W(seg,0,gx)
    if min(wx,wy)<=1e-12:raise ValueError('Contorno sem módulo W numa direção.')
    kx,ky=(.6,.6) if circular else (k(l/b),k(b/l))
    v=(abs(V)/u+kx*abs(mx)/wx+ky*abs(my)/wy)/dmm
    if not isfinite(v):raise ValueError('Transferência de momento não finita.')
    return dict(vEd_MPa=v,u_m=u,gx_m=gx,gy_m=gy,Mx_G_kNm=mx,My_G_kNm=my,Wx_m2=wx,Wy_m2=wy,kx=kx,ky=ky)


def inward_at_u1(seg,x,y,b,l,d,V,Mx,My,gaps,W,k):
    """6.44/6.46 for rectangular flush support, inward eccentricity ONLY.
    Gaps ordered left/right/bottom/top; moment sign follows FootingsEC7.
    Returns None outside this exact domain. Caller must check unmodified u1.
    """
    sides=[i for i,g in enumerate(gaps) if abs(g)<1e-8]
    if V<=1e-8 or len(sides) not in (1,2):return None
    if len(sides)==2 and (sides[0]//2==sides[1]//2):return None
    mx,my=Mx,My
    normal=[my,-my,mx,-mx]
    if any(normal[i]<-1e-8 for i in sides):return None
    if len(sides)==2:
        us=min(b/2,1.5*d)+min(l/2,1.5*d)+pi*d
        return dict(vEd_MPa=V/(us*d*1000),u_star_m=us,method='6.46: canto encostado, excentricidades interiores')
    side=sides[0]
    if side in (0,1):
        parallel,perp=l,b;Mpar=mx;axis,origin=1,y
    else:
        parallel,perp=b,l;Mpar=my;axis,origin=0,x
    us=parallel+2*min(perp/2,1.5*d)+2*pi*d
    w=W(seg,axis,origin)
    if w<=1e-12:return None
    v=(V/us+k(perp/(2*parallel))*abs(Mpar)/w)/(1000*d)
    return dict(vEd_MPa=v,u_star_m=us,method='6.44/6.45: bordo encostado, excentricidade normal interior')


SIMPLIFIED_BETA = {'interior': 1.15, 'bordo': 1.40, 'canto': 1.50}


def simplified_class(hit_sides):
    """Classify a conventional rectangular-foundation contour, not a cut.

    Sides are numbered left/right/bottom/top. Opposite sides, three/four
    sides, or an unknown topology do not have a Fig. 6.21N classification.
    """
    sides = set(hit_sides)
    if not sides <= {0, 1, 2, 3}:
        raise ValueError('Bordos do perímetro inválidos.')
    if not sides:
        return 'interior'
    if len(sides) == 1:
        return 'bordo'
    if len(sides) == 2 and not ({0, 1} <= sides or {2, 3} <= sides):
        return 'canto'
    return None


def simplified_stress(beta, force_kN, u_m, d_mm):
    """MPa, from kN/(m mm). Only explicit Fig. 6.21N coefficients."""
    if beta not in SIMPLIFIED_BETA.values() or not all(isfinite(v) for v in (force_kN,u_m,d_mm)) or min(u_m,d_mm)<=0:
        raise ValueError('Dados inválidos para β simplificado.')
    return beta*abs(force_kN)/(u_m*d_mm)


def audit_simplified_applicability(perimeters, *, beta_class, gaps, polygon,
                                    interference, reverse, beam_terminals,
                                    residual):
    """Evidence ledger, not a normative approval or a new beta formula.

    Foundation geometry and reactions cannot demonstrate the slab/column
    framing conditions in 6.4.3(6). The general comparison is a separate
    diagnostic for 6.4.4(2), not a claim that arbitrary open shapes qualify.
    Compare the same physical contour before comparing envelopes.
    """
    face_class = None if polygon else simplified_class([i for i,g in enumerate(gaps) if abs(g)<=1e-8])
    conditions = {
        'lateral_stability_independent': 'NÃO DEMONSTRADA',
        'adjacent_spans_within_25_percent': 'NÃO DEMONSTRADA',
        'foundation_eccentricity_6_51': 'COMPARAÇÃO GERAL DIAGNÓSTICA',
    }
    reasons = ['6.4.3(6): sistema de estabilidade lateral não documentado.',
               '6.4.3(6): vãos adjacentes da superestrutura não documentados.',
               '6.4.4(2): transferência de momentos em sapatas exige fundamentação específica.']
    if beta_class is None: reasons.append('Sem classe simplificada demonstrada para o perímetro.')
    if polygon: reasons.append('União poligonal: classificação retangular não aplicável automaticamente.')
    if beta_class is not None and face_class != beta_class:
        reasons.append('Classe do contorno de controlo difere da posição da face do apoio.')
    if interference: reasons.append('Interferência de outros apoios ou ações lineares.')
    if reverse: reasons.append('Inversão de esforço: mecanismo e armadura da face oposta por verificar.')
    if beam_terminals: reasons.append('Transferência concomitante por terminais de vigas no volume de controlo.')
    if residual: reasons.append('Contornos residuais exigem mecanismo resistente distinto.')
    comparable=[]; fallback=0; invalid=0
    for p in perimeters:
        if not p.get('eligible') or p.get('mechanism_pending'):continue
        if p.get('beta') is None:
            fallback+=1;continue
        s,g=p.get('ratio'),p.get('general_ratio')
        if not all(isinstance(v,(int,float)) and isfinite(v) and v>=0 for v in (s,g)):
            invalid+=1;continue
        comparable.append(dict(a_m=p['a_m'],u_m=p['u_m'],contour_kind=p['contour_kind'],simplified_ratio=s,general_ratio=g))
    disagreement=[p for p in comparable if p['simplified_ratio']<=1<p['general_ratio']]
    reverse_disagreement=[p for p in comparable if p['general_ratio']<=1<p['simplified_ratio']]
    if disagreement: reasons.append('Comparação geral excede a resistência em contorno satisfeito pelo β simplificado.')
    if invalid: reasons.append('Comparação em falta ou não finita.')
    if fallback: reasons.append('Contornos com recurso ao método geral; não contabilizados como β simplificado.')
    outside=bool(beta_class is None or polygon or interference or reverse or beam_terminals or residual or face_class!=beta_class or fallback or invalid)
    scope_status=('FORA DO ÂMBITO SIMPLIFICADO' if outside else 'DIVERGÊNCIA — AVALIAÇÃO ESPECÍFICA' if disagreement else 'CONDIÇÕES NORMATIVAS NÃO DEMONSTRADAS')
    return dict(status='POR VERIFICAR',scope_status=scope_status,design_eligible=False,conditions=conditions,reasons=reasons,
                support_face_class=face_class,control_class=beta_class,face_gaps_m=list(gaps),
                beam_terminals_in_volume=bool(beam_terminals),comparable_contours=len(comparable),
                fallback_general_contours=fallback,invalid_comparisons=invalid,
                simplified_below_general_above=len(disagreement),general_below_simplified_above=len(reverse_disagreement),
                governing_disagreement=max(disagreement,key=lambda p:p['general_ratio'],default=None),
                general_governing=max(comparable,key=lambda p:p['general_ratio'],default=None),
                simplified_governing=max(comparable,key=lambda p:p['simplified_ratio'],default=None))


BETA_AUDIT_HEADERS = ('Caso','Fundação','Nó','Classe da face','Classe do controlo','β solicitado',
                      'Contornos comparados','Simplificado ≤ 1 / geral > 1',
                      'Geral ≤ 1 / simplificado > 1','Recurso ao geral','Âmbito','Estado','Fundamentação')


def beta_audit_rows(result):
    """One compact evidence row per support and case, not per contour."""
    for c in result.cases:
        for v in c.horizontal_audit.get('punching_details',[]):
            a=v.get('beta_applicability')
            if a is None:continue
            yield [c.case,v['element'],v['node'],a['support_face_class'] or '—',a['control_class'] or '—',v.get('beta_simplified'),
                   a['comparable_contours'],a['simplified_below_general_above'],a['general_below_simplified_above'],a['fallback_general_contours'],a.get('scope_status','NÃO DEMONSTRADO'),a['status'],' '.join(a['reasons'])]
