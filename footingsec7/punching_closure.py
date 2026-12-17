"""Layout audit. 6.52 is applied at u1 only; no implicit extension to arbitrary cuts."""
from math import hypot,isfinite,pi
from dataclasses import replace
from .foundation import concrete_properties
from .punching_mesh import physical_base


def anchorage_geometry(h,cover,phi,chord,materials=None):
    if not all(isfinite(x) for x in (h,cover,phi,chord)) or min(h,phi,chord)<=0 or cover<0:raise ValueError('Geometria de amarração inválida.')
    mandrel=(4 if phi<=16 else 7)*phi;tail=max(5*phi,50.);height=h-2*cover-phi;need=mandrel+phi+tail
    fits=min(height,chord)>=need;extra={}
    if materials is not None:
        cp=concrete_properties(materials);fcd=min(cp['fcd'],concrete_properties(replace(materials,fck=55.))['fcd'])
        force=pi*phi**2/4*cp['fyd'];max_mandrel=min(height,chord)-phi-tail
        inv_ab=max_mandrel*fcd/force-1/(2*phi)
        fits=bool(fits and inv_ab>0)
        extra=dict(mandrel_max_mm=max_mandrel,force_full_yield_kN=force/1000.,ab_min_mm=1/inv_ab if inv_ab>0 else None)
    return dict(mandrel_mm=mandrel,tail_135_mm=tail,available_height_mm=height,required_envelope_mm=need,available_chord_mm=chord,
        status='PORMENOR POR CONFIRMAR' if fits else 'GEOMETRIA INSUFICIENTE',reference='EC2 8.3, Quadro 8.1N e (8.1); 8.5, Figura 8.5a',
        reason='Ensaio geométrico conservador: a_b mínimo deduzido de (8.1) à tensão fyd, quando aplicável. Confirmar a_b real, varão interior, camadas, fechos, interferências e recobrimento.',**extra)


def check_hook_detail(materials, *, phi_mm, mandrel_mm, tail_mm, angle_deg, ab_mm,
                      force_kN, inside_bar_mm, cover_mm, required_cover_mm,
                      available_height_mm, available_chord_mm):
    """Numerical checks for an explicitly specified 135-degree hook detail.
    Applies 8.1 even when exemption might apply; ab and force must describe
    the actual detail. Checks neither unknown collision nor confinement.
    """
    vals=(phi_mm,mandrel_mm,tail_mm,angle_deg,ab_mm,force_kN,inside_bar_mm,cover_mm,required_cover_mm,available_height_mm,available_chord_mm)
    if not all(isfinite(x) for x in vals) or min(phi_mm,mandrel_mm,tail_mm,ab_mm,inside_bar_mm,available_height_mm,available_chord_mm)<=0 or min(force_kN,cover_mm,required_cover_mm)<0:raise ValueError('Dados do gancho inválidos.')
    cp=concrete_properties(materials);fcd=min(cp['fcd'],concrete_properties(replace(materials,fck=55.))['fcd']);fyd=cp['fyd']
    required=max((4 if phi_mm<=16 else 7)*phi_mm,1000*force_kN*(1/ab_mm+1/(2*phi_mm))/fcd)
    envelope=mandrel_mm+phi_mm+tail_mm
    checks=[('Mandril (aço e betão)',required,mandrel_mm),('Prolongamento 135°',max(5*phi_mm,50.),tail_mm),('Recobrimento',required_cover_mm,cover_mm),('Altura disponível',envelope,available_height_mm),('Largura disponível',envelope,available_chord_mm),('Força no ramo',force_kN,pi*phi_mm**2/4*fyd/1000),('Varão interior (critério conservador)',phi_mm,inside_bar_mm),('Varão cabe no mandril',inside_bar_mm,mandrel_mm)]
    rows=[dict(check=k,effect=e,limit=l,ratio=e/l if l>0 else None,status='OK COMPARAÇÃO' if e<=l+1e-9 else 'NÃO OK') for k,e,l in checks]
    if abs(angle_deg-135)>1e-8:rows.append(dict(check='Ângulo de gancho suportado',effect=angle_deg,limit=135.,status='NÃO OK'))
    return dict(status='NÃO OK' if any(r['status']=='NÃO OK' for r in rows) else 'COMPARAÇÕES OK — PORMENOR POR VALIDAR',mandrel_required_mm=required,checks=rows,reference='8.3 (8.1); 8.5 Figura 8.5a',note='Dados reais do gancho e varão interior obrigatórios; confirmar geometria tridimensional, colisões, posição das camadas e a força no início da curva.')


def verify_layout(p,support,results,proposal,cover_mm,face_shape,materials=None):
    d=results[0]['d_mm'];dm=d/1000.;face=face_shape(*support);base=physical_base(p)
    rings=proposal['rings'];sr=proposal['sr_mm'];dia=proposal['diameter_mm'];vbase=proposal['vRd_c_u1_MPa'];fy=proposal['fywd_ef_MPa'];u1=proposal['u1_m']
    first=rings[0]['a_m'];last=rings[-1]['a_m'];aout=proposal['aout_m'];outer=face.buffer(aout,quad_segs=128).boundary.intersection(base).difference(base.boundary);uo=outer.length
    within=[r for r in rings if r['a_m']<=2*dm+1e-8]
    coverage=(len(within)>=2 and .3*dm<first<=.5*dm+1e-8 and sr<=.75*d+1e-8 and last>=aout-1.5*dm-1e-8 and all(abs((b['a_m']-a['a_m'])*1000-sr)<1e-6 for a,b in zip(rings,rings[1:])))
    asw=min((r['Asw_mm2'] for r in within),default=0.);vrd=min(1.5*vbase,.75*vbase+1.5*asw*fy/(sr*u1*1000)) if coverage else 0.
    rows=[]
    for i,r in enumerate(results):
        for g in r['perimeters']:
            if not g.get('eligible',True):continue
            a=g['a_m'];effect=g['vEd_MPa'];limit=g['vRd_MPa'];ref='6.53 AC:2012' if a==0 else '6.50';kind=g.get('contour_kind','equidistante')
            if abs(a-2*dm)<1e-8 and not g.get('mechanism_pending') and kind=='equidistante' and vrd>limit:limit=vrd;ref='6.52 A1:2019 (u1)'
            status='NÃO OK' if effect>limit+1e-9 else 'OK COMPARAÇÃO'
            if g.get('mechanism_pending') or (0<a<2*dm-1e-8 and effect>limit+1e-9 and coverage):status='POR VERIFICAR'
            rows.append(dict(case=r.get('case',str(i+1)),a_m=a,contour_kind=kind,u_m=g['u_m'],effect_MPa=effect,resistance_MPa=limit,ratio=effect/limit,reference=ref,status=status))
        uu=[g for g in r['perimeters'] if abs(g['a_m']-2*dm)<1e-8 and g.get('eligible',True)]
        e=max((g['vEd_MPa']*g['u_m']/uo for g in uu),default=float('inf')) if uo>1e-9 else float('inf')
        rows.append(dict(case=r.get('case',str(i+1)),a_m=aout,contour_kind='exterior 6.54',u_m=uo,effect_MPa=e if isfinite(e) else None,resistance_MPa=vbase,ratio=e/vbase if isfinite(e) else None,reference='6.54; 9.4.3',status='OK GEOMÉTRICO' if coverage and e<=vbase*(1+1e-4) else 'NÃO OK',note='Sem crédito adicional de pressão além de u1; verificar ações adicionais e mecanismo do contorno exterior.'))
    anchors=[]
    for j,r in enumerate(rings,1):
        pts=r['coordinates_local_m']
        for k in range(0,len(pts)-1,2):
            a,b=pts[k:k+2];chord=1000*hypot(a[0]-b[0],a[1]-b[1]);anchors.append(dict(ring=j,leg1=k+1,leg2=k+2,**anchorage_geometry(p.h*1000,cover_mm,dia,chord,materials)))
        if len(pts)%2:anchors.append(dict(ring=j,leg1=len(pts),status='RAMO SEM PAR'))
    return dict(perimeter_checks=rows,anchorage_checks=anchors,coverage_ok=coverage,actual_uout_m=uo,minimum_ring_Asw_mm2=asw,vRd_cs_checked_u1_MPa=vrd,inner_pending=sum(v['status']=='POR VERIFICAR' for v in rows),adverse=sum(v['status']=='NÃO OK' for v in rows),anchorage_geometry_adverse=sum(v['status']!='PORMENOR POR CONFIRMAR' for v in anchors))


def audit_outer_actual(proposal,case,detail,*,error=None):
    """Replace the geometry-only outer check by an actual load-volume audit.
    No favourable credit beyond the former u1-based estimate: retain the
    larger of that estimate and the recovered concomitant stress. This is
    still a comparison, not qualification of irregular mechanisms.
    """
    rows=[r for r in proposal['perimeter_checks'] if r['case']==case and r['contour_kind']=='exterior 6.54']
    if len(rows)!=1:raise ValueError('Contorno exterior sem correspondência unívoca.')
    row=rows[0];a=proposal['aout_m'];row['reference']='6.54; 9.4.3; recuperação de ações do volume exterior'
    row['reference_effect_MPa']=row.get('effect_MPa')
    if detail is None:
        row.update(status='POR VERIFICAR' if row['status']!='NÃO OK' else 'NÃO OK',note='Contorno exterior real indisponível: '+str(error));return
    eligible=[g for g in detail['perimeters'] if abs(g['a_m']-a)<1e-8 and g.get('eligible',True)]
    if not eligible:
        row.update(status='POR VERIFICAR' if row['status']!='NÃO OK' else 'NÃO OK',note='Sem perímetro exterior resistente efetivo.');return
    g=max(eligible,key=lambda v:v['vEd_MPa'])
    val=max(g['vEd_MPa'],row['reference_effect_MPa'] or 0.)
    limit=row['resistance_MPa'];pending=detail.get('beta_applicability_pending') or detail['edge'] or detail['interference'] or detail['reverse'] or any(v.get('mechanism_pending') for v in eligible)
    row.update(effect_MPa=val,ratio=val/limit,actual_effect_MPa=g['vEd_MPa'],actual_u_m=g['u_m'],actual_Vred_kN=g['Vred_kN'],actual_Mx_red_kNm=g['Mx_red_kNm'],actual_My_red_kNm=g['My_red_kNm'],actual_Rsoil_kN=g['Rsoil_kN'],actual_contour_kind=g['contour_kind'],status=('NÃO OK' if row['status']=='NÃO OK' or val>limit*(1+1e-4) else 'POR VERIFICAR' if pending else 'OK COMPARAÇÃO'),note='Envolvente da referência u1 e das ações efetivamente integradas; sem crédito favorável adicional. Bordos, interferências, inversão e mecanismos irregulares exigem avaliação própria.')
