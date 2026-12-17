"""One common preliminary punching reinforcement layout for all ELU variants.
The EC2 6.52 resistance expression is used at u1, with no enhanced footing
concrete contribution credited to the reinforcement sizing. Shorter
perimeters must independently meet the concrete-only check or receive a
specific reinforced-footing justification; no artificial approval.
"""
from math import ceil, pi, sqrt, hypot
from .punching_mesh import physical_base
from .calculation_progress import checkpoint


def propose(p, support, results, mat, cover_mm, face_shape):
    if not results:return {'status':'POR VERIFICAR','reason':'Sem combinações ELU elegíveis.'}
    d=results[0]['d_mm'];dm=d/1000.;face=face_shape(*support);base=physical_base(p)
    if any(abs(v['d_mm']-d)>1e-8 for v in results):raise ValueError('Alturas úteis divergentes entre combinações.')
    if any(v.get('unqualified_contour') is not None for v in results):return {'status':'POR VERIFICAR','reason':'Contornos residuais fora do mecanismo qualificado; não adotar armadura antes da revisão de corte/região D.'}
    failed=[g for v in results for g in v['perimeters'] if g['a_m']>0 and g.get('eligible',True) and g['ratio']>1+1e-9]
    if any(v['face'].get('mechanism_pending') or v['face'].get('ratio') is None for v in results):return {'status':'POR VERIFICAR','reason':'Face resistente não demonstrada.'}
    if any(v['face']['ratio']>1+1e-9 for v in results):return {'status':'SEM SOLUÇÃO POR ARMADURA TRANSVERSAL','reason':'Limite na face excedido; aumentar Asw não resolve esmagamento.'}
    if not failed:return {'status':'SEM NECESSIDADE INDICADA','reason':'Todos os perímetros amostrados dentro da resistência do betão para os casos avaliados.'}
    if any(g['ratio']>1.5+1e-9 for g in failed):return {'status':'LIMITE DE REFORÇO EXCEDIDO (TRIAGEM)','reason':'Excede 1,5 vRd,c num perímetro amostrado; não aumentar Asw para mascarar a insuficiência.'}
    u1s=[g for v in results for g in v['perimeters'] if abs(g['a_m']-2*dm)<1e-8 and g.get('contour_kind','equidistante')=='equidistante']
    if len(u1s)!=len(results):return {'status':'POR VERIFICAR','reason':'u1 indisponível numa combinação; sem dimensionamento automático.'}
    vbase=min(g['vRd_MPa'] for g in u1s);u1=max(g['u_m'] for g in u1s);fy=min(mat.fyk/mat.gamma_s,250+.25*d)
    # 6.52 with u1; the required Asw/sr is expressed in mm2/mm.
    req=max(0.,max((g['vEd_MPa']-.75*vbase)*g['u_m']*1000/(1.5*fy) for g in u1s))
    out=dict(Asw_sr_required_mm2_per_mm=req,fywd_ef_MPa=fy,kmax=1.5,u1_m=u1,vRd_c_u1_MPa=vbase)
    if any(g['vEd_MPa']>1.5*vbase+1e-9 for g in u1s):return dict(out,status='LIMITE 6.52 EXCEDIDO',reason='Excede kmax vRd,c em u1.')
    if any(v['interference'] or v['reverse'] for v in results):return dict(out,status='POR VERIFICAR',reason='Interferência ou inversão: apenas necessidade de referência, sem fiadas automáticas.')
    # For exact flush rectangular edge/corner a regular open ring is possible.
    # Do not extrapolate to positive gaps, polygons or multiple free edges.
    x,y,b,l,shape=support
    gaps=[x-b/2+p.B/2,p.B/2-x-b/2,y-l/2+p.L/2,p.L/2-y-l/2]
    flush=[i for i,g in enumerate(gaps) if abs(g)<1e-8]
    open_ring=any(v['edge'] for v in results) or any(g['clipped'] for g in u1s)
    if open_ring and (p.footprint_local is not None or shape!='rectangular' or len(flush) not in (1,2) or (len(flush)==2 and flush[0]//2==flush[1]//2)):
        return dict(out,status='POR VERIFICAR',reason='Bordo afastado ou geometria não regular: necessidade de referência, sem fiadas automáticas.')
    # 6.54, no further credit for favourable pressure beyond u1.
    uout=max(g['vEd_MPa']*g['u_m']/vbase for g in u1s)
    if open_ring:
        uface=(l+2*b if flush[0] in (0,1) else b+2*l) if len(flush)==1 else b+l
        slope=pi if len(flush)==1 else pi/2
        aout=max(2*dm,(uout-uface)/slope)
        if any(g<aout-1e-8 for i,g in enumerate(gaps) if i not in flush):return dict(out,status='POR VERIFICAR',reason='Contorno exterior aberto atravessa outro bordo livre.')
    else:
        aout=max(2*dm,(uout-face.length)/(2*pi))
        if not base.covers(face.buffer(aout,quad_segs=32)):return dict(out,status='POR VERIFICAR',reason='Contorno exterior necessário não cabe na base física.')
    out.update(uout_required_m=uout,aout_m=aout,layout='aberto regular' if open_ring else 'fechado')
    candidates=[]
    for dia in (10,12,16):
        A=pi*dia**2/4;clear=max(20.,dia,mat.max_aggregate_mm+5.)
        for sr in (100,125,150,175,200):
            checkpoint()
            if sr>.75*d or sr-dia<clear:continue
            first=.5*dm;last=max(first+sr/1000,aout-1.5*dm);n=max(2,ceil((last-first)/(sr/1000)-1e-10)+1)
            if n>30:continue
            rings=[];allpoints=[];valid=True
            for i in range(n):
                checkpoint()
                a=first+i*sr/1000;ring=face.buffer(a,quad_segs=64).boundary
                safe=base.buffer(-(cover_mm+dia/2)/1000)
                if open_ring:
                    import shapely
                    ring=ring.intersection(safe)
                    if ring.geom_type=='MultiLineString':ring=shapely.line_merge(ring)
                    if ring.geom_type!='LineString' or ring.is_empty or ring.is_ring:valid=False;break
                elif not safe.covers(ring):valid=False;break
                # 9.4.3 and 9.11, vertical legs, actual local st and sr.
                maxst=min((1.5 if a<=2*dm+1e-8 else 2.)*d,1.5*A*mat.fyk/(.08*sqrt(mat.fck)*sr),200.)
                nb=max(4,ceil(ring.length*1000/maxst),ceil(req*sr/A))
                nb+=nb%2
                if nb>500:valid=False;break
                st=ring.length*1000/nb
                if st-dia<clear:valid=False;break
                pts=[tuple(ring.interpolate((j+(.5 if open_ring else 0.))*ring.length/nb).coords[0]) for j in range(nb)]
                if any(hypot(x-u,y-v)*1000<dia+clear-1e-6 for j,(x,y) in enumerate(pts) for u,v in pts[:j]+allpoints):valid=False;break
                allpoints+=pts;rings.append(dict(a_m=a,legs=nb,Asw_mm2=nb*A,st_mm=st,coordinates_local_m=pts,min_local_ratio=.08*sqrt(mat.fck)*sr*st/(1.5*A*mat.fyk)))
            if valid:
                asw=min(r['Asw_mm2'] for r in rings);vrd=min(1.5*vbase,.75*vbase+1.5*asw*fy/(sr*u1*1000))
                if any(g['vEd_MPa']>vrd+1e-9 for g in u1s):continue
                candidates.append((sum(r['legs'] for r in rings)*A,dia,sr,rings,vrd))
    if not candidates:return dict(out,status='POR VERIFICAR',reason='Nenhuma fiada fechada satisfaz área, afastamentos, recobrimento e extensão do catálogo.')
    from .punching_closure import anchorage_geometry,verify_layout
    def rank(candidate):
        weight,dia,sr,rings,_=candidate
        adverse=0
        for ring in rings:
            pts=ring['coordinates_local_m']
            for k in range(0,len(pts)-1,2):
                x,y=pts[k];u,v=pts[k+1]
                adverse+=anchorage_geometry(p.h*1000,cover_mm,dia,1000*hypot(x-u,y-v),mat)['status']=='GEOMETRIA INSUFICIENTE'
        return adverse,weight,dia,-sr
    _,dia,sr,rings,vrd=min(candidates,key=rank)
    proposal=dict(out,status='CANDIDATO — PORMENORIZAÇÃO POR VERIFICAR',diameter_mm=dia,sr_mm=sr,rings=rings,vRd_cs_u1_MPa=vrd,bars=f'{len(rings)} fiadas Ø{dia}, sr={sr} mm',
        number_of_rings=len(rings),reason='Proposta comum 6.52 em u1; verificar secções interiores reforçadas, contorno exterior, amarração, compatibilidade com armaduras longitudinais e regiões D.'+(' Armadura especial de bordo e fecho dos estribos por pormenorizar (9.3.1.4).' if open_ring else ''))

    proposal.update(verify_layout(p,support,results,proposal,cover_mm,face_shape,mat))
    if proposal['anchorage_geometry_adverse']:
        proposal['status']='CANDIDATO — GEOMETRIA DE AMARRAÇÃO INSUFICIENTE'
    proposal["reason"]+=" Auditoria dos perímetros e amarração geométrica por pares."
    return proposal
