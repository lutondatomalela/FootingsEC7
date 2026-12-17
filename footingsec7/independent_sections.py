"""Physical exterior cuts for a single rectangular pad with one point support.

The contact field is reconstructed on conservative nodal tributary cells, as
in network_punching. No Gauss peak is reduced, and no beam/continuity force
is omitted: this recovery is explicitly limited to mechanically independent
pads. The resulting signed integrated actions are NOT local plate stress
maxima. All EC2 checks remain comparisons, not approval of a D-region.
"""
from collections import defaultdict
from math import isfinite, pi, floor
import numpy as np
import shapely
from .network_punching import tributaries, _local, _moment
from .foundation import concrete_properties, shear_resistance_vrdc
from .calc import _anchorage_lbd_for_stress
from .data import Geometry
from .calculation_progress import checkpoint

REF='NP EN 1992-1-1:2010 §§6.1, 6.2.2, 6.5, 8.4, 9.8.2.2'


def _pressure_field(pad, case, sources, geo):
    if pad.footprint_local is not None or len(case.pads)!=1 or case.beam_actions:
        raise ValueError('Apenas uma base retangular independente, sem vigas ou continuidade.')
    if abs(pad.B-geo.B)+abs(pad.L-geo.L)+abs(pad.h-geo.h)>1e-8:
        raise ValueError('Geometria de placa diferente da geometria registada.')
    if any(s.pad!=pad.name or s.case!=case.case or s.kind!=case.kind for s in sources):
        raise ValueError('Ações espaciais não correspondem à fundação/combinação.')
    point=[s for s in sources if s.shape=='point']; area=[s for s in sources if s.shape=='area']
    if len(point)!=1 or len(area)!=1 or len(sources)!=2 or not point[0].source.startswith('REACAO_NODAL:') or area[0].source!='PESO_SAPATA_ATERRO_MENOS_IMPULSAO':
        raise ValueError('Exige reação de um único pilar e carga uniforme identificada; não omitir outras ações.')
    s=point[0]; a=area[0]
    if any(abs(v)>1e-9 for v in (a.Mx_kNm,a.My_kNm,a.Hx_kN,a.Hy_kN,a.Mz_kNm)):
        raise ValueError('Carga distribuída não exclusivamente vertical.')
    px,py=_local(pad,s.x1,s.y1)
    if abs(px-geo.column_offset_x)+abs(py-geo.column_offset_y)>1e-7:
        raise ValueError('Posição física da ação diferente do eixo do pilar.')
    rows=[r for r in case.contact_points if r['pad']==pad.name]
    if not rows or len(rows)!=len(case.contact_points):raise ValueError('Contacto não corresponde a uma única base.')
    try:xy,cells,q,R=tributaries(pad,rows)
    except ValueError:
        mesh=case.horizontal_audit.get('punching_mesh',{}).get(pad.name)
        if mesh is None:raise
        xy,cells,q,R=tributaries(pad,rows,mesh)
    A=pad.B*pad.L; net=q-a.N_kN/A
    if not np.isfinite(net).all():raise ValueError('Pressão líquida não finita.')
    scale=max(1.,abs(s.N_kN)+abs(a.N_kN),float(sum(R)))
    error=float(sum(R)-s.N_kN-a.N_kN)
    if abs(error)>max(1e-5,1e-7*scale):raise ValueError('Equilíbrio vertical das fontes e reações não satisfeito.')
    # Discrete nodal moments are authoritative. Reconstructed first moments
    # may differ on coarse meshes. Keep both; never silently impose correction.
    mx,my=_moment(pad,s.Mx_kNm,s.My_kNm)
    target=np.array([s.N_kN*px+my,s.N_kN*py+mx])
    discrete=R@xy
    if np.max(abs(discrete-target))>max(1e-5,1e-7*scale*max(pad.B,pad.L)):
        raise ValueError('Equilíbrio dos momentos nodais verticais não satisfeito.')
    cent=shapely.centroid(cells)
    continuous=R@np.c_[shapely.get_x(cent),shapely.get_y(cent)]
    return cells,net,dict(vertical_residual_kN=error,discrete_moment_residual_kNm=(discrete-target).tolist(),
        reconstruction_moment_error_kNm=(continuous-discrete).tolist(),column_N_kN=s.N_kN)


def _outboard(cells,net,geo,axis,side,station):
    """Integrate signed pressure and its first moment about a physical cut."""
    xmin,xmax=-geo.B/2,geo.B/2; ymin,ymax=-geo.L/2,geo.L/2
    if axis=='x':
        if side<0:xmax=station
        else:xmin=station
    else:
        if side<0:ymax=station
        else:ymin=station
    if xmax-xmin<=1e-10 or ymax-ymin<=1e-10:return dict(area_m2=0.,V_kN=0.,M_kNm=0.,first_kNm=0.)
    region=shapely.box(xmin,ymin,xmax,ymax)
    inter=shapely.intersection(cells,region); ar=shapely.area(inter)
    if abs(float(sum(ar))-region.area)>max(1e-8,region.area*1e-7):raise ValueError('Corte sem cobertura integral do contacto.')
    mask=ar>0; cents=shapely.centroid(inter[mask]); coords=shapely.get_x(cents) if axis=='x' else shapely.get_y(cents)
    v=float(net@ar); first=float((net[mask]*ar[mask])@coords)
    return dict(area_m2=region.area,V_kN=v,M_kNm=side*(first-station*v),first_kNm=first,net_pressure_nonnegative=bool(np.all(net[mask]>=-1e-8)))


def _bar_count(width, cover, phi, spacing):
    span=1000*(width-2*cover)-phi
    if span<0 or spacing<=0:raise ValueError('Armadura não cabe na largura da sapata.')
    return floor(span/spacing+1e-9)+1


def _anchor_actions(cells,net,geo,axis,side):
    """Independent of d/bar choice: return signed R, R*ze and available length."""
    i=('x','y').index(axis)
    center=(geo.column_offset_x,geo.column_offset_y)[i]
    dim=(geo.bx,geo.bx if geo.column_shape=='circular' else geo.ly)[i]
    edge=side*(geo.B,geo.L)[i]/2
    face=center+side*dim/2;projection=side*(edge-face)
    if projection<geo.h/2-1e-9:return []
    rows=[]
    for xdist in np.linspace(geo.h/2,projection,25):
        xdist=float(xdist);v=_outboard(cells,net,geo,axis,side,edge-side*xdist)
        zforce=side*(v['first_kNm']-center*v['V_kN'])-.15*dim*v['V_kN']
        rows.append(dict(x_m=xdist,force_times_d_kNm=max(0.,zforce)/.9 if v['V_kN']>0 else 0.,
            available_mm=max(0.,1000*(xdist-geo.c_nom)),R_signed_kN=v['V_kN'],
            M_bottom_signed_kNm=v['M_kNm'],reverse=bool(v['M_kNm']<-1e-8 or v['V_kN']<-1e-8)))
    return rows


def anchor_profile(result,config,entries,pads,spatial_sources):
    """Generate catalogue constraints from all accepted ELU cases, no steel assumed.

    This cannot qualify D-regions or rejected/missing cases. If even one
    accepted ELU field cannot be reconstructed, no partial profile is used.
    """
    if not config.get('independent_mef') or len(pads)!=1 or config.get('beams') or config.get('continuity_pairs') or config.get('merged_plate_groups'):return {}
    pad=pads[0];entry=next(e for e in entries if e['name']==pad.name)
    if entry['kind']!='isolated':return {}
    geo=Geometry(**entry['geometry']);grouped=defaultdict(list)
    for s in spatial_sources:grouped[s.case].append(s)
    rows={'x':[],'y':[]};pending=0
    try:
        for c in result.cases:
            if c.status!='VERIFICAR' or c.kind!='ELU':continue
            checkpoint();cells,net,balance=_pressure_field(pad,c,grouped[c.case],geo)
            if balance['column_N_kN']<=0:pending+=4;continue
            for axis in ('x','y'):
                for side in (-1,1):
                    profile=_anchor_actions(cells,net,geo,axis,side)
                    if not profile:pending+=1
                    rows[axis].extend((v['force_times_d_kNm'],v['available_mm']) for v in profile)
        return {pad.name:dict(rows=rows,pending_sides=pending)} if any(rows.values()) else {}
    except (ValueError,TypeError,KeyError,ArithmeticError,shapely.errors.GEOSException):return {}


def recover(pad,case,sources,geo,materials,steel,*,all_anchor_checks=None):
    """Four column faces, four d-cuts, and bottom straight-bond checks.

    Positive M = upward net pressure tending to tension bottom steel; signed
    reversal retained. For a face adjacent to a free edge, no external
    cantilever exists; no extrapolated section. A short projection is marked
    D-region, not a successful shear check. Steel is a candidate, not adopted.
    """
    if case.status!='VERIFICAR':raise ValueError('Resposta MEF não aceite.')
    cells,net,balance=_pressure_field(pad,case,sources,geo)
    if geo.column_shape not in ('rectangular','circular'):raise ValueError('Secção de pilar não suportada.')
    dims=(geo.bx,geo.bx if geo.column_shape=='circular' else geo.ly)
    if min(dims)<=0:raise ValueError('Dimensões de pilar inválidas.')
    rows=[];anchors=[];upper_anchors=[]
    for i,axis in enumerate(('x','y')):
        checkpoint()
        d0=steel[axis];d=float(d0['d_mm'])/1000;phi=float(d0['bar_diameter_mm']);spacing=float(d0['bar_spacing_mm'])
        if not all(isfinite(x) and x>0 for x in (d,phi,spacing)) or d>=geo.h:raise ValueError('Altura útil ou armadura candidata inválida.')
        center=(geo.column_offset_x,geo.column_offset_y)[i];width=(geo.L,geo.B)[i];half=(geo.B,geo.L)[i]/2
        n=_bar_count(width,geo.c_nom,phi,spacing);As=min(n*pi*phi**2/4,float(d0['As_provided'])*width)
        if As<=0:raise ValueError('Área de aço inválida.')
        top=steel.get(axis+'_sup',d0)
        dt=float(top['d_mm'])/1000;pt=float(top['bar_diameter_mm']);st=float(top['bar_spacing_mm'])
        nt=_bar_count(width,geo.c_nom,pt,st);Ast=min(nt*pi*pt**2/4,float(top['As_provided'])*width)
        if Ast<=0 or not 0<dt<geo.h:raise ValueError('Armadura superior inválida.')
        # Do not claim anchorage for rho_l in VRd,c: comparison is explicitly
        # conditional on the longitudinal reinforcement being effectively anchored.
        vrdc=shear_resistance_vrdc(As/width,d*1000,materials)[0]*width
        for side in (-1,1):
            edge=side*half;face=center+side*dims[i]/2;projection=side*(edge-face)
            if projection < -1e-8:raise ValueError('Pilar fora da sapata.')
            for label,away in [('face',0.),('a_d',d)]:
                station=face+side*away
                r=dict(element=pad.name,id=f'{axis}{side:+d}/{label}',axis=axis,side=side,location=label,station_m=station,d_mm=d*1000,width_m=width,projection_m=max(0.,projection),As_credited_mm2=As,reference=REF)
                if projection<=away+1e-9:
                    r.update(status='SEM CONSOLA EXTERIOR' if label=='face' else 'REGIÃO D — SEM CORTE EXTERIOR A d',reason='Secção coincide com bordo ou está fora da base; não implica resistência demonstrada.')
                else:
                    r.update(_outboard(cells,net,geo,axis,side,station))
                    r.update(status='COMPARAÇÃO — SECÇÃO INTEGRAL',M_kNm_m=r['M_kNm']/width,V_kN_m=r['V_kN']/width,
                             tension_face='inferior' if r['M_kNm']>1e-8 else 'superior' if r['M_kNm']<-1e-8 else 'sem resultante de flexão',
                             region='D — face de aplicação' if label=='face' else 'Secção a d; região D e armadura ancorada por confirmar')
                    if case.kind=='ELU' and label=='a_d':
                        # Reversal: the cut is at bottom d; if upper depth differs,
                        # keep the raw force but do not claim a critical-section check.
                        if r['M_kNm']< -1e-8 and axis+'_sup' in steel:
                            r.update(status='POR VERIFICAR — corte à altura útil inferior, face superior tracionada',As_credited_mm2=0.,reference=REF)
                            if abs(dt-d)<1e-9:
                                vr=shear_resistance_vrdc(Ast/width,dt*1000,materials)[0]*width
                                r.update(VRd_c_kN=vr,shear_ratio=abs(r['V_kN'])/vr,As_credited_mm2=Ast)
                        else:r.update(VRd_c_kN=vrdc,shear_ratio=abs(r['V_kN'])/vrdc)
                    if case.kind=='ELU' and label=='face' and projection<=geo.h+1e-8:
                        from .console_stm import screen_console
                        r['console_stm']=screen_console(V_kN=r['V_kN'],M_kNm=r['M_kNm'],projection_m=projection,d_mm=d*1000,As_mm2=As,materials=materials,nonnegative_pressure=r['net_pressure_nonnegative'],width_m=width,h_m=geo.h)
                rows.append(r)
            if case.kind!='ELU':continue
            # Same symmetric candidate in both faces; upper bond is evaluated
            # separately and never inferred from bottom anchorage.
            from .upper_anchorage import check_upper_samples
            upper_samples=[]
            if projection>1e-8:
                for xdist in np.linspace(0.,projection,25):
                    v=_outboard(cells,net,geo,axis,side,edge-side*float(xdist))
                    upper_samples.append(dict(x_m=float(xdist),available_mm=max(0.,1000*(xdist-geo.c_nom)),M_bottom_signed_kNm=v['M_kNm']))
            upper_anchors.append(dict(element=pad.name,axis=axis,side=side,face='superior',**check_upper_samples(upper_samples,phi_mm=pt,d_mm=dt*1000,As_mm2=Ast,materials=materials)))
            # EC2 9.8.2.2: straight bars from the free end, h/2 minimum.
            # If this station is within support, the original one-dimensional
            # console is not a valid external volume: leave it explicit.
            if projection<geo.h/2-1e-9 or balance['column_N_kN']<=0:
                anchors.append(dict(element=pad.name,axis=axis,side=side,status='REGIÃO D — POR VERIFICAR',reason='x=h/2 dentro do apoio ou apoio sem compressão; não atribuir aprovação de amarração.'));continue
            # Sample only exterior stations, including the endpoints. This is
            # a numerical scan, not proof of the continuous governing section.
            checks=[]
            for v in _anchor_actions(cells,net,geo,axis,side):
                Fs=v['force_times_d_kNm']/d
                sigma=Fs*1000/As;lbd,fbd=_anchorage_lbd_for_stress(phi,sigma,materials)
                if Fs<=1e-9:lbd=0.
                available=v['available_mm'];ratio=lbd/max(available,1e-12)
                checks.append(dict(x_m=v['x_m'],Fs_kN=Fs,R_signed_kN=v['R_signed_kN'],sigma_sd_MPa=sigma,steel_ratio=sigma/concrete_properties(materials)['fyd'],lbd_mm=lbd,available_mm=available,ratio=ratio,fbd_MPa=fbd,reverse=v['reverse']))
            if all_anchor_checks is not None:all_anchor_checks[axis,side].extend(checks)
            governing=max(checks,key=lambda r:max(r['ratio'],r['steel_ratio']))
            alternative={}
            if max(governing['ratio'],governing['steel_ratio'])>1:
                from .anchorage_bend import screen_bend_90
                alt=screen_bend_90(geo,materials,phi=phi,spacing=spacing,d_mm=d*1000,other_phi=float(steel['y' if axis=='x' else 'x']['bar_diameter_mm']),checks=checks)
                alternative={'bend90':alt}
            anchors.append(dict(element=pad.name,axis=axis,side=side,bar_count=n,As_credited_mm2=As,**governing,**alternative,
                status='CANDIDATO DESFAVORÁVEL' if max(governing['ratio'],governing['steel_ratio'])>1 else 'POR VERIFICAR',
                reversal_detected=any(v['reverse'] for v in checks),sample_count=len(checks),
                reason='9.8.2.2 e 8.4: varão inferior reto, boa aderência, sem fatores favoráveis; conferir disposição real, face superior e regiões D.',reference=REF))
    return dict(sections=rows,anchorage=anchors,upper_anchorage=upper_anchors,balance=balance,scope='Consolas exteriores completas, integração da pressão líquida MEF reconstruída; não substitui interação de casca, distribuição transversal ou qualificação EC2.')


def attach_independent_sections(result,config,entries,project,pads,spatial_sources,*,expected_elu=None):
    if not config.get('independent_mef') or len(pads)!=1 or config.get('beams') or config.get('continuity_pairs') or config.get('merged_plate_groups'):return
    pad=pads[0];entry=next(e for e in entries if e['name']==pad.name)
    if entry['kind']!='isolated':return  # recovered by physical_plate_cuts instead
    grouped=defaultdict(list)
    for s in spatial_sources:grouped[s.case].append(s)
    steel={r['section'][0]:r for r in result.design_screen if r.get('element')==pad.name and r.get('section','').startswith(('x —','y —')) and r.get('As_provided')}
    individual=result.mesh_audit.get('individual_design')
    if individual:
        from .network_individual_design import plate_candidates
        faces=plate_candidates(result);steel={k:faces[pad.name,k+'_inf'] for k in ('x','y') if (pad.name,k+'_inf') in faces}
        steel.update({k+'_sup':faces[pad.name,k+'_sup'] for k in ('x','y') if (pad.name,k+'_sup') in faces})
    all_checks=defaultdict(list);successful_elu=0
    for c in result.cases:
        checkpoint()
        if c.status!='VERIFICAR':continue
        try:
            if set(steel)!=set(('x','y','x_sup','y_sup') if individual else ('x','y')):raise ValueError('Sem duas direções de armadura candidata (ELU necessário).')
            local_checks=defaultdict(list)
            c.horizontal_audit['independent_sections']=recover(pad,c,grouped[c.case],Geometry(**entry['geometry']),project.materials,steel,all_anchor_checks=local_checks)
            for k,values in local_checks.items():all_checks[k].extend(values)
            if c.kind=='ELU':
                successful_elu+=1
                from .network_geo_checks import _comparison,_pending
                audit=c.horizontal_audit['independent_sections'];out=c.horizontal_audit.setdefault('ec2_candidate_checks',[])
                for v in audit['sections']:
                    if v['location']!='a_d':continue
                    title='Corte físico a d — '+v['id']
                    if 'shear_ratio' not in v:out.append(_pending(pad.name,title,REF,v['status']));continue
                    row=_comparison(pad.name,title,abs(v['V_kN']),v['VRd_c_kN'],'kN',REF,'Resultante integral da consola; resistência condicionada à armadura efetivamente ancorada; regiões D e distribuição transversal por confirmar.')
                    if row['status']=='NÃO OK':row['status']='CANDIDATO DESFAVORÁVEL'
                    out.append(row)
                for v in audit['sections']:
                    stm=v.get('console_stm')
                    if not stm:continue
                    title='Região D / tirante plano — '+v['id']
                    if 'tie_utilization' not in stm:out.append(_pending(pad.name,title,stm['reference'],stm['reason']));continue
                    row=_comparison(pad.name,title,stm['tie_As_required_mm2'],stm['tie_As_candidate_mm2'],'mm²',stm['reference'],stm['reason'])
                    row['status']='CANDIDATO DESFAVORÁVEL' if stm['tie_utilization']>1+1e-9 else 'POR VERIFICAR';out.append(row)
                    for face in stm.get('compression',{}).get('faces',[]):
                        title2='Região D / compressão '+face['face']+' — '+v['id']
                        if face['status']=='CANDIDATO DESFAVORÁVEL' and face['minimum_geometric_ratio'] is not None and face['minimum_geometric_ratio']>1:
                            item=_comparison(pad.name,title2,face['required_area_m2'],face['geometric_upper_bound_m2'],'m²',stm['reference'],stm['compression']['reason']);item['status']='CANDIDATO DESFAVORÁVEL';out.append(item)
                        else:out.append(_pending(pad.name,title2,stm['reference'],stm['compression']['reason']))
                for v in audit.get('upper_anchorage',[]):
                    title='Amarração superior — '+v['axis']+f"{v['side']:+d}"
                    if v.get('ratio') is None:
                        row=_pending(pad.name,title,v['reference'],v['reason']);row['status']=v['status'];out.append(row);continue
                    row=_comparison(pad.name,title,max(v['ratio'],v['steel_ratio']),1.,'—',v['reference'],v['reason']);row['status']=v['status'];out.append(row)
                for v in audit['anchorage']:
                    title='Amarração inferior — '+v['axis']+f"{v['side']:+d}"
                    if 'ratio' not in v:out.append(_pending(pad.name,title,REF,v['reason']));continue
                    ratio=max(v['ratio'],v['steel_ratio'])
                    row=_comparison(pad.name,title,ratio,1.,'—',REF,v['reason'])
                    row['status']=v['status'];out.append(row)
        except (ValueError,TypeError,KeyError,ArithmeticError,shapely.errors.GEOSException) as exc:
            c.horizontal_audit['independent_sections']={'sections':[],'anchorage':[],'reason':str(exc),'scope':'POR VERIFICAR'}

    # One common detail per side across all successfully recovered samples,
    # not a different bending mandrel for each load combination.
    if entry['kind']!='isolated' or not all_checks:return
    from .anchorage_bend import screen_bend_90
    common=[];geo=Geometry(**entry['geometry'])
    for (axis,side),checks in all_checks.items():
        if max(max(r['ratio'],r['steel_ratio']) for r in checks)<=1:continue
        a=steel[axis];b=steel['y' if axis=='x' else 'x']
        detail=screen_bend_90(geo,project.materials,phi=a['bar_diameter_mm'],spacing=a['bar_spacing_mm'],d_mm=a['d_mm'],other_phi=b['bar_diameter_mm'],checks=checks)
        common.append(dict(element=pad.name,axis=axis,side=side,ELU_evaluated=successful_elu,ELU_expected=expected_elu,complete=expected_elu is not None and successful_elu==expected_elu and len(checks)==25*expected_elu,**detail))
    if common:
        result.mesh_audit['independent_bend_envelope']=common
        if individual:
            result.mesh_audit['candidate_cage']={'status':'POR VERIFICAR','reason':'Gaiola assimétrica de quatro faces: compatibilidade de dobras e arranques não demonstrada.'};return
        from .cage_geometry import audit_cage
        try:
            result.mesh_audit['candidate_cage']=audit_cage(geo,project.materials,steel,common)
            from .cage_search import search_cage
            result.mesh_audit['cage_search']=search_cage(geo,project.materials,steel,common,all_checks)
        except (ValueError,TypeError,KeyError,ArithmeticError) as exc:result.mesh_audit['candidate_cage']={'status':'POR VERIFICAR','reason':str(exc)}
