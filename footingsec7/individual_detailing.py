"""Explicit candidate bar trajectories and EC2 straight bond/lap screens.
No assumed starters, no automatic adoption. Coordinates in m, bar size mm.
Nominal straight paths are not fabrication drawings or proof of bond force at a critical section.
"""
from collections import defaultdict,Counter
from math import floor,ceil,sqrt,cos,radians,pi,isfinite
from itertools import combinations
import numpy as np
from shapely.geometry import LineString,Point
from shapely import affinity,wkt
from shapely.strtree import STRtree
from shapely.ops import unary_union
from .foundation import concrete_properties
from .individual_plate_design import FACES,member_polygon,partition_members
from .section_biaxial import candidate_bars
from .cage_geometry import _segment_distance
POLICY='DETAILING_REAL_STRAIGHT_PATHS_1'
SCOPE='EC2 8.2, 8.3, 8.4, 8.7, 9.8.2.2. Varões candidatos em trajetórias retas, aderência desfavorável e tensão fyd; sem arranques de pilares/paredes. Sem crédito de dobra, emenda, amarração ou adoção não demonstrada.'

def bond_lengths(phi,mat,*,stress=None,lap_percent=100):
    p=concrete_properties(mat);phi=float(phi);stress=p['fyd'] if stress is None else float(stress)
    if not all(isfinite(x) for x in (phi,stress,lap_percent)) or not 0<phi<132 or not 0<=stress<=p['fyd']+1e-8 or not 0<lap_percent<=100:raise ValueError('Dados de aderência inválidos.')
    # EC2 8.4.2, fctk,0.05 of C60/75 is upper limit for bond strength.
    fctd=min(p['fctd'],.7*2.12*np.log(1+68/10)/mat.gamma_c)
    eta2=min(1.,(132-phi)/100);fbd=2.25*.7*eta2*fctd;lb=phi*stress/(4*fbd);a6=max(1.,min(1.5,sqrt(lap_percent/25)))
    return dict(phi_mm=phi,stress_MPa=stress,fbd_MPa=fbd,lb_rqd_mm=lb,lbd_tension_mm=max(lb,.3*lb,10*phi,100),lbd_compression_mm=max(lb,.6*lb,10*phi,100),l0_mm=max(a6*lb,.3*a6*lb,15*phi,200),lap_percent=lap_percent,alpha6=a6,mandrel_min_mm=(4 if phi<=16 else 7)*phi,lap_transverse_check_required=phi>=20 and lap_percent>=25,design_eligible=False)

def _local(g,m,axis='x'):
    return affinity.rotate(affinity.translate(g,-m['x'],-m['y']),-m.get('angle_deg',0)-(90 if axis=='y' else 0),origin=(0,0))
def _global(g,m,axis='x'):
    return affinity.translate(affinity.rotate(g,m.get('angle_deg',0)+(90 if axis=='y' else 0),origin=(0,0)),m['x'],m['y'])
def _lines(g):
    if g.geom_type=='LineString' and g.length>1e-8:yield g
    elif hasattr(g,'geoms'):
        for p in g.geoms:yield from _lines(p)
def _bar(m,face,phi,z,line,mat,kind,idx):
    pts=[list(p)+[float(z)] for p in (line.coords[0],line.coords[-1])];l=line.length;bond=bond_lengths(phi,mat);lb=bond['lbd_tension_mm']/1000
    return dict(id=f"{m['name']}:{face}:{kind}:{idx}",element=m['name'],face=face,kind=kind,phi_mm=phi,xyz=pts,length_m=l,bond=bond,full_yield_interval_m=[lb,l-lb] if l>=2*lb-1e-9 else None,design_eligible=False)

def family(m,row,cover,mat):
    c=row.get('base_candidate');face=row['face'];axis=face[0];bars=[]
    out=dict(element=m['name'],face=face,physical=row.get('physical',m['name']),status='SEM CANDIDATO',bars=bars,design_eligible=False)
    if not c:return out
    phi=float(c['diameter_mm']);s=float(c['spacing_mm'])/1000;h=float(m['h']);d=float(c['d_mm'])/1000
    if not all(isfinite(x) for x in (phi,s,h,d,cover)) or min(phi,s,h,d)<=0 or cover<0:raise ValueError('Grelha de base inválida.')
    z=(h/2-d)*(1 if face.endswith('inf') else -1);margin=cover+phi/2000;g=_local(member_polygon(m),m,axis).buffer(-margin,join_style=2)
    if g.is_empty or h/2-abs(z)<margin-1e-9:return dict(out,status='RECOBRIMENTO/GEOMETRIA INSUFICIENTE')
    l,y0,r,y1=g.bounds;n=floor((y1-y0)/s+1e-9)+1;phase=(y0+y1-(n-1)*s)/2;ys=[phase+i*s for i in range(n)];min_clear=max(phi,mat.max_aggregate_mm+5,20)/1000
    if s-phi/1000<min_clear-1e-9 and n>1:return dict(out,status='DISTÂNCIA LIVRE INSUFICIENTE')
    fragments=0
    for y in ys:
        pieces=list(_lines(g.intersection(LineString([(l-1,y),(r+1,y)]))));fragments+=max(0,len(pieces)-1)
        for line in pieces:bars.append(_bar(m,face,phi,z,_global(line,m,axis),mat,'base',len(bars)+1))
    # Count does not prove a continuous As/m at local cutouts. No bar is bridged across holes.
    return dict(out,status='TRAJETÓRIAS CANDIDATAS' if bars else 'SEM TRAJETÓRIA',bars=bars,phi_mm=phi,spacing_m=s,phase_m=phase,z_m=z,cover_m=cover,axis=axis,lines=len(ys),fragments=fragments,full_yield_span_bars=sum(b['full_yield_interval_m'] is not None for b in bars),candidate_cage_compatible=bool(row.get('candidate_cage_compatible')),gross_steel_area_mm2=len(bars)*pi*phi**2/4)

def reinforcement(m,row,base,zone,exclusive,mat,index):
    out=dict(element=m['name'],face=row['face'],zone=index,geometry_area_m2=zone.get('area_m2'),bars=[],status='SEM FAMÍLIA ADICIONAL',design_eligible=False)
    a=zone.get('additional_family');c=row.get('base_candidate')
    if not a or not c or not base['bars']:return out
    if not isinstance(a,dict):return dict(out,status='FAMÍLIA ADICIONAL NÃO ESTRUTURADA')
    phi=float(a.get('diameter_mm',0));s=float(a.get('spacing_mm',0))/1000
    if phi!=base['phi_mm'] or abs(s-base['spacing_m'])>1e-9:return dict(out,status='FASE DE INTERCALAMENTO NÃO DEMONSTRADA')
    min_clear=max(phi,mat.max_aggregate_mm+5,20)/1000
    if s/2-phi/1000<min_clear-1e-9:return dict(out,status='INTERCALAMENTO SEM DISTÂNCIA LIVRE')
    axis=base['axis'];g=_local(exclusive,m,axis).buffer(-(base['cover_m']+phi/2000),join_style=2);target=_local(wkt.loads(zone['geometry_wkt_global']),m,axis)
    if g.is_empty or target.is_empty:return dict(out,status='DOMÍNIO EXCLUSIVO INSUFICIENTE')
    # conservative rectangular projection of the demand; no bridging over common area or void
    a0,y0,a1,y1=target.bounds;lb=bond_lengths(phi,mat)['lbd_tension_mm']/1000;phase=base['phase_m']+s/2
    ys=[phase+i*s for i in range(ceil((y0-s/2-phase)/s-1e-9),floor((y1+s/2-phase)/s+1e-9)+1)];out['required_lines']=len(ys);out['lbd_m']=lb
    if not ys:return dict(out,status='SEM LINHA DE REFORÇO')
    for y in ys:
        line=LineString([(a0-lb,y),(a1+lb,y)])
        if not g.buffer(1e-9).covers(line):return dict(out,status='EXTENSÃO RETA NÃO CABE',bars=[])
        out['bars'].append(_bar(m,row['face'],phi,base['z_m'],_global(line,m,axis),mat,f'ref{index}',len(out['bars'])+1))
    return dict(out,status='EXTENSÃO RETA GEOMETRICAMENTE POSSÍVEL',resistance_demonstrated=False)

def clash_audit(bars,mat):
    if not bars:return dict(pairs_checked=0,clashes=[],minimum_clear_mm=None)
    lines=[LineString([p[:2] for p in b['xyz']]) for b in bars];tree=STRtree(lines);a=np.asarray([b['xyz'] for b in bars]);r=np.asarray([b['phi_mm'] for b in bars])/2000;max_d=max(max(r)*2,mat.max_aggregate_mm/1000+.005,.020);pairs=0;bad=[];min_gap=None
    for i,line in enumerate(lines):
        for j in tree.query(line.buffer(2*max(r)+max_d)):
            j=int(j)
            if j<=i:continue
            u=a[i,1]-a[i,0];v=a[j,1]-a[j,0];parallel=abs(u@v)/np.linalg.norm(u)/np.linalg.norm(v)>=cos(radians(5));required=max(2*r[i],2*r[j],mat.max_aggregate_mm/1000+.005,.020) if parallel else 0.
            if abs(a[i,0,2]-a[j,0,2])>r[i]+r[j]+required+1e-9:continue
            pairs+=1;dist=_segment_distance(*a[i],*a[j]);gap=dist-r[i]-r[j];min_gap=gap if min_gap is None else min(min_gap,gap)
            if gap<required-1e-8:bad.append(dict(a=bars[i]['id'],b=bars[j]['id'],gap_mm=gap*1000,required_mm=required*1000,same_member=bars[i]['element']==bars[j]['element'],parallel=bool(parallel)))
    return dict(pairs_checked=pairs,clashes=bad,minimum_clear_mm=None if min_gap is None else min_gap*1000)

def lap_geometry(a,b,mat,*,lap_percent=100,transverse_demonstrated=False,stagger_demonstrated=False,multilayer=False):
    """Necessary geometry and explicit detailing evidence, not an adopted lap."""
    pa,pb=np.asarray(a['xyz'],float),np.asarray(b['xyz'],float);u=pa[1]-pa[0];v=pb[1]-pb[0];u/=np.linalg.norm(u);v/=np.linalg.norm(v);phi=max(a['phi_mm'],b['phi_mm']);bond=bond_lengths(phi,mat,lap_percent=lap_percent)
    if abs(u@v)<1-1e-9:return dict(status='EIXOS NÃO PARALELOS',geometric=False,design_eligible=False)
    x=(pb-pa[0])@u;la=np.linalg.norm(pa[1]-pa[0]);overlap=max(0.,min(la,max(x))-max(0.,min(x)));gap=np.linalg.norm(pb[0]-pa[0]-x[0]*u)*1000-(a['phi_mm']+b['phi_mm'])/2
    fits=gap>=-1e-6 and gap<=min(4*min(a['phi_mm'],b['phi_mm']),50)+1e-6 and overlap*1000>=bond['l0_mm']-1e-6
    conditions=bool(fits and stagger_demonstrated and (not bond['lap_transverse_check_required'] or transverse_demonstrated) and (not multilayer or lap_percent<=50))
    return dict(status='GEOMETRIA E CONDICIONANTES DECLARADAS' if conditions else 'EMENDA NÃO DEMONSTRADA',geometric=bool(fits),overlap_mm=overlap*1000,clear_mm=gap,l0_mm=bond['l0_mm'],transverse_required=bond['lap_transverse_check_required'],conditions=conditions,design_eligible=False)

def beam_detail(b,row,members,polys,project,cover):
    out=dict(element=b['name'],bars=[],ends=[],status='SEM GAIOLA CANDIDATA',design_eligible=False)
    try:bs=candidate_bars(b,row,cover,project.materials)
    except (ValueError,TypeError,KeyError) as exc:return dict(out,reason=str(exc),ends=[dict(end=k,status='SEM GAIOLA CANDIDATA') for k in ('start','end')])
    def point(key):
        n=project.node_coordinates.get(str(b.get(key+'_node')));m=members[b[key]];return np.array([n['x'],n['y']] if n else [m['x'],m['y']],float)
    p,q=point('start'),point('end');L=np.linalg.norm(q-p)
    if L<=1e-8:return dict(out,status='EIXO INVÁLIDO',ends=[dict(end=k,status='EIXO INVÁLIDO') for k in ('start','end')])
    u=(q-p)/L;t=np.array([-u[1],u[0]]);phi=row['beam_bar_diameter_mm'];lb=bond_lengths(phi,project.materials);required=lb['lbd_tension_mm']/1000
    for i,(y,z,A) in enumerate(bs):
        pp=p+t*y/1000;qq=q+t*y/1000;out['bars'].append(dict(id=f"{b['name']}:{i+1}",xyz=[[*pp.tolist(),z/1000],[*qq.tolist(),z/1000]],phi_mm=phi,area_mm2=A,length_m=float(L),bond=lb,design_eligible=False))
    for key,origin,into in [('start',p,-u),('end',q,u)]:
        m=members[b[key]];g=polys[b[key]].buffer(-(cover+phi/2000),join_style=2);lengths=[]
        for y,z,A in bs:
            a=origin+t*y/1000;length=0.
            if not g.is_empty and g.buffer(1e-9).covers(Point(a)):
                span=max(g.bounds[2]-g.bounds[0],g.bounds[3]-g.bounds[1])*3+1
                for line in _lines(g.intersection(LineString([a,a+into*span]))):
                    if line.distance(Point(a))<=1e-8:length=max(length,line.length)
            lengths.append(float(length))
        out['ends'].append(dict(end=key,receiving_pad=b[key],bar_paths=len(bs),available_from_node_m=lengths,minimum_m=min(lengths),lbd_m=required,all_straight_lengths_fit=bool(min(lengths)>=required-1e-9),status='TRAJETO EM PLANTA — COTA E SECÇÃO CRÍTICA NÃO DEMONSTRADAS',design_eligible=False))
    return dict(out,status='GAIOLA LONGITUDINAL CANDIDATA',length_m=float(L),stirrup_mandrel_min_mm=(4 if row['beam_stirrup_diameter_mm']<=16 else 7)*row['beam_stirrup_diameter_mm'],stirrup_closure_demonstrated=False)

def audit_detailing(rows,config,entries,project):
    """No alteration of candidate or geometry. All findings are conditional."""
    by={m['name']:m for m in config['members']};polys={n:member_polygon(m) for n,m in by.items()};er={e['name']:e for e in entries};mat=project.materials;cover=lambda n:float(er.get(n,{}).get('geometry',{}).get('c_nom',project.geometry.c_nom));fs={(r['element'],r['face']):r for r in rows if r.get('face') in FACES};owner=defaultdict(set)
    for (n,f),r in fs.items():owner[r.get('physical',n)].add(n)
    groups=[dict(name=n,members=sorted(v)) for n,v in owner.items() if len(v)>1 or n not in v];zones,_=partition_members(list(by.values()),groups);exclusive={z['members'][0]:z['geometry'] for z in zones if len(z['members'])==1};families=[];local=[];bars=defaultdict(list)
    for n,m in by.items():
        for f in FACES:
            r=fs.get((n,f),dict(face=f));base=family(m,r,cover(n),mat);families.append(base);bars[base['physical']].extend(base['bars'])
            for i,z in enumerate(r.get('local_zones',[]),1):
                g=exclusive.get(n,polys[n].difference(polys[n]));v=reinforcement(m,r,base,z,g,mat,i);local.append(v);bars[base['physical']].extend(v['bars'])
    clashes={n:clash_audit(v,mat) for n,v in bars.items()};interfaces=[];orders=[layer_order_alternatives(m,{f:fs.get((n,f),{}) for f in FACES},cover(n),mat) for n,m in by.items()]
    for z in zones:
        if len(z['members'])<2:continue
        members=z['members'];sub=[b for b in bars[z['physical']] if b['element'] in members and LineString([p[:2] for p in b['xyz']]).intersects(z['geometry'])];pairs=[];geometric=0;single=[];concrete=unary_union([polys[n] for n in owner[z['physical']]])
        for a,b in combinations(sub,2):
            if a['element']==b['element'] or a['face']!=b['face']:continue
            # Only compare bars whose projections actually meet the overlap region.
            if abs(a['xyz'][0][2]-b['xyz'][0][2])>max(a['phi_mm'],b['phi_mm'])/1000:continue
            v=lap_geometry(a,b,mat,multilayer=True);pairs.append(v);geometric+=int(v['geometric']);j=continuous_straight_pair(a,b,concrete,max(cover(a['element']),cover(b['element'])),mat);
            if j['geometry']:single.append(j)
        relevant=[c for c in clashes[z['physical']]['clashes'] if not c['same_member'] and c['a'].split(':')[0] in members and c['b'].split(':')[0] in members]
        interfaces.append(dict(zone=z['id'],members=list(members),area_m2=z['geometry'].area,candidate_bar_paths=len(sub),lap_pairs=len(pairs),geometric_laps=geometric,single_continuous_candidates=single,cross_member_clashes=len(relevant),continuity_demonstrated=False,status='ALTERNATIVAS — NÃO SOMAR RESISTÊNCIAS',design_eligible=False))
    br={r['element']:r for r in rows if r.get('section')=='Viga — quatro faces'};beams=[beam_detail(b,br.get(b['name'],{}),by,polys,project,project.geometry.c_nom) for b in config.get('beams',[])]
    return dict(policy=POLICY,scope=SCOPE,layer_order_alternatives=orders,families=families,local=local,clashes=clashes,interfaces=interfaces,beams=beams,design_eligible=False,adopted=False,summary=dict(layer_order_geometry_candidates=sum(bool(v.get('best')) for v in orders),layer_order_changed_candidates=sum(v.get('best',{}).get('requires_resistant_recheck',False) for v in orders),layer_order_complete_candidates=sum(v['complete_cage'] and bool(v.get('best')) for v in orders),single_continuous_candidates=sum(len(v['single_continuous_candidates']) for v in interfaces),faces=len(families),faces_with_paths=sum(bool(f['bars']) for f in families),base_bars=sum(len(f['bars']) for f in families),full_yield_span_bars=sum(f.get('full_yield_span_bars',0) for f in families),reinforcement_zones=len(local),reinforcement_status=dict(Counter(v['status'] for v in local)),reinforcement_bars=sum(len(v['bars']) for v in local),clashes=sum(len(v['clashes']) for v in clashes.values()),same_member_clashes=sum(c['same_member'] for v in clashes.values() for c in v['clashes']),interfaces=len(interfaces),beams=len(beams),beams_with_paths=sum(bool(b['bars']) for b in beams),beam_bars=sum(len(b['bars']) for b in beams),beam_ends=sum(len(b['ends']) for b in beams),beam_ends_plan_fit=sum(e.get('all_straight_lengths_fit',False) for b in beams for e in b['ends'])))


def station_anchorage(detail,stations,config):
    """Necessary full-yield extension and actual bar counts at the fixed cuts.
    No substitution of physical width by effective width; nominal bars only.
    Full-yield interval on both sides is a conservative geometric screen,
    not the demand-specific EC2 9.8.2.2 anchorage verification.
    """
    lookup={(r['element'],r['face']):r for r in detail['families']};m={r['name']:r for r in config['members']};out=[]
    for r in stations:
        if r.get('status')!='RESULTANTE — POR VERIFICAR':continue
        n=r['member'];a=radians(m[n].get('angle_deg',0));u=np.array([cos(a),np.sin(a)]);v=np.array([-u[1],u[0]]);norm=np.asarray(r['normal_global'],float);norm/=np.linalg.norm(norm);origin=np.asarray(r['origin_global'],float)
        axis='x' if abs(norm@u)>1-1e-8 else 'y' if abs(norm@v)>1-1e-8 else None
        if axis is None:continue
        poly=member_polygon(m[n]);t=np.array([-norm[1],norm[0]]);span=max(np.linalg.norm(np.asarray(x)-origin) for x in poly.exterior.coords)+1.;nominal_width=LineString([origin-span*t,origin+span*t]).intersection(poly).length
        for f in (axis+'_inf',axis+'_sup'):
            fs=lookup[n,f];cross=[]
            for b in fs['bars']:
                p,q=np.asarray(b['xyz'],float)[:,:2];dx=(q-p)@norm
                if abs(dx)<1e-10:continue
                t=(origin-p)@norm/dx
                if -1e-9<=t<=1+1e-9:
                    l=b['length_m'];lb=b['bond']['lbd_tension_mm']/1000;cross.append(dict(bar=b['id'],lengths_m=[float(max(0.,t*l)),float(max(0.,(1-t)*l))],full_yield_geometry=bool(min(t,1-t)*l>=lb-1e-9),area_mm2=pi*b['phi_mm']**2/4))
            reference=nominal_width*1000/fs['spacing_m']/1000*pi*fs['phi_mm']**2/4 if fs.get('spacing_m') else None
            provided=sum(x['area_mm2'] for x in cross)
            out.append(dict(element=n,physical=r['physical_element'],station=r['id'],face=f,location=r['location'],nominal_width_m=nominal_width,As_nominal_reference_mm2=reference,discrete_area_reference_satisfied=None if reference is None else bool(provided>=reference-1e-8),crossings=len(cross),full_yield_crossings=sum(x['full_yield_geometry'] for x in cross),As_crossing_mm2=sum(x['area_mm2'] for x in cross),As_full_yield_geometry_mm2=sum(x['area_mm2'] for x in cross if x['full_yield_geometry']),bars=cross,status='GEOMETRIA RETA CONDICIONAL' if cross and all(x['full_yield_geometry'] for x in cross) else 'AMARRAÇÃO RETA NÃO DEMONSTRADA',design_eligible=False))
    return dict(rows=out,summary=dict(comparisons=len(out),with_crossings=sum(bool(x['crossings']) for x in out),all_crossings_full_yield_geometry=sum(x['status']=='GEOMETRIA RETA CONDICIONAL' for x in out),no_crossings=sum(not x['crossings'] for x in out)),scope='Extensão geométrica a fyd; não se presume força efetiva nem amarração adotada.',design_eligible=False)


def audit_beam_anchors(detail,rows,config,entries,project,endpoint_checks,expected_elu,endpoint_geometry):
    """Use actual terminal vectors for a common path across all ELU states.
    Geometry is the declared MEF mid-plane, not confirmed execution elevations.
    No guessed support face, load, or starter steel. Isolated support face
    validated by the existing joint geometry method. A path is a proposal only.
    """
    from .joint_port_geometry import isolated_joint
    from .network_beam_anchorage import screen_end
    from .beam_anchorage_detail import end_demands,detail_end
    from .cage_geometry import _polyline_distance
    from .calculation_progress import checkpoint
    members={m['name']:m for m in config['members']};er={e['name']:e for e in entries};br={r['element']:r for r in rows if r.get('section')=='Viga — quatro faces'};mat=project.materials;expected=set(expected_elu);padbars=defaultdict(list)
    for f in detail['families']:
        padbars[f['element']].extend(f['bars'])
    for f in detail['local']:padbars[f['element']].extend(f['bars'])
    beam_paths=[(b['element'],v) for b in detail['beams'] for v in b['bars']];proposals=[];known=[]
    for b in config['beams']:
        for side,key in [('A','start'),('B','end')]:
            checkpoint();n=b[key];r=dict(beam=b['name'],side=side,member=n,status='POR VERIFICAR',face_validated=False,arrangement_found=False,design_eligible=False);proposals.append(r);m=members[n];entry=er[n]
            if entry.get('kind')!='isolated':r['reason']='Face de referência específica de apoio corrido/combinado/núcleo não qualificada.';continue
            try:
                ge=endpoint_geometry[b['name']];p,q=np.asarray(ge['A'],float),np.asarray(ge['B'],float);u=q-p;u/=np.linalg.norm(u);t=np.array([-u[1],u[0]]);point=p if side=='A' else q;out=-u if side=='A' else u
                base,face,radius=isolated_joint(m,entry['geometry'],point,allow_circular=True);cover=float(entry['geometry']['c_nom']);c=br[b['name']];g=screen_end(base,point,u,side,b,c,mat,beam_cover_m=project.geometry.c_nom,pad_cover_m=cover,pad_h_m=m['h'],support_face=face,support_radius_m=radius);r.update(face_validated=g['face_validated'],geometry=g)
                states=[v for v in endpoint_checks.get(b['name'],[]) if str(v.get('section','')).split(' ')[0]==side];got=Counter(v['case'] for v in states);r['expected_elu']=len(expected);r['found_elu']=len(got);r['comparisons_satisfied']=sum(v.get('comparisons_satisfied',False) for v in states)
                if set(got)!=expected or any(v!=1 for v in got.values()):r['reason']='Cobertura ELU do extremo incompleta.';continue
                if not all(v.get('comparisons_satisfied') for v in states):r['reason']='Estado resistente concomitante não demonstrado em pelo menos uma variante.';continue
                d=end_demands(b,c,project.geometry.c_nom,mat,[(v['case'],v['actions']) for v in states]);r['demands']=d;path=detail_end(g,d,mat,pad_h_m=m['h'],pad_cover_m=cover,max_trials=10000);r['path_search']=path;r['arrangement_found']=path['arrangement_found'];r['status']=path['status']
                if not path['arrangement_found']:continue
                for bar in path['bars']:
                    pp=bar['path'];xyz=np.asarray(pp['axis_mm'],float)/1000;xy=point+xyz[:,0,None]*out+xyz[:,1,None]*t;global_path=np.c_[xy,xyz[:,2]];known.append(dict(beam=b['name'],side=side,member=n,bar=bar['bar'],xyz=global_path.tolist(),phi_mm=g['bar_diameter_mm'],sag_mm=pp['sag_mm']))
            except (ValueError,TypeError,KeyError,ArithmeticError,RuntimeError) as exc:r['reason']=str(exc)
    # Compare anchor paths against all nominal pad paths and other beams in
    # the declared common reference plane. Real elevation remains external.
    clashes=[];count=0
    for a in known:
        p=np.asarray(a['xyz']);r=a['phi_mm']/2000;g=LineString(p[:,:2]);sag=a['sag_mm']/1000
        for other,b in [(a['member'],v) for v in padbars[a['member']]]+[(n,v) for n,v in beam_paths if n!=a['beam']]:
            q=np.asarray(b['xyz']);rr=b['phi_mm']/2000
            # Need only check paths within maximum clear distance in plan.
            if g.distance(LineString(q[:,:2]))>r+rr+max(.020,mat.max_aggregate_mm/1000+.005,a['phi_mm']/1000,b['phi_mm']/1000)+sag:continue
            count+=1;dist=_polyline_distance(p,q)-sag;gap=dist-r-rr
            if gap< -1e-8:clashes.append(dict(beam=a['beam'],side=a['side'],bar=a['bar'],other=other,other_bar=b['id'],gap_mm=gap*1000))
    for a,b in combinations(known,2):
        if a['beam']==b['beam']:continue
        p=np.asarray(a['xyz']);q=np.asarray(b['xyz']);r=(a['phi_mm']+b['phi_mm'])/2000;sag=(a['sag_mm']+b['sag_mm'])/1000
        if LineString(p[:,:2]).distance(LineString(q[:,:2]))>r+sag+.05:continue
        count+=1;gap=_polyline_distance(p,q)-sag-r
        if gap< -1e-8:clashes.append(dict(beam=a['beam'],side=a['side'],bar=a['bar'],other=b['beam'],other_bar=str(b['bar']),gap_mm=gap*1000))
    return dict(rows=proposals,paths=known,clashes=clashes,pairs_checked=count,summary=dict(ends=len(proposals),faces_validated=sum(r['face_validated'] for r in proposals),full_yield_face_fit=sum(r.get('geometry',{}).get('passed',False) for r in proposals),all_elu_states_satisfied=sum(r.get('comparisons_satisfied',-1)==len(expected) and bool(expected) for r in proposals),arrangements_found=sum(r['arrangement_found'] for r in proposals),known_paths=len(known),clashes=len(clashes)),scope='Trajetos de amarração a partir da face geométrica, estados ELU de extremidade, EC2 8.3/8.4; montagem no plano médio nominal; sem adoção, região D ou confirmação de cotas executivas.',design_eligible=False)


def layer_order_alternatives(member,face_rows,cover,mat):
    """Reposition existing bars, not resize them. A changed d invalidates the
    old resistance record. No revision is adopted or substituted for the
    sealed candidates. A partial layout is explicitly not a complete cage.
    """
    from itertools import product
    from copy import deepcopy
    n=member['name'];h=float(member['h'])*1000;c=cover*1000;available={f:r for f,r in face_rows.items() if r.get('base_candidate')};out=dict(element=n,available_faces=len(available),complete_cage=len(available)==4,adopted=False,design_eligible=False,alternatives=[])
    if not available:return dict(out,status='SEM ARMADURA CANDIDATA')
    for bottom,top in product((('x','y'),('y','x')),repeat=2):
        rows={f:deepcopy(r) for f,r in available.items()};deltas={}
        for face,order in [('inf',bottom),('sup',top)]:
            depth=c
            for axis in order:
                f=axis+'_'+face
                if f not in rows:continue
                v=rows[f]['base_candidate'];phi=float(v['diameter_mm']);d_new=h-depth-phi/2;deltas[f]=d_new-float(v['d_mm']);v['d_mm']=d_new;depth+=phi
        try:
            fs=[family(member,rows[f],cover,mat) for f in rows];bars=[b for f in fs for b in f['bars']];clash=clash_audit(bars,mat);ok=all(f['bars'] for f in fs) and not clash['clashes'] and all(0<rows[f]['base_candidate']['d_mm']<h for f in rows)
        except (ValueError,TypeError,KeyError,ArithmeticError) as exc:out['alternatives'].append(dict(bottom_outer=bottom[0],top_outer=top[0],geometry=False,reason=str(exc)));continue
        out['alternatives'].append(dict(bottom_outer=bottom[0],top_outer=top[0],geometry=bool(ok),clashes=len(clash['clashes']),deltas_mm=deltas,d_mm={f:rows[f]['base_candidate']['d_mm'] for f in rows},bar_count=len(bars),changed_faces=sum(abs(v)>1e-8 for v in deltas.values()),requires_resistant_recheck=any(abs(v)>1e-8 for v in deltas.values())))
    good=[v for v in out['alternatives'] if v['geometry']]
    if good:
        best=min(good,key=lambda v:(v['changed_faces'],sum(abs(x) for x in v['deltas_mm'].values()),v['bottom_outer'],v['top_outer']));out['best']=best;out['status']='GEOMETRIA COMPLETA CANDIDATA' if out['complete_cage'] else 'GEOMETRIA PARCIAL CANDIDATA — FACES EM FALTA'
    else:out['status']='SEM ORDEM GEOMÉTRICA DEMONSTRADA'
    return out


def continuous_straight_pair(a,b,physical_concrete,cover,mat):
    """A *single* straight bar replacing exactly collinear, overlapping or
    touching paths of equal diameter. Never interpolate an angular mismatch,
    shift bar axes or credit a lap without the EC2 conditions. No double As.
    """
    p,q=np.asarray(a['xyz'],float),np.asarray(b['xyz'],float);u=p[1]-p[0];v=q[1]-q[0];L=np.linalg.norm(u);K=np.linalg.norm(v)
    base=dict(a=a['id'],b=b['id'],geometry=False,design_eligible=False,adopted=False)
    if min(L,K)<=1e-10 or abs(a['phi_mm']-b['phi_mm'])>1e-8:return dict(base,reason='Diâmetros ou eixos incompatíveis.')
    u/=L;v/=K
    if abs(u@v)<1-1e-10:return dict(base,reason='Eixos não colineares.')
    x=(q-p[0])@u;err=np.linalg.norm(q-p[0]-x[:,None]*u,axis=1).max()
    if err>1e-8 or min(x)>L+1e-8 or max(x)<-1e-8:return dict(base,reason='Eixos afastados ou intervalo descontínuo.')
    if abs(u[2])>1e-8:return dict(base,reason='Trajeto fora de camada horizontal.')
    lo=min(0.,min(x));hi=max(L,max(x));xyz=np.array([p[0]+lo*u,p[0]+hi*u]);safe=physical_concrete.buffer(-(cover+a['phi_mm']/2000),join_style=2)
    if not safe.buffer(1e-8).covers(LineString(xyz[:,:2])):return dict(base,reason='União reta não contida no betão recoberto.')
    return dict(base,geometry=True,xyz=xyz.tolist(),length_m=float(hi-lo),phi_mm=a['phi_mm'],As_mm2=pi*a['phi_mm']**2/4,reason='Varão único geométrico; fabrico, força, amarração e montagem por demonstrar.')
