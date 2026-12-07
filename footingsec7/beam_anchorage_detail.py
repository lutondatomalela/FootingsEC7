"""Demand-based beam end anchorage diagnostics; not a D-region design.

The section actions are at the MEF beam endpoint, not the physical far face
of its support. Preserve each concomitant state, derive a conservative
individual steel stress screen, and require a common geometry for all states.
No shape/confinement factors, no bond credit for a bent compression leg.
Coordinates of paths: (outward from node, local y, local z), in mm.
"""
from dataclasses import replace
from math import ceil,cos,pi,isfinite
import numpy as np
from .section_biaxial import candidate_bars,check_candidate_biaxial
from .beam_longitudinal_reserve import longitudinal_reserve
from .foundation import concrete_properties
from .joint_d_regions import straight_bond_screen
from .cage_geometry import _polyline_distance


def end_demands(beam,candidate,cover,mat,states):
    """All ELU endpoint sections, including minimum-eccentricity subchecks.

    Positive steel compression convention. Supplementary shear/torsion is
    tensile demand. Preserve separate tension and compression envelopes;
    their maxima may be from different states, not one physical resultant.
    Any unqualified state blocks the whole end. No reuse of an invalid state.
    """
    bars=np.asarray(candidate_bars(beam,candidate,cover,mat),float)
    fyd=concrete_properties(mat)['fyd']; n=len(bars)
    rows=[dict(bar=i+1,centroid_y_mm=float(y),centroid_z_mm=float(z),area_mm2=float(a),tension_MPa=0.,compression_MPa=0.,tension_case=None,compression_case=None) for i,(y,z,a) in enumerate(bars)]
    if not states or len({str(s[0]) for s in states})!=len(states):raise ValueError('Variantes de extremidade ausentes ou repetidas.')
    invalid=[]; count=0
    for case,actions in states:
        try:
            v=check_candidate_biaxial(beam,candidate,cover,mat,actions)
            q=longitudinal_reserve(beam,candidate,cover,mat,actions,v)
            if not (q['passed'] and q['concrete_screen']<=1+1e-9 and q['stirrup_ratio']<=1+1e-9):raise ValueError('Comparação concomitante não satisfeita.')
            add=(np.asarray(q['torsion_per_bar_mm2'])+np.asarray(q['shear_per_bar_mm2']))*fyd/bars[:,2]
            for k,r in enumerate(v['checks']):
                ss=np.asarray(r['steel_compression_MPa'],float)
                if ss.shape!=(n,) or not np.isfinite(ss).all() or not (r['equilibrium_ok'] and r['strain_domain_ok']):raise ValueError('Estado de extensões não qualificado.')
                t=np.maximum(-ss,0)+add; c=np.maximum(ss,0)
                if np.any(t>fyd+1e-7) or np.any(c>fyd+1e-7):raise ValueError('Tensão de ensaio acima de fyd.')
                source=dict(case=case,subcheck=k,actions=list(actions),nm_actions=r['requested'])
                for i,row in enumerate(rows):
                    for key,x in [('tension',t[i]),('compression',c[i])]:
                        if x>row[key+'_MPa'] or row[key+'_case'] is None:
                            row[key+'_MPa']=float(x);row[key+'_case']=source
                count+=1
        except (ValueError,TypeError,KeyError,ArithmeticError) as exc:invalid.append(dict(case=case,reason=str(exc)))
    return dict(complete=not invalid,variant_count=len(states),subchecks=count,invalid=invalid,bars=rows,
                scope='Tensões de referência na secção MEF extrema, incluindo adição de corte/torção do critério conservador interno. Não são forças de ancoragem demonstradas na face física ou num nó STM.')


def _required(phi,mat,stress,compression=False):
    if not isfinite(stress) or stress<0:raise ValueError('Tensão de amarração inválida.')
    if stress<=1e-12:return max(10*phi,100.) # internal minimum for an actual bar continuation
    _,lb,lbd=straight_bond_screen(phi,mat,sigma_sd_MPa=stress)
    return max(lbd,(.6 if compression else .3)*lb,10*phi,100.)


def _path_options(g,d,plane,phi,mat,half_h,cover,ab):
    y,z=float(g['centroid_y_mm']),float(g['centroid_z_mm']);lim=float(g['node_to_limit_mm'])
    lt=_required(phi,mat,float(d['tension_MPa']));lc=_required(phi,mat,float(d['compression_MPa']),True)
    row=dict(bar=g['bar'],tension_required_mm=lt,compression_required_mm=lc,available_straight_mm=max(0.,lim-plane))
    opts=[]
    if not g['vertical_cover_ok'] or lim<plane-1e-8:return row,opts
    if lim>=plane+max(lt,lc)-1e-8:
        opts.append(dict(kind='reta',axis_mm=[[0.,y,z],[plane+max(lt,lc),y,z]],sag_mm=0.,length_mm=max(lt,lc),straight_mm=max(lt,lc)))
    # No reduction of the required length, and no bond credited to curved
    # or transverse legs for the compression envelope.
    fcd=concrete_properties(replace(mat,fck=min(mat.fck,55.)))['fcd']
    F=float(d['tension_MPa'])*float(d['area_mm2']);mandrel=5*ceil(max((4 if phi<=16 else 7)*phi,F*(1/ab+1/(2*phi))/fcd)/5.)
    rad=(mandrel+phi)/2;arc=pi*rad/2;zlim=half_h-cover-phi/2
    max_tangent=lim-rad; min_tangent=plane+lc
    if max_tangent<min_tangent-1e-8:return row,opts
    # Deterministic bounded alternative search; no claiming infeasibility.
    ts=sorted(set([max_tangent,min_tangent]+[max_tangent-x for x in range(25,int(max_tangent-min_tangent)+1,25)]),reverse=True)
    for tang in ts:
        straight=tang-plane;tail=max(5*phi,lt-straight-arc)
        for sign in (-1,1):
            if abs(z+sign*(rad+tail))>zlim+1e-8:continue
            ang=np.linspace(0,pi/2,25)
            pts=np.c_[tang+rad*np.sin(ang),np.full(len(ang),y),z+sign*rad*(1-np.cos(ang))]
            path=np.vstack([[0.,y,z],pts,[tang+rad,y,z+sign*(rad+tail)]])
            opts.append(dict(kind='dobra90',axis_mm=path.tolist(),sag_mm=rad*(1-cos(pi/96)),length_mm=straight+arc+tail,straight_mm=straight,mandrel_mm=mandrel,mandrel_ab_mm=ab,Fbt_kN=F/1000.,tail_mm=tail,axis_radius_mm=rad,vertical_direction=sign))
    return row,opts


def detail_end(geometry,demands,mat,*,pad_h_m,pad_cover_m,max_trials=10000):
    """Find one fixed arrangement of all beam bars, not independently
    favourable paths. Paths fit the nominal receiving prism and connected ray.
    Exact segment distance minus a circular-arc sagitta bound must meet the
    conservative clear distance. Other beams, footing cage and starters are
    NOT included. No global or regulatory approval can be returned.
    """
    if not demands['complete'] or not geometry['face_validated']:
        return dict(status='POR VERIFICAR — ESTADOS OU FACE INCOMPLETOS',complete=False,arrangement_found=False,bars=[])
    g=geometry['bars'];d=demands['bars'];phi=float(geometry['bar_diameter_mm']);plane=float(geometry['face_projection_mm']);cover=pad_cover_m*1000;half_h=pad_h_m*500
    if not (len(g)==len(d)>0) or not all(isfinite(x) and x>0 for x in (phi,half_h,cover)) or not isfinite(plane) or plane<0:raise ValueError('Dados de geometria/forças incompatíveis.')
    for a,b in zip(g,d):
        if a['bar']!=b['bar'] or any(abs(float(a[k])-float(b[k]))>1e-7 for k in ('centroid_y_mm','centroid_z_mm','area_mm2')):raise ValueError('Identidade dos varões divergente.')
    if isinstance(max_trials,bool) or not isinstance(max_trials,int) or max_trials<=0:raise ValueError('Orçamento de procura inválido.')
    rows=[];options=[]
    for a,b in zip(g,d):
        # Half of spacing between distinct parallel bending planes. Bars
        # in the same plane are separately checked for path interference.
        y=float(a['centroid_y_mm']);dy=[abs(y-float(q['centroid_y_mm'])) for q in g if abs(y-float(q['centroid_y_mm']))>1e-7]
        ab=min([cover+phi/2]+[x/2 for x in dy]);r,opts=_path_options(a,b,plane,phi,mat,half_h,cover,ab)
        r.update(tension_MPa=b['tension_MPa'],compression_MPa=b['compression_MPa'],tension_case=b['tension_case'],compression_case=b['compression_case'],alternatives=len(opts),straight_possible=any(v['kind']=='reta' for v in opts));rows.append(r);options.append(opts)
    if any(not v for v in options):return dict(status='SEM TRAJETO INDIVIDUAL DEMONSTRADO',complete=True,arrangement_found=False,bars=rows,trials=0)
    clear=max(20.,mat.max_aggregate_mm+5,phi);order=sorted(range(len(rows)),key=lambda i:len(options[i]));used={};trials=0
    def search(k):
        nonlocal trials
        if k==len(order):return True
        i=order[k]
        for q in options[i]:
            if trials>=max_trials:return False
            trials+=1;p=np.asarray(q['axis_mm'])
            if any(_polyline_distance(p,np.asarray(v['axis_mm']))-q['sag_mm']-v['sag_mm']<phi+clear-1e-7 for v in used.values()):continue
            used[i]=q
            if search(k+1):return True
            del used[i]
        return False
    found=search(0)
    if found:
        for i,r in enumerate(rows):r['path']=used[i]
    return dict(status='DISPOSIÇÃO GEOMÉTRICA CANDIDATA — POR VERIFICAR' if found else 'SEM DISPOSIÇÃO CONJUNTA DEMONSTRADA',complete=True,arrangement_found=found,bars=rows,trials=trials,trial_limit_reached=trials>=max_trials,clear_distance_mm=clear,
                scope='EC2 8.3 (8.1), 8.4.3/4: aderência desfavorável, alfa=1, mandril com força integral de tração, compressão apenas em tramo reto; cauda mínima interna 5phi. Não inclui outras vigas, armadura da sapata, arranques, cintagem, tolerâncias ou verificação STM; não constitui amarração aprovada.')


def audit_candidate_assembly(ends,beam_actions,mat):
    """Check only the known nominal axis segments across DIFFERENT beams.
    Beam axes span the original MEF endpoints. Unresolved anchor trajectories
    and non-candidate beams are kept as coverage gaps, never assumed clear.
    No footing reinforcement or construction tolerance is inferred.
    """
    lookup={}
    for r in ends:
        k=(r['beam'],r['side'])
        if k in lookup:raise ValueError('Extremidade repetida na montagem.')
        lookup[k]=r
    names={k[0] for k in lookup};known=[];unresolved=[]
    if len(lookup)!=2*len(names) or any((n,s) not in lookup for n in names for s in ('A','B')):raise ValueError('Extremidade em falta na montagem.')
    seen=set()
    for beam in beam_actions:
        name=beam['name']
        if name in seen:raise ValueError('Viga de referência repetida.')
        seen.add(name)
        if name not in names:continue
        A,B=(np.asarray(beam['global_'+s],float)*1000 for s in ('A','B'));u=B-A
        if A.shape!=(2,) or B.shape!=(2,) or not np.isfinite(np.r_[A,B]).all() or np.linalg.norm(u)<=1e-8:raise ValueError('Eixo da viga inválido.')
        u/=np.linalg.norm(u);v=np.array([-u[1],u[0]])
        ra,rb=(lookup[(name,s)] for s in ('A','B'));phi=float(ra['bar_diameter_mm'])
        if abs(phi-float(rb['bar_diameter_mm']))>1e-8 or len(ra['bars'])!=len(rb['bars']):raise ValueError('Armadura de extremidades incompatível.')
        for a,b in zip(ra['bars'],rb['bars']):
            if any(abs(float(a[k])-float(b[k]))>1e-7 for k in ('bar','centroid_y_mm','centroid_z_mm','area_mm2')):raise ValueError('Identidade dos varões do vão incompatível.')
            y,z=a['centroid_y_mm'],a['centroid_z_mm'];P=A+y*v;Q=B+y*v
            if np.linalg.norm(P-np.asarray(a['bar_start_global_m'])*1000)>1e-6 or np.linalg.norm(Q-np.asarray(b['bar_start_global_m'])*1000)>1e-6:raise ValueError('Referencial dos varões incompatível.')
            known.append(dict(beam=name,part='vao',bar=a['bar'],phi=phi,sag=0.,axis=np.array([[*P,z],[*Q,z]])))
        for s,O,sign,r in [('A',A,-1,ra),('B',B,1,rb)]:
            if not r['detail_screen']['arrangement_found']:
                unresolved.append(dict(beam=name,side=s,member=r.get('member')));continue
            for b in r['detail_screen']['bars']:
                q=b['path'];p=np.asarray(q['axis_mm'],float)
                axis=np.c_[O+p[:,0,None]*sign*u+p[:,1,None]*v,p[:,2]]
                known.append(dict(beam=name,part=s,bar=b['bar'],phi=phi,sag=q['sag_mm'],axis=axis))
    if not names<=seen:raise ValueError('Viga candidata fora da referência.')
    clashes=[];uncertain=[];spacing=[];pairs=0
    for i,a in enumerate(known):
        for b in known[i+1:]:
            if a['beam']==b['beam']:continue
            if a['part']==b['part']=='vao':continue # only interface extension conflicts
            pairs+=1;p,q=a['axis'],b['axis'];rad=(a['phi']+b['phi'])/2;err=a['sag']+b['sag'];clear=max(20.,mat.max_aggregate_mm+5,a['phi'],b['phi'])
            sep=np.linalg.norm(np.maximum(0.,np.maximum(p.min(axis=0)-q.max(axis=0),q.min(axis=0)-p.max(axis=0))))
            if sep>rad+clear+err+1e-7:continue
            d=_polyline_distance(p,q)-rad;lo,hi=d-err,d+err
            rec=dict(beam_A=a['beam'],part_A=a['part'],bar_A=a['bar'],beam_B=b['beam'],part_B=b['part'],bar_B=b['bar'],clearance_lower_mm=lo,clearance_upper_mm=hi,screen_clear_mm=clear)
            if hi< -1e-7:clashes.append(rec)
            elif lo< -1e-7:uncertain.append(rec)
            elif lo<clear-1e-7:spacing.append(rec)
    return dict(status='POR VERIFICAR — MONTAGEM INCOMPLETA',known_paths=len(known),checked_pairs=pairs,unresolved_ends=unresolved,beams_without_candidates=sorted(seen-names),clashes=clashes,uncertain=uncertain,spacing_warnings=spacing,scope='Prolongamentos candidatos contra trajetos nominais conhecidos de outras vigas; sem armaduras da sapata, arranques, estribos, tolerâncias, troços de amarração ainda não resolvidos ou compatibilização integral. Folga interna conservadora; não constitui validação executiva.')
