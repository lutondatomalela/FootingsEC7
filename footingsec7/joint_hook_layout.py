"""Finite alternative hook study; no EC2 approval or adoption."""
from itertools import product
from math import ceil, floor, pi, isfinite
import numpy as np
from .cage_geometry import _polyline_distance
from .joint_hook_interference import hook_paths
from .joint_nominal_tension import relaxed_bar_equilibrium

SCOPE=('Pesquisa discreta limitada: mesmos eixos transversais; recuos das dobras, mandris e caudas, '
       'recuo vertical simétrico das camadas. Sem pilares, estribos, grelha da sapata, montagem, '
       'tolerâncias, escoras/nós, V/T ou aprovação EC2. A ausência de solução não prova impossibilidade.')

def _prepare(bars,origin):
    out=[]
    for b in bars:
        p=np.asarray(b['points_mm'],float)+np.r_[(np.asarray(b['origin_xy_m'])-origin)*1000,0.]
        e=np.asarray(b['sag_mm'],float);out.append((p,e,float(b['phi_mm']),p.min(axis=0),p.max(axis=0)))
    return out

def _clear(a,b,gap):
    p,e,phi,lo,hi=a;q,f,psi,lo2,hi2=b;rad=(phi+psi)/2+gap
    sep=np.maximum(0.,np.maximum(lo-hi2,lo2-hi))
    if np.linalg.norm(sep)>rad+max(e)+max(f)+1e-7:return True
    d=_polyline_distance(p,q,matrix=True)-e[:,None]-f[None,:]
    return bool(d.min()>=rad+1e-7)

def _compatible(a,b,gap):return all(_clear(x,y,gap) for x in a for y in b)

def _ratio(section,b,h,bars):
    y,z,c=np.asarray(bars,float).T;N,Mt,Mz=(float(section[k]) for k in ('N_kN','Mt_kNm','Mz_kNm'))
    if not np.isfinite(np.r_[y,z,c,N,Mt,Mz,b,h]).all() or min(b,h)<=0 or np.any(c<=0) or np.any(abs(y)>=b/2) or np.any(abs(z)>=h/2):raise ValueError('Ações ou limites de varões inválidos.')
    return max(0.,N/c.sum(),(Mt+h/2*N)/sum(c*(h/2+z)),(-Mt+h/2*N)/sum(c*(h/2-z)),(Mz+b/2*N)/sum(c*(b/2-y)),(-Mz+b/2*N)/sum(c*(b/2+y)))

def _layer(port,height,inset,setback,mandrel,tail_fraction,face,origin):
    h=port['hook_hypothesis'];phi=float(h['phi_mm']);r=(mandrel+phi)/2;z=float(h['z_start_mm'])+inset
    vertical=float(h['z_limit_mm'])-inset-z;tail_max=vertical-r;min_tail=5*phi
    if tail_max<min_tail-1e-8:return None
    tail=min_tail+tail_fraction*(tail_max-min_tail)
    u=np.asarray(port['entry']['nominal_xy_m'])-np.asarray(port['entry']['cut_xy_m']);u/=np.linalg.norm(u)
    paths=[];bars=[];area=pi*phi**2/4
    for row in h['rows']:
        run=float(row['straight_run_mm'])-setback;straight=run-r;path=straight+pi*r/2+tail
        if straight<0 or path<max(100.,10*phi)-1e-8:return None
        sig=min(float(h['fyd_MPa']),4*float(h['fbd_MPa'])*path/phi,mandrel*float(h['fcd_bend_MPa'])/(1/float(h['ab_mm'])+1/(2*phi))/area)
        start=np.asarray(row['start_xy_m']);paths.append(dict(radius_mm=r,tail_mm=tail,straight_mm=straight,tangent_xy_m=(start+u*straight/1000).tolist(),end_xy_m=(start+u*run/1000).tolist()))
        y=-float(row['offset_mm'])/1000;zz=z/1000-height/2
        bars.append((y,zz if face=='inferior' else -zz,sig*area/1000))
    hypo={**h,'z_start_mm':z,'group':dict(count=len(paths),paths=paths)}
    geometry=hook_paths(hypo,port['entry'],height,port['beam'],port['side'],faces=(face,),require_candidate_alignment=False)
    return dict(face=face,inset_mm=inset,setback_mm=setback,mandrel_mm=mandrel,tail_mm=tail,bars=bars,paths=_prepare(geometry,origin))

def _options(port,height,origin,*,max_layouts=60,sections=None):
    h=port['hook_hypothesis'];phi=float(h['phi_mm']);b=float(port['section_width_m']);gap=float(h['clear_gap_mm']);stats=dict(layers=0,internal_compatible=0,relaxed_feasible=0,retained=0,best_relaxed_ratio=None)
    if not h.get('group') or not h.get('candidate_z_aligned') or h.get('side_bars_excluded') or not all('straight_run_mm' in row for row in h['rows']):raise ValueError('Eixos ou dados de amarração completos necessários; varões laterais não incluídos.')
    vals=[phi,b,gap,*[float(h[k]) for k in ('z_start_mm','z_limit_mm','fyd_MPa','fbd_MPa','fcd_bend_MPa','ab_mm')]]
    if not all(isfinite(x) and x>0 for x in vals):raise ValueError('Dados de geometria/aderência inválidos.')
    sections=[port['section']] if sections is None else sections
    min_m=5*ceil((4 if phi<=16 else 7)*phi/5);max_m=5*floor((2*min(min(float(row['straight_run_mm']) for row in h['rows']),float(h['z_limit_mm'])-float(h['z_start_mm'])-5*phi)-phi)/5)
    if max_m<min_m:return [],stats
    mandrels=sorted(set([min_m,max_m,int(h['group']['mandrel_mm'])]));options=[]
    for inset in (0.,20.,40.,60.):
        layers={f:[] for f in ('inferior','superior')}
        for face,setback,mandrel,tail_fraction in product(layers,(0.,40.,80.,120.),mandrels,(0.,1.)):
            if not min_m<=mandrel<=max_m:continue
            v=_layer(port,height,inset,setback,mandrel,tail_fraction,face,origin)
            if v is not None:layers[face].append(v);stats['layers']+=1
        for a,b_layer in product(layers['inferior'],layers['superior']):
            bars=a['bars']+b_layer['bars'];ratio=max(_ratio(section,b,height,bars) for section in sections)
            stats['best_relaxed_ratio']=ratio if stats['best_relaxed_ratio'] is None else min(stats['best_relaxed_ratio'],ratio)
            if ratio>1+1e-8:continue
            stats['relaxed_feasible']+=1
            if not _compatible(a['paths'],b_layer['paths'],gap):continue
            stats['internal_compatible']+=1
            options.append(dict(layers=(a,b_layer),paths=a['paths']+b_layer['paths'],bars=bars,ratio=ratio,inset=inset))
    options.sort(key=lambda x:(x['ratio'],x['inset'],sum(v['setback_mm'] for v in x['layers'])))
    retained=[]
    for inset in (0.,20.,40.,60.):retained.extend([o for o in options if o['inset']==inset][:max(1,max_layouts//4)])
    retained.sort(key=lambda x:x['ratio']);stats['retained']=len(retained);stats['retention_truncated']=len(retained)<len(options)
    return retained,stats

def search_layout(ports,height,*,pair_budget=800,max_layouts=60,interport_gap_mm=1.,other_states=(),materials=None):
    height=float(height);gap=float(interport_gap_mm)
    if not isfinite(height) or height<=0 or not isfinite(gap) or gap<0 or type(pair_budget) is not int or not 1<=pair_budget<=5000 or type(max_layouts) is not int or not 4<=max_layouts<=120:raise ValueError('Limites da pesquisa inválidos.')
    r=dict(status='NÃO AVALIÁVEL',scope=SCOPE,adopted=False,ec2_design_eligibility='NÃO',ports=[],pairs_checked=0,pair_budget=pair_budget,interport_gap_mm=gap)
    if not 1<=len(ports)<=2:r['reason']='Pesquisa limitada a uma ou duas entradas.';return r
    try:
        if len({(p['beam'],p['side']) for p in ports})!=len(ports):raise ValueError('Entradas duplicadas.')
        origin=np.asarray(ports[0]['entry']['nominal_xy_m']);groups=[]
        def identity(p):return p['beam'],p['side']
        def geometry(p):return (p['section_width_m'],p['entry']['nominal_xy_m'],p['entry']['cut_xy_m'],p['hook_hypothesis'])
        base={identity(p):p for p in ports};sections={k:[p['section']] for k,p in base.items()}
        for state in other_states:
            index={identity(p):p for p in state}
            if len(index)!=len(state) or set(index)!=set(base):raise ValueError('Cobertura de entradas incompatível entre variantes.')
            for k,p in index.items():
                if geometry(p)!=geometry(base[k]):raise ValueError('Geometria ou candidato alterado entre variantes.')
                sections[k].append(p['section'])
        r['state_count']=1+len(other_states)
        for p in ports:
            options,stats=_options(p,height,origin,max_layouts=max_layouts,sections=sections[identity(p)]);groups.append(options);r['ports'].append(stats)
        if any(not opts for opts in groups):r['status']='SEM HIPÓTESE INDIVIDUAL NA AMOSTRA — POR VERIFICAR';return r
        combinations=sorted(product(*groups),key=lambda q:max(x['ratio'] for x in q))
        for layout in combinations[:pair_budget]:
            r['pairs_checked']+=1
            if len(layout)==2 and not _compatible(layout[0]['paths'],layout[1]['paths'],gap):continue
            selected=[]
            for p,o in zip(ports,layout):
                ratios=[];witnesses=[]
                for section in sections[identity(p)]:
                    target=[section[k] for k in ('N_kN','Mt_kNm','Mz_kNm')]
                    lp=relaxed_bar_equilibrium(*target,p['section_width_m'],height,o['bars'])
                    if not lp['relaxed_within_limits']:raise ValueError('Certificado independente incompatível.')
                    ratios.append(lp['min_peak_ratio'])
                    if materials is not None:
                        from .section_biaxial import check_biaxial
                        phi=float(p['hook_hypothesis']['phi_mm']);area=pi*phi**2/4
                        try:
                            c=check_biaxial(1000*p['section_width_m'],1000*height,[(1000*y,1000*z,area) for y,z,_ in o['bars']],materials,target)
                            demands=np.maximum(0.,-np.asarray(c['steel_compression_MPa']))*area/1000
                            bond=float(np.max(demands/np.array([cap for _,_,cap in o['bars']])))
                            witnesses.append(dict(status=c['status'],equilibrium_ok=c['equilibrium_ok'],strain_domain_ok=c['strain_domain_ok'],tension_to_hypothetical_limit=bond,compatible_witness=bool(c['equilibrium_ok'] and c['strain_domain_ok'] and bond<=1+1e-8)))
                        except (ValueError,TypeError,ArithmeticError,RuntimeError) as exc:witnesses.append(dict(status='NÃO AVALIÁVEL',reason=str(exc),compatible_witness=False))
                if abs(max(ratios)-o['ratio'])>1e-7:raise ValueError('Certificado independente incompatível.')
                selected.append(dict(beam=p['beam'],side=p['side'],inset_mm=o['inset'],relaxed_ratio=max(ratios),state_ratios=ratios,section_witnesses=witnesses,layers=[{k:v for k,v in a.items() if k not in ('bars','paths')} for a in o['layers']]))
            r.update(status='HIPÓTESE GEOMÉTRICA E RELAXADA — POR VERIFICAR',selected=selected);return r
        r.update(status='SEM HIPÓTESE CONJUNTA NA AMOSTRA — POR VERIFICAR',budget_exhausted=len(combinations)>pair_budget,retention_truncated=any(s.get('retention_truncated',False) for s in r['ports']))
    except (ValueError,TypeError,KeyError,ArithmeticError,RuntimeError) as exc:r.update(reason=str(exc))
    return r
