"""Bounded geometry search: preserve steel and recheck anchorage after every end setback.

No change to steel diameter, pitch, vertical coordinates, count or load. A
favourable geometric candidate does not qualify bond/region D/actual detailing.
"""
from math import floor, isfinite
from itertools import product
from .cage_geometry import audit_cage
from .anchorage_bend import screen_bend_90
from .calculation_progress import checkpoint


def search_cage(geo,mat,steel,details,all_checks,*,max_trials=128):
    if type(max_trials) is not int or not 1<=max_trials<=256:raise ValueError('Orçamento de gaiola inválido.')
    base=audit_cage(geo,mat,steel,details)
    # Never discard a rejected or missing detail by replacing it with a straight bar.
    if not details or not all(d.get('geometry_screen_satisfied') for d in details):
        return dict(status='POR VERIFICAR',reason='Nem todas as dobras iniciais são geometricamente viáveis.',baseline_clashes=len(base['clashes']),trials=0)
    def rank(c):return (len(c['clashes']),len(c['uncertain']))
    best=base;best_details=details;trials=1;best_setbacks=(0.,0.);best_phases=(0.,0.);best_individual=[]
    # Move the grid only within the residual strip at the perimeter and keep
    # the distance from the design cover line no greater than half a pitch.
    offsets=[]
    for axis,wide in [('x',geo.L),('y',geo.B)]:
        s=steel[axis];phi=float(s['bar_diameter_mm']);pitch=float(s['bar_spacing_mm'])
        span=1000*(wide-2*geo.c_nom)-phi;n=floor(span/pitch+1e-8)+1
        rem=max(0.,span-(n-1)*pitch);m=max(0.,min(rem/2,(pitch-rem)/2))
        offsets.append(sorted(set([0.,-m,m,-m/2,m/2]),key=lambda v:(abs(v),v)))
    phases=sorted(product(*offsets),key=lambda p:(sum(abs(v) for v in p),p))
    # First try an exact grid shift, then independent longitudinal end recesses.
    # All force samples are re-evaluated at the shortened end, using the same
    # conservative mandrel and adhesion rules as the original detail.
    options=[(0.,0.)]+[(float(s),0.) for s in (10,20,30,40,50,60,80,100)]+[(0.,float(s)) for s in (10,20,30,40,50,60,80,100)]+[(float(s),float(s)) for s in (20,40,60,80,100)]
    def candidate(sx,sy):
        rows=[]
        for old in details:
            axis,side=old['axis'],old['side'];a=steel[axis];b=steel['y' if axis=='x' else 'x'];checks=all_checks.get((axis,side),[])
            if not checks:return None
            r=screen_bend_90(geo,mat,phi=a['bar_diameter_mm'],spacing=a['bar_spacing_mm'],d_mm=a['d_mm'],other_phi=b['bar_diameter_mm'],checks=checks,setback_mm=sx if axis=='x' else sy)
            if not r['geometry_screen_satisfied']:return None
            rows.append({**old,**r})
        return rows
    # Interleave shifts and setbacks so the bounded search explores both.
    candidates=[(v,p) for v in options for p in phases if v!=(0.,0.) or p!=(0.,0.)]
    candidates.sort(key=lambda t:(t[1]!=(0.,0.) and t[0]!=(0.,0.),sum(t[0])+sum(abs(x) for x in t[1]),sum(t[0]),t))
    cache={}
    for (sx,sy),(px,py) in candidates:
        if trials>=max(1,max_trials//2) or rank(best)==(0,0):break
        checkpoint()
        if (sx,sy) not in cache:cache[(sx,sy)]=candidate(sx,sy)
        ds=cache[(sx,sy)]
        if ds is None:continue
        try:c=audit_cage(geo,mat,steel,ds,phases={('x','inferior'):px,('y','inferior'):py})
        except ValueError:continue
        trials+=1
        if rank(c)<rank(best):best,best_details,best_setbacks,best_phases=c,ds,(sx,sy),(px,py)
    # Corner-specific bending lengths: the outermost bars are often the only
    # remaining clashes. Keep the full set of tensile samples for EACH modified
    # bar, including conservative Fbt, rather than reducing force at corners.
    if rank(best)!=(0,0) and trials<max_trials:
        seed_details=best_details;seed_phases=best_phases
        counts={v['axis']:v['count'] for v in best['layouts'] if v['face']=='inferior'}
        for axis in ('x','y'):
            if rank(best)==(0,0) or trials>=max_trials:break
            a=steel[axis];b=steel['y' if axis=='x' else 'x']
            for extra in range(5,101,5):
                if trials>=max_trials or rank(best)==(0,0):break
                overrides={};individual=[];valid=True
                for old in seed_details:
                    if old['axis']!=axis:continue
                    side=old['side'];recess=float(old.get('setback_mm',0.))+extra
                    r=screen_bend_90(geo,mat,phi=a['bar_diameter_mm'],spacing=a['bar_spacing_mm'],d_mm=a['d_mm'],other_phi=b['bar_diameter_mm'],checks=all_checks[axis,side],setback_mm=recess)
                    if not r['geometry_screen_satisfied']:valid=False;break
                    for j in sorted({0,counts[axis]-1}):
                        overrides[axis,side,j]=r;individual.append(dict(axis=axis,side=side,bar_index=j+1,**r))
                if not valid or not overrides:continue
                checkpoint()
                try:c=audit_cage(geo,mat,steel,seed_details,phases={('x','inferior'):seed_phases[0],('y','inferior'):seed_phases[1]},bar_bends=overrides)
                except ValueError:continue
                trials+=1
                if rank(c)<rank(best):best,best_details,best_individual=c,seed_details,individual
    return dict(status='CANDIDATO GEOMÉTRICO — POR VERIFICAR' if rank(best)==(0,0) else 'CANDIDATO DESFAVORÁVEL OU INCERTO',baseline_clashes=len(base['clashes']),baseline_uncertain=len(base['uncertain']),trials=trials,trial_limit=max_trials,setbacks_mm=dict(zip(('x','y'),best_setbacks)),bottom_grid_phases_mm=dict(zip(('x','y'),best_phases)),best=best,details=best_details,individual_details=best_individual,reason='Procura limitada, sem alterar diâmetros, espaçamentos, níveis, número de varões ou ações. Todos os comprimentos das dobras ensaiadas são recalculados. Não verifica arranques, ligação a vigas, armadura de dispersão, tolerâncias ou qualificação integral.')
