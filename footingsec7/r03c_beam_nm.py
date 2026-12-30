"""Optional R03C rectangular beam N-My screen. N positive in tension.
Manual symmetric layers or automatic one- or two-layer faces. No global safety approval.
"""
import numpy as np
from .r03c_output import beam_stations, COMPONENTS
from .r03c_section_resistance import resistance


def screen_beams(analyses, options, material, weight, *, fyk=None, fck=None, limits=None):
    if not isinstance(options, dict) or not options or not analyses:
        raise ValueError('Expected beam names and symmetric layer candidates')
    states = {name: [] for name in options}
    service_rows={n:[] for n in options}
    dimensions = {}
    for mesh, project in analyses.items():
        seen = set()
        for component in project['components']:
            result = component['analysis']
            for beam in result['beam_geometry']:
                name = beam['name']
                if name not in states:
                    continue
                dims = tuple(beam[k] for k in ('clear_length','b','h'))
                if name in seen or dimensions.setdefault(name, dims) != dims:
                    raise ValueError('Inconsistent beam geometry: '+name)
                seen.add(name)
                start = len(states[name])
                for row in result['variants']:
                    if row['kind'] != 'ELU' and (limits is None or row['kind'] not in ('ELS_C','ELS_QP')):
                        continue
                    auto=options[name].get('auto',{}) if isinstance(options[name],dict) else {}
                    divisions=auto.get('biaxial_divisions',1) if isinstance(auto,dict) else 1
                    stations = beam_stations(row['beams'][name], *dims, weight, row['factor'],divisions=divisions)
                    moments=[float(a[4]) for _,a in stations]
                    span=dict(positive=max(0.,max(moments)),negative=max(0.,-min(moments)))
                    for x, actions in stations:
                        target=states if row['kind']=='ELU' else service_rows
                        target[name].append(dict(kind=row['kind'],span_moments=span,mesh=mesh, case=row['case'], variant=row['tag'],
                            weight_factor=row['factor'], x_m=float(x),
                            actions=dict(zip(COMPONENTS, map(float, actions)))))
                if len(states[name]) == start:
                    raise ValueError('Missing ELU actions: '+name)
        if seen != set(options):
            raise ValueError('Missing beam in mesh '+str(mesh))
    def evaluate(name,beam,keep_diagnostics=True):
        if fck is not None:
            from .r03c_beam_vt import screen_vt
            label=beam['least_area_nm']
            if label and 'constraints' in beam:
                beam['vt']=screen_vt(states[name],dimensions[name],beam['candidates'][label],
                                     beam['constraints'],material,fck,fyk)
                from .r03c_beam_cage import screen_cage
                beam['cage_vt']=screen_cage(states[name],dimensions[name],beam['candidates'][label],
                    beam['constraints'],material,fck,fyk,beam['vt'])
        if limits is not None:
            from .r03c_beam_service import screen_service
            label=beam['least_area_nm']
            section=beam['candidates'].get(label) if 'constraints' in beam else None
            beam['service']=screen_service(service_rows[name],dimensions[name],section,material,limits,analyses)

        if fck is not None and 'biaxial_divisions' in beam.get('constraints',{}):
            # Preserve the first layout's complete evidence if no alternative passes.
            if not keep_diagnostics and beam['service']['status']!='screening_only':
                return
            from .r03c_beam_biaxial import audit
            beam['biaxial']=audit(states[name],dimensions[name],beam,material,fck,fyk)

    checks={}
    for name,opt in options.items():
        rows,dims=states[name],dimensions[name]
        if isinstance(opt,dict) and set(opt)=={'auto'}:
            cfg=opt['auto']
            budget=cfg.get('search_limit',1) if isinstance(cfg,dict) else 1
            if type(budget) is not int or budget<1:
                raise ValueError('Invalid search_limit')
            if budget>1 and (limits is None or fck is None):
                raise ValueError('Combined search requires limits and fck')
            beam=_auto(rows,dims,cfg,material,fyk,lambda trial,first:evaluate(name,trial,first),budget)
        else:
            beam=_screen(rows,dims,opt,material)
        if not beam.get('search'):
            evaluate(name,beam)
        from .r03c_beam_summary import assessment
        beam['assessment']=assessment(beam)
        if beam['assessment']=='rejected':
            beam['status']='combined_not_demonstrated'
        checks[name]=beam
    return checks


def _screen(rows, dims, candidates, material):
    _, width, height = dims
    h = height*1000
    if not isinstance(candidates, dict) or not candidates:
        raise ValueError('Empty symmetric beam catalogue')
    axial = np.array([r['actions']['N'] for r in rows])
    moment = np.abs([r['actions']['My'] for r in rows])
    checks = {}
    for label, layer in candidates.items():
        if not label or not isinstance(layer, dict) or set(layer) != {'As_face_mm2','axis_mm'}:
            raise ValueError('Expected area per face and layer axis from nearest face')
        area, axis = layer['As_face_mm2'], layer['axis_mm']
        if not all(type(v) in (float,int) and np.isfinite(v) and v>0 for v in (axis,area)) or axis>=h/2:
            raise ValueError('Invalid symmetric beam layer')
        # Scale the one-metre strip to the actual section width (metres).
        n,m = resistance(h,[axis,h-axis],[area/width]*2,material)
        n,m = n*width,m*width
        mr = np.interp(axial,n,m)
        invalid = (axial<n[0]) | (axial>n[-1]) | (mr<0) | ((mr==0)&(moment>0))
        ratio = np.divide(moment,mr,out=np.zeros_like(moment),where=mr>0)
        i = int(np.flatnonzero(invalid)[0] if invalid.any() else ratio.argmax())
        checks[label] = dict(**layer, governing=rows[i], states=len(rows),
            invalid_states=int(invalid.sum()), MR_at_N_kNm=None if invalid[i] else float(mr[i]),
            moment_ratio=None if invalid[i] else float(ratio[i]),
            within_nm=bool(not invalid.any() and ratio[i]<=1))
    passing = [k for k,v in checks.items() if v['within_nm']]
    return dict(candidates=checks, least_area_nm=min(passing,
        key=lambda k:(checks[k]['As_face_mm2'],k),default=None), design_eligible=False)


def _auto(rows,dims,cfg,material,fyk,evaluate=None,budget=1,*,audit=None,review=None):
    """Outer row first, optional aligned second row. Positive local My puts the upper face in tension."""
    required={'cover_mm','stirrup_mm','aggregate_mm'}
    if not isinstance(cfg,dict) or not required<=cfg.keys() or cfg.keys()-required-{'min_pitch_mm','diameters','biaxial_divisions','search_limit','inner_tie','double_layer','cot_theta'}:
        raise ValueError('Specify cover, stirrup and aggregate for beam selection')
    double=cfg.get('double_layer',False)
    if type(double) is not bool:
        raise ValueError('Invalid double_layer')
    if type(cfg.get('inner_tie',False)) is not bool:
        raise ValueError('Invalid inner_tie')
    cover,link,agg,pitch=(cfg['cover_mm'],cfg['stirrup_mm'],cfg['aggregate_mm'],cfg.get('min_pitch_mm',100))
    if not all(type(v) in (float,int) and np.isfinite(v) and v>0 for v in (cover,link,agg,pitch,fyk)) or pitch<100:
        raise ValueError('Invalid beam dimensions, fyk or spacing')
    dias=cfg.get('diameters',[10,12,16,20,25])
    if not isinstance(dias,list) or not dias or any(d not in (10,12,16,20,25,32) for d in dias):
        raise ValueError('Unsupported bar catalogue')
    b,h=dims[1]*1000,dims[2]*1000
    layers=[]
    for d in sorted(set(dias)):
        axis=cover+link+d/2
        span=b-2*axis
        if axis>=h/2 or span<pitch:
            continue
        minimum=max(.26*material.fct/fyk,.0013)*b*(h-axis)
        for count in range(2,2+int(span//max(pitch,d+max(20,d,agg+5)))):
            area=float(np.pi*d*d*count/4)
            if minimum<=area<=.04*b*h:
                layers.append(dict(count=count,diameter_mm=d,axis_mm=axis,area_mm2=area,
                                   minimum_mm2=minimum,pitch_mm=span/(count-1)))
    if double:
        for outer in layers.copy():
            dia=outer['diameter_mm']
            shift=max(pitch,dia+max(20,dia,agg+5))
            if outer['axis_mm']+shift>=h/2:
                continue
            for n in (outer['count']-2,outer['count']):
                if n<1:
                    continue
                inner=dict(outer,count=n,axis_mm=outer['axis_mm']+shift,
                           area_mm2=n*np.pi*dia**2/4)
                total=outer['area_mm2']+inner['area_mm2']
                if total<=.04*b*h:
                    layers.append(dict(outer,layers=[outer,inner],area_mm2=total,
                                       axis_mm=outer['axis_mm']+shift*inner['area_mm2']/total))
    if audit is not None:
        from .r03c_catalogue_audit import compare
        audit.update(compare(rows,dims,material,layers,pitch,agg,review,cot=cfg.get('cot_theta',2.)))
    pairs=[]
    for top in layers:
        for bot in layers:
            dt,db=top['diameter_mm'],bot['diameter_mm']
            if h-2*(cover+link)-dt-db<max(20,dt,db,agg+5):
                continue
            stacked='layers' in top or 'layers' in bot
            gap=h-sum(face.get('layers',[face])[-1]['axis_mm'] for face in (top,bot))
            if gap<max(pitch,(dt+db)/2+max(20,dt,db,agg+5)):
                continue
            total=top['area_mm2']+bot['area_mm2']
            pairs.append(((max(dt,db)==32,stacked,total,top['count']+bot['count']),top,bot))
    axial=np.array([r['actions']['N'] for r in rows])
    moment=np.array([r['actions']['My'] for r in rows])
    result=dict(candidates={},least_area_nm=None,design_eligible=False,checked=0,
                status='no_feasible_layout',constraints=cfg,
                screening_counts=dict(axial_domain=0,moment=0,reserve=0,admitted=0))
    closest=None
    initial=None
    attempts=[]
    for _,top,bot in sorted(pairs,key=lambda p:p[0]):
        result['checked']+=1
        result['status']='no_passing_layout'
        def capacity(compressed,tension):
            from .r03c_beam_reserve import layer_resistance
            n,m=layer_resistance(h,dims[1],compressed,tension,material)
            return np.interp(axial,n*dims[1],m*dims[1],left=np.nan,right=np.nan)
        upper=capacity(bot,top)
        lower=capacity(top,bot) if top!=bot else upper
        # Require a positive reserve in both directions at this axial load.
        if not (np.all(upper>0) and np.all(lower>0)):
            result['screening_counts']['axial_domain']+=1
            continue
        mr=np.where(moment>=0,upper,lower)
        ratio=np.abs(moment)/mr
        i=int(ratio.argmax())
        if ratio[i]>1:
            # Minimise the worst concomitant N-My ratio over rejected pairs.
            if closest is None or ratio[i]<closest['moment_ratio']:
                closest=dict(top=top,bottom=bot,governing=rows[i],
                             MR_at_N_kNm=float(mr[i]),moment_ratio=float(ratio[i]),
                             within_nm=False,design_eligible=False)
            result['screening_counts']['moment']+=1
            continue
        from .r03c_beam_reserve import reserve
        combined=reserve(rows,dims,top,bot,material,cfg.get('cot_theta',2.))
        if combined is None:
            result['screening_counts']['reserve']+=1
            continue
        result['screening_counts']['admitted']+=1
        def name(layer):
            return ' + '.join(f"{row['count']}Ø{row['diameter_mm']}" for row in layer.get('layers',[layer]))
        label=f"Sup. {name(top)} / Inf. {name(bot)}"
        result['candidates'][label]=dict(reserve=combined,top=top,bottom=bot,governing=rows[i],states=len(rows),
            invalid_states=0,MR_at_N_kNm=float(mr[i]),moment_ratio=float(ratio[i]),within_nm=True)
        result.update(status='screening_only',least_area_nm=label)
        if budget==1:
            break
        trial=dict(result,candidates={label:result['candidates'].pop(label)})
        evaluate(trial,initial is None)
        if initial is None:
            initial=trial
        failures=[]
        if not trial['cage_vt']['links']:
            failures.append('Vy-Vz-T')
        if trial['service']['status']!='screening_only':
            failures.append('ELS')
        if 'biaxial' in trial and trial['biaxial']['status']!='sampled_equilibrium':
            failures.append('N-My-Mz')
        details=list(trial['cage_vt']['issues'])
        service=trial['service']
        if service['status']=='not_assessed':
            details.append(service['reason'])
        for check in service['checks'].values():
            if check['ratio']>1:
                face='sup.' if check['face']=='top' else 'inf.'
                criterion={'sigma_c_C':'Betão CAR','sigma_c_QP':'Betão QP',
                           'sigma_s_C':'Aço CAR','wk_QP':'Fendas QP'}[check['check']]
                details.append(f"{criterion} {face} {check['ratio']:.1%}")
        if 'N-My-Mz' in failures:
            details.append(trial['biaxial'].get('reason','Equilíbrio biaxial não demonstrado'))
        attempts.append(dict(label=label,failures=failures,details=details,
                             biaxial_skipped='biaxial_divisions' in cfg and 'biaxial' not in trial))
        if not failures:
            trial['search']=dict(status='screening_only',attempts=attempts,selected=label)
            return trial
        if len(attempts)>=budget:
            break
    if initial is not None:
        initial.update(checked=result['checked'],status='combined_not_demonstrated',
                       search=dict(status='limit_reached' if len(attempts)>=budget else 'exhausted',
                                   attempts=attempts,selected=None))
        return initial
    if closest is not None and not result['screening_counts']['reserve']:
        result['closest_rejected_nm']=closest
    return result
