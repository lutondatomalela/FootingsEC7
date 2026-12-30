"""Experimental Vy/Vz/T envelope. Internal legs never replace the closed perimeter."""
from math import pi, sqrt, hypot


def screen_cage(rows,dims,section,cfg,mat,fck,fyk,vt,*,fixed_side=None):
    b,h=dims[1]*1000,dims[2]*1000
    dia=cfg['stirrup_mm']
    cover=cfg['cover_mm']
    top,bot=section['top'],section['bottom']
    dz=h-max(top['axis_mm'],bot['axis_mm'])
    faces=(top,bot)
    top,bot=(face.get('layers',[face])[0] for face in faces)
    axis=max(top['axis_mm'],bot['axis_mm'])
    dy=b-axis
    cot=vt['cot_theta']
    ak=vt['Ak_mm2']
    t=vt['t_eff_mm']
    vymax=vt['VRd_max_kN']*h*dy/(b*dz)
    def state(row):
        a=row['actions']
        vy,vz,tor=abs(a['Vy']),abs(a['Vz']),abs(a['T'])
        flow=tor*1e6/(2*ak*mat.fyd*cot)
        return dict(trace=row,ratio=vy/vymax+vz/vt['VRd_max_kN']+tor/vt['TRd_max_kNm'],
                    flow=flow,sy=vy*1e3/(.9*dy*mat.fyd*cot),sz=vz*1e3/(.9*dz*mat.fyd*cot),
                    side_mm2=flow*cot*cot*(h-t)+.5*vy*1e3*cot/mat.fyd)
    states=list(map(state,rows))
    strut=max(states,key=lambda x:x['ratio'])
    side=max(states,key=lambda x:x['side_mm2'])
    need=side['side_mm2']
    # Extra steel on each side, without credit for corner bars or Mz resistance.
    span=h-top['axis_mm']-bot['axis_mm']
    active_y=any(s['sy']>0 for s in states)
    counts=(2,3,4,6,8) if cfg.get('inner_tie') else (2,4,6,8)
    sides=[]
    if need>0:
        for phi in sorted(set(cfg.get('diameters',[10,12,16,20,25]))):
            if cover+dia+phi/2>axis:continue  # preserve assumed wall thickness
            for n in range(1,int(span//cfg.get('min_pitch_mm',100))):
                if active_y and not any((h-2*cover-dia)/(k-1)<=min(.75*dy,600) for k in counts if k==2 or k==n+2):continue
                pitch=span/(n+1)
                # Check all lateral bars against the closest inner bar on that side.
                clash=False
                for face in faces:
                    if 'layers' not in face:
                        continue
                    outer,*inner_rows=face['layers']
                    for inner in inner_rows:
                        d=inner['diameter_mm']
                        dx=(d-phi)/2+(outer['count']-inner['count'])*outer['pitch_mm']/2
                        required=max(cfg.get('min_pitch_mm',100),(d+phi)/2+max(20,d,phi,cfg['aggregate_mm']+5))
                        if any(hypot(dx,inner['axis_mm']-outer['axis_mm']-i*pitch)<required for i in range(1,n+1)):
                            clash=True
                            break
                if clash:continue
                area=n*pi*phi**2/4
                gap=max(phi,top['diameter_mm'],bot['diameter_mm'])
                if (need<=area<=.04*b*h and pitch-gap>=max(20,gap,cfg['aggregate_mm']+5)
                        and pitch<=350):
                    sides.append((phi==32,area,n,phi,pitch))
    # A smaller steel area may preclude an intermediate horizontal leg.
    # Retain catalogue preferences, but rank only constructible link layouts.
    def check_layout(candidate):
        layout=None
        if candidate is not None:
            _,area,n,phi,pitch=candidate
            layout=dict(count=n,diameter_mm=phi,pitch_mm=pitch,area_mm2=area)
            if any('layers' in face for face in faces):
                layout['start_axis_mm']=top['axis_mm']
        issues=[]
        if need and not layout:issues.append('Sem solução lateral no catálogo')
        if strut['ratio']>1:issues.append('Interação das escoras superior a 1')
        max_pitch=min(vt['max_pitch_mm'],.75*dy if active_y else 200)
        def legs(direction,depth,width,extent,available):
            options=[]
            for n in counts:
                if n>available or extent/(n-1)>min(.75*depth,600):continue
                if n>2:
                    if n!=available:continue
                    if direction=='sz' and (top['count']!=bot['count'] or top['axis_mm']!=bot['axis_mm']):continue
                    first=axis-cover-dia/2
                    if direction=='sy':
                        spacing=span/(n-1)+first
                    else:
                        spacing=top['pitch_mm']+first
                    if n==3:
                        # Tangent to the centre bar, not coincident with its axis.
                        phi=top['diameter_mm'] if direction=='sz' else layout['diameter_mm']
                        offset=(phi+dia)/2
                        spacing+=offset
                        if extent/2-offset-dia<max(20,dia,cfg['aggregate_mm']+5):continue
                    if spacing>min(.75*depth,600):continue
                def required(s):
                    # Full torsion flow on each outer leg plus equal share of shear.
                    return max(.08*sqrt(fck)*width/(fyk*n),s[direction]/n+s['flow'])
                governing=max(states,key=required)
                options.append((n,required(governing),governing))
            return options
        vertical=legs('sz',dz,b,b-2*cover-dia,min(top['count'],bot['count']))
        horizontal=legs('sy',dy,h,h-2*cover-dia,2+(layout['count'] if layout else 0)) if active_y else [
            (2,max(s['flow'] for s in states),max(states,key=lambda s:s['flow']))]
        choices=[]
        for step in (200,175,150,125,100):
            if step>max_pitch or step-dia<max(20,dia,cfg['aggregate_mm']+5):continue
            provided=pi*dia**2/(4*step)
            for nv,rv,gv in vertical:
                for nh,rh,gh in horizontal:
                    if provided>=max(rv,rh):
                        choices.append(((nv*h+nh*b)/step,-step,nv,nh,rv,rh,gv,gh))
        links=None
        if not vertical:issues.append('Sem ramos verticais compatíveis com os varões e o afastamento')
        if not horizontal:issues.append('Sem ramos horizontais compatíveis com os varões e o afastamento')
        if not choices and vertical and horizontal:
            issues.append('Sem passo admissível para a armadura transversal necessária')
        if not issues:
            _,neg,nv,nh,rv,rh,gv,gh=min(choices,key=lambda p:p[:4])
            links=dict(vertical=nv,horizontal=nh,pitch_mm=-neg,diameter_mm=dia,
                       vertical_required_per_leg_mm2_m=rv*1000,horizontal_required_per_leg_mm2_m=rh*1000,
                       vertical_state=gv,horizontal_state=gh,
                       inner_tie_vertical=nv==3,inner_tie_horizontal=nh==3)
            if nv==3:
                links['vertical_gap_mm']=(b-2*cover-dia+top['diameter_mm']+dia)/2
            if nh==3:
                links['horizontal_gap_mm']=span/2+axis-cover+layout['diameter_mm']/2
        return dict(design_eligible=False,side=layout,side_state=side,links=links,issues=issues,
                    strut=strut,VyRd_max_kN=vymax,detailing_pending=True)

    if fixed_side is not None:
        count,diameter=fixed_side
        if type(count)!=int or count<1 or type(diameter)!=int or diameter<1:
            raise ValueError('Invalid fixed lateral layout')
        sides=[s for s in sides if s[2:4]==(count,diameter)]
        if not sides:
            raise ValueError('Fixed lateral layout unavailable')
    first = None
    for candidate in sorted(sides) or [None]:
        result = check_layout(candidate)
        if result['links'] is not None:
            return result
        if first is None:
            first = result
        if strut['ratio'] > 1 or not active_y:
            break
    return first
