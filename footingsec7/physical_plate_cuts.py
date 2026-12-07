"""Conservative full-plate cuts, including oblique wall planes and external beams.

This is continuous reconstruction on verified tributary cells, not recovery of
local shell stress or a beam+plate composite section. Cartesian wrench order
Fx,Fy,Fz,Mx,My,Mz, force upward positive. No EC2 resistance inferred.
"""
from collections import defaultdict
from math import hypot, isfinite, cos, sin, radians
import numpy as np
import shapely
from shapely.geometry import Point, LineString, Polygon
from .network_punching import tributaries, _local, _supports, _global_support
from .punching_mesh import physical_base
from .foundation_network import NetworkPad
from .network_opensees3d import NetworkSpatialAction
from .extended import ExtendedProject
from .calculation_progress import checkpoint, report

EPS=1e-8
SCOPE='Corte integral da placa física, incluindo fontes e extremos de vigas; resultante não é esforço local de parede nem secção composta. Sem aprovação EC2.'


def _global(p,x,y):
    a=radians(p.angle_deg);return p.x+cos(a)*x-sin(a)*y,p.y+sin(a)*x+cos(a)*y


def _wrench(force,couple,xy):
    f=np.asarray(force,dtype=float);m=np.asarray(couple,dtype=float)
    return np.r_[f,m+np.cross([xy[0],xy[1],0.],f)]


def _source_wrench(s,xy,fraction):
    return fraction*_wrench([s.Hx_kN,s.Hy_kN,-s.N_kN],[-s.Mx_kNm,s.My_kNm,s.Mz_kNm],xy)


class PlateField:
    def __init__(self,p,case,sources):
        self.p=p;self.case=case;self.base=physical_base(p)
        if case.status!='VERIFICAR':raise ValueError('Resposta MEF não aceite.')
        self.rows=[r for r in case.contact_points if r['pad']==p.name]
        if not self.rows or not sources:raise ValueError('Sem contacto ou fontes físicas rastreadas.')
        if any(s.pad!=p.name or s.case!=case.case or s.kind!=case.kind for s in sources):raise ValueError('Fontes de outro elemento/caso.')
        if any(not np.isfinite([s.N_kN,s.Hx_kN,s.Hy_kN,s.Mx_kNm,s.My_kNm,s.Mz_kNm,s.x1,s.y1,s.x2,s.y2]).all() for s in sources):raise ValueError('Fonte física não finita.')
        self.sources=sources;self.xy=np.asarray([(r['x_m']-p.x,r['y_m']-p.y) for r in self.rows])
        try:_,cells,q,R=tributaries(p,self.rows)
        except ValueError:
            mesh=case.horizontal_audit.get('punching_mesh',{}).get(p.name)
            if mesh is None:raise
            _,cells,q,R=tributaries(p,self.rows,mesh)
        self.cells=cells;self.q=q;self.R=R;self.area=shapely.area(cells)
        self.horizontal=case.horizontal_audit.get('contact_method') in ('Contact3D','ASDimplex') and all('soil_Rx_kN' in r and 'soil_Ry_kN' in r for r in self.rows)
        self.density=np.c_[[r.get('soil_Rx_kN',0)/a for r,a in zip(self.rows,self.area)],[r.get('soil_Ry_kN',0)/a for r,a in zip(self.rows,self.area)],q]
        self.points=[];self.lines=[];self.areas=[]
        for s in sources:
            if s.shape=='area':
                if abs(s.Mx_kNm)+abs(s.My_kNm)>EPS:raise ValueError('Momento de área não suportado.')
                self.areas.append(s)
            elif s.shape=='point':self.points.append((Point(_local(p,s.x1,s.y1)),s.source,np.array([s.Hx_kN,s.Hy_kN,-s.N_kN,-s.Mx_kNm,s.My_kNm,s.Mz_kNm])))
            elif s.shape=='line':
                line=LineString([_local(p,s.x1,s.y1),_local(p,s.x2,s.y2)])
                if line.length<=EPS:raise ValueError('Troço nulo.')
                self.lines.append((line,s))
            else:raise ValueError('Forma de ação desconhecida.')
        for b in case.beam_actions:
            if p.name not in (b.get('start'),b.get('end')):continue
            if b.get('internal_rib'):raise ValueError('Nervura incremental: transferência distribuída requer recuperação composta.')
            for end,key in [('A','start'),('B','end')]:
                if b[key]!=p.name:continue
                f=np.asarray(b.get('global_force_'+end,[]),dtype=float)
                if f.shape!=(6,) or not np.isfinite(f).all():raise ValueError('Força de extremidade de viga indisponível.')
                self.points.append((Point(_local(p,*b['global_'+end])),'VIGA:'+str(b.get('name')),-f))
        if any(not self.base.buffer(EPS).covers(g) for g,*_ in self.points+self.lines):raise ValueError('Fonte fora da placa física.')
        if not np.isfinite(self.density).all() or any(not np.isfinite(v).all() for _,_,v in self.points):raise ValueError('Força não finita.')
        self.indices=np.arange(6) if self.horizontal else np.array([2,3,4])
        self.whole=self.integrate(self.base)
        # Independently compare actual spring-node resultant, not reconstructed centroids.
        node_ground=np.sum([_wrench(f*a,[0,0,0],xy) for f,a,xy in zip(self.density,self.area,self.xy)],axis=0)
        discrete=node_ground+self.whole['applied']
        force_scale=max(1.,sum(np.linalg.norm(f*a) for f,a in zip(self.density,self.area)),sum(abs(s.N_kN)+abs(s.Hx_kN)+abs(s.Hy_kN) for s in sources),sum(np.linalg.norm(v[:3]) for _,_,v in self.points))
        moment_scale=max(1.,force_scale*max(p.B,p.L),sum(abs(s.Mx_kNm)+abs(s.My_kNm)+abs(s.Mz_kNm) for s in sources))
        self.tol=np.array([max(1e-5,1e-7*force_scale)]*3+[max(1e-5,1e-7*moment_scale)]*3)
        self.discrete=discrete
        self.reconstruction=self.whole['ground']-node_ground
        if np.any(abs(discrete[self.indices])>self.tol[self.indices]):raise ValueError('Equilíbrio discreto da placa não satisfeito; confirmar interfaces/cargas.')

    def _xy(self,geom):
        x,y=_global(self.p,geom.x,geom.y);return x-self.p.x,y-self.p.y

    def integrate(self,region):
        inter=shapely.intersection(self.cells,region);area=shapely.area(inter);mask=area>0
        if abs(sum(area)-region.area)>max(1e-8,1e-7*region.area):raise ValueError('Área tributária não conservada.')
        cent=shapely.centroid(inter[mask]);a=radians(self.p.angle_deg);x=cos(a)*shapely.get_x(cent)-sin(a)*shapely.get_y(cent);y=sin(a)*shapely.get_x(cent)+cos(a)*shapely.get_y(cent)
        f=self.density[mask]*area[mask,None]
        ground=np.r_[f.sum(axis=0),sum(y*f[:,2]),-sum(x*f[:,2]),sum(x*f[:,1]-y*f[:,0])]
        applied=np.zeros(6);included=[]
        if region.area>EPS:
            for s in self.areas:applied+=_source_wrench(s,self._xy(region.centroid),region.area/self.base.area)
        for point,label,v in self.points:
            if region.buffer(EPS).covers(point):
                applied+=_wrench(v[:3],v[3:],self._xy(point));included.append(label)
        for line,s in self.lines:
            part=line.intersection(region)
            if part.length>EPS:
                applied+=_source_wrench(s,self._xy(part.centroid),part.length/line.length);included.append(s.source)
        return dict(ground=ground,applied=applied,total=ground+applied,area=float(region.area),included=included)

    def cut(self,origin_global,normal_global):
        """Two complementary half-plates about one infinite physical cut."""
        n=np.array(normal_global,dtype=float);o=np.asarray(origin_global,dtype=float)
        if n.shape!=(2,) or o.shape!=(2,) or not np.isfinite(np.r_[n,o]).all() or np.linalg.norm(n)<=EPS:raise ValueError('Plano de corte inválido.')
        n/=np.linalg.norm(n);a=radians(self.p.angle_deg);c,s=cos(a),sin(a);rot=np.array([[c,s],[-s,c]])
        localn=rot@n;localo=np.asarray(_local(self.p,*o));t=np.array([-localn[1],localn[0]])
        span=max(np.linalg.norm(np.asarray(x)-localo) for x in self.base.exterior.coords)+1.
        line=LineString([localo-span*t,localo+span*t]);chord=line.intersection(self.base).difference(self.base.boundary)
        if chord.length<=EPS:return dict(status='SEM CORTE INTERIOR',reason='Plano fora da placa ou coincidente com bordo livre.')
        conflicts=[label for point,label,_ in self.points if point.distance(line)<=EPS]
        conflicts += [s.source for g,s in self.lines if g.intersection(line).length>EPS]
        if conflicts:return dict(status='NÃO AVALIÁVEL',reason='Carga concentrada coincidente com corte; não repartir arbitrariamente.',interferences=sorted(set(conflicts)))
        sides=[]
        for sign in (-1,1):
            half=Polygon([localo-span*t,localo+span*t,localo+span*t+sign*span*localn,localo-span*t+sign*span*localn]);region=self.base.intersection(half)
            if region.area<=EPS:return dict(status='SEM CORTE INTERIOR',reason='Uma das partições não tem área interior.')
            sides.append(self.integrate(region))
        closure=sides[0]['total']+sides[1]['total']-self.whole['total']
        if abs(sum(v['area'] for v in sides)-self.base.area)>max(1e-8,1e-7*self.base.area) or np.any(abs(closure[self.indices])>self.tol[self.indices]):raise ValueError('Partições do corte não conservam a resultante.')
        # transport wrenches from plate centre to the same point on the cut.
        delta=o-np.array([self.p.x,self.p.y]);tglobal=np.array([-n[1],n[0]])
        def output(v,sign):
            def shift(w):return np.r_[w[:3],w[3:]-np.cross([*delta,0.],w[:3])]
            w=shift(v['total']);w0=shift(v['ground']);wa=shift(v['applied']);localM=float(w[3:5]@tglobal)
            # Positive sagging = bottom tension for an upward exterior console.
            return dict(side=sign,area_m2=v['area'],wrench_global=[float(x) if i in self.indices else None for i,x in enumerate(w)],ground_Fz_kN=float(w0[2]),applied_Fz_kN=float(wa[2]),V_signed_kN=float(w[2]),M_bottom_signed_kNm=-sign*localM,source_labels=v['included'])
        return dict(status='RESULTANTE — POR VERIFICAR',boundary_required_for_each_side='Oposto do torsor exterior de cada lado; não é fluxo MEF diretamente recuperado.',width_m=float(chord.length),segments=1 if chord.geom_type=='LineString' else len(getattr(chord,'geoms',[])),normal_global=n.tolist(),origin_global_m=o.tolist(),sides=[output(v,s) for v,s in zip(sides,(-1,1))],partition_residual=[float(x) if i in self.indices else None for i,x in enumerate(closure)],crossing_lines=sorted(set(s.source for g,s in self.lines if g.crosses(line))),scope=SCOPE)


def plan_member(p,entry,config,depth,depth_basis='altura útil de referência'):
    """Physical support faces/d cuts in original member axes (not bounding box of union)."""
    out=[];a=radians(p.angle_deg);rot=np.array([[cos(a),-sin(a)],[sin(a),cos(a)]])
    def add(label,center,normal,half,depth,span):
        n=rot@np.asarray(normal,dtype=float);g=np.asarray(_global(p,*center));
        for side in (-1,1):
            for location,away in [('face',0.),('a_d',depth)]:
                o=g+side*(half+away)*n
                out.append(dict(member=p.name,id=f'{label}/{side:+d}/{location}',location=location,side=side,d_reference_m=depth,d_reference_basis=depth_basis,origin_global=o.tolist(),normal_global=n.tolist(),strip_width_m=span,strip_length_m=p.h,strip_axis_aligned=bool(min(abs(normal[0]),abs(normal[1]))<1e-8)))
    for node,(x,y,b,l,shape) in _supports(p,entry,config):
        add('pilar '+node+'/X',(x,y),(1,0),b/2,depth,l);add('pilar '+node+'/Y',(x,y),(0,1),l/2,depth,b)
    if entry['kind']!='isolated':
        ext=ExtendedProject.from_dict(entry['extended']);walls=ext.walls
        if not walls and ext.kind=='strip' and ext.line_cases:
            from .extended import WallSegment
            walls=[WallSegment(ext.wall_x,ext.wall_y-ext.effective_wall_length/2,ext.wall_x,ext.wall_y+ext.effective_wall_length/2,ext.wall_thickness,ext.line_source_id)]
        for i,w in enumerate(walls):
            dx,dy=w.x2-w.x1,w.y2-w.y1;L=hypot(dx,dy)
            if L<=EPS:continue
            add(f'parede {i+1} ({w.source_id})',((w.x1+w.x2)/2,(w.y1+w.y2)/2),(-dy/L,dx/L),w.thickness/2,depth,L)
    return out


def attach_physical_plate_cuts(result,config,entries,project,pads,spatial_sources):
    if config.get('spatial_load_mode')!='physical':return
    # Interface constraints exchange forces not captured by the beam endpoints.
    joined={n for pair in config.get('continuity_pairs',[]) for n in pair}
    owners={m:u['name'] for u in result.union_audit for m in u.get('members',[])}
    byname={e['name']:e for e in entries};sources=defaultdict(list)
    for s in spatial_sources:sources[s.case,s.pad].append(s)
    design={(r['element'],r['section'][0]):r for r in result.design_screen if r.get('section','').startswith(('x —','y —')) and r.get('d_mm')}
    eligible=[c for c in result.cases if c.status=='VERIFICAR'];plan=defaultdict(list)
    for p in pads:
        entry=byname[p.name];name=owners.get(p.name,p.name)
        # Isolated independent rectangular pads already have a specialised
        # section recovery; avoid redundant computation.
        if config.get('independent_mef') and entry['kind']=='isolated':continue
        nominal=p.h-float(entry.get('geometry',{}).get('c_nom',project.geometry.c_nom))-1.5*float(entry.get('geometry',{}).get('nominal_bar_diameter_mm',project.geometry.nominal_bar_diameter_mm))/1000
        candidate=all((name,k) in design for k in ('x','y'))
        d=min(design[name,k]['d_mm']/1000 for k in ('x','y')) if candidate else nominal
        if not 0<d<p.h:
            result.warnings.append(f'{p.name}: altura útil de referência inválida; cortes físicos por verificar.');continue
        plan[name].extend(plan_member(p,entry,config,d,'menor d das duas direções de armadura candidata (não adotada)' if candidate else 'd nominal h−c−1,5φ; armadura por definir'))
    if config.get('audit_cut_selection') is not None:
        from .partition_audit import select_cut_plans
        selected=select_cut_plans([r for rows in plan.values() for r in rows],config['audit_cut_selection'])
        plan=defaultdict(list)
        for r in selected:plan[owners.get(r['member'],r['member'])].append(r)
    for index,c in enumerate(eligible):
        report('Cortes integrais da placa',index,len(eligible),c.case)
        physical={v['name']:NetworkPad(**v) for v in c.horizontal_audit.get('punching_union_pads',[])}
        merged_sources=defaultdict(list)
        for v in c.horizontal_audit.get('punching_union_sources',[]):merged_sources[v['pad']].append(NetworkSpatialAction(**v))
        original={p.name:p for p in pads};audit=[]
        for name,rows in plan.items():
            checkpoint();p=physical.get(name) or original.get(name)
            try:
                if name in joined:raise ValueError('Interface equalDOF: fluxo não recuperado por este método.')
                if p is None:raise ValueError('Geometria física da união indisponível.')
                field=PlateField(p,c,merged_sources[name] if name in physical else sources[c.case,name])
                from .local_strip_balance import StripField,flexure_diagnostic
                strip=None;strip_error=None
                if config.get('local_strip_audit'):
                    try: strip=StripField(field,c.plate_elements+c.horizontal_audit.get('adaptive_shell_fields',[]));strip_error=None
                    except ValueError as exc: strip_error=str(exc)
                base=dict(physical_element=name,scope=SCOPE,equilibrium_discrete=[float(x) if i in field.indices else None for i,x in enumerate(field.discrete)],reconstruction_error=[float(x) if i in field.indices else None for i,x in enumerate(field.reconstruction)])
                for r in rows:
                    checkpoint();v={**base,**r}
                    try:v.update(field.cut(r['origin_global'],r['normal_global']))
                    except (ValueError,ArithmeticError,shapely.errors.GEOSException) as exc:v.update(status='NÃO AVALIÁVEL',reason=str(exc))
                    try:
                        if not config.get('local_strip_audit'):
                            audit.append(v);continue
                        if strip is None:raise ValueError(strip_error)
                        local=strip.audit(r['origin_global'],r['normal_global'],r['side'],r['strip_width_m'],r['strip_length_m'])
                        if c.kind=='ELU' and r['location']=='face':
                            diagnostic=flexure_diagnostic(local,project.materials,r['d_reference_m'],r['strip_axis_aligned'] and name==r['member'])
                            if diagnostic:local.update(diagnostic)
                        v['local_strip']=local
                    except (ValueError,ArithmeticError,shapely.errors.GEOSException) as exc:v['local_strip']=dict(status='NÃO AVALIÁVEL',reason=str(exc))
                    audit.append(v)
            except (ValueError,TypeError,KeyError,ArithmeticError,shapely.errors.GEOSException) as exc:
                audit.extend(dict(physical_element=name,**r,status='NÃO AVALIÁVEL',reason=str(exc),scope=SCOPE) for r in rows)
        c.horizontal_audit['physical_plate_cuts']=audit


def export_rows(result):
    """Flat results for both partitions; unavailable values stay blank."""
    labels=('Fx_kN','Fy_kN','Fz_kN','Mx_kNm','My_kNm','Mz_kNm')
    for c in result.cases:
        for r in c.horizontal_audit.get('physical_plate_cuts',[]):
            header=dict(caso=c.case,tipo=c.kind,elemento=r['member'],placa_fisica=r['physical_element'],corte=r['id'],posicao=r['location'],lado_apoio=r['side'],d_referencia_m=r['d_reference_m'],base_d=r.get('d_reference_basis'),x_corte_m=r['origin_global'][0],y_corte_m=r['origin_global'][1],nx=r['normal_global'][0],ny=r['normal_global'][1],largura_m=r.get('width_m'),segmentos=r.get('segments'),estado=r['status'],motivo=r.get('reason'),ambito=r.get('scope'),linhas_intersetadas=', '.join(r.get('crossing_lines',[])),interferencias=', '.join(r.get('interferences',[])))
            for i,k in enumerate(labels):
                for key,field in [('equilibrio_discreto','equilibrium_discrete'),('erro_reconstrucao','reconstruction_error'),('residual_particao','partition_residual')]:
                    header[key+'_'+k]=r.get(field,[None]*6)[i]
            for side in r.get('sides') or [None]:
                row=dict(header)
                if side:
                    row.update(lado_particao=side['side'],area_m2=side['area_m2'],Rsolo_kN=side['ground_Fz_kN'],Fz_aplicado_kN=side['applied_Fz_kN'],M_tracao_inferior_assinado_kNm=side['M_bottom_signed_kNm'],fontes=', '.join(side['source_labels']))
                    row.update(zip(labels,side['wrench_global']))
                yield row
