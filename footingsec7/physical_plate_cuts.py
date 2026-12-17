"""Conservative full-plate cuts, including oblique wall planes and external beams.

This is continuous reconstruction on verified tributary cells, not recovery of
local shell stress or a beam+plate composite section. Cartesian wrench order
Fx,Fy,Fz,Mx,My,Mz, force upward positive. No EC2 resistance inferred.
"""
from collections import defaultdict, OrderedDict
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
from .cut_evidence import diagnostic,coverage_summary,checked_rows
from .nodal_cut_reference import NodalCaseIndex,contact_breakdown

EPS=1e-8
SCOPE='Corte integral da placa física, incluindo fontes e extremos de vigas; resultante não é esforço local de parede nem secção composta. Sem aprovação EC2.'


def _global(p,x,y):
    a=radians(p.angle_deg);return p.x+cos(a)*x-sin(a)*y,p.y+sin(a)*x+cos(a)*y


def _wrench(force,couple,xy):
    f=np.asarray(force,dtype=float);m=np.asarray(couple,dtype=float)
    return np.r_[f,m+np.cross([xy[0],xy[1],0.],f)]


def _source_wrench(s,xy,fraction):
    return fraction*_wrench([s.Hx_kN,s.Hy_kN,-s.N_kN],[-s.Mx_kNm,s.My_kNm,s.Mz_kNm],xy)


class CutGeometryCache:
    """One calculation only. Geometry, never forces or design results.

    Keep an exact identity for the recorded cells and a bounded LRU of the
    region integration weights. A changed mesh/area/reference cannot hit it.
    """
    def __init__(self,max_bytes=64*1024*1024):
        self.plates={};self.regions=OrderedDict();self.max_bytes=max_bytes
        self.bytes=0;self.plate_hits=0;self.region_hits=0

    def get_region(self,key):
        value=self.regions.get(key)
        if value is not None:self.regions.move_to_end(key);self.region_hits+=1
        return None if value is None else value[0]

    def put_region(self,key,value):
        size=sum(a.nbytes for a in value)+len(key[1])+256
        if size>self.max_bytes:return
        if key in self.regions:self.bytes-=self.regions.pop(key)[1]
        while self.regions and self.bytes+size>self.max_bytes:
            _,(_,old_size)=self.regions.popitem(last=False);self.bytes-=old_size
        self.regions[key]=(value,size);self.bytes+=size


class PlateField:
    def __init__(self,p,case,sources,geometry_cache=None,nodal_index=None,*,native_triangle_diagnostic=False,diagnostic_embedded=False,diagnostic_region_d=False):
        self.region_d=bool(diagnostic_region_d)
        self.p=p;self.case=case;self.base=physical_base(p)
        self.embedded=case.horizontal_audit.get('diagnostic_embedded_joints',[])
        if self.embedded and not diagnostic_embedded:raise ValueError('Ligações interpoladas: referência física apenas em diagnóstico explícito.')
        if self.region_d:
            if not diagnostic_embedded or not any(g['pad']==p.name for g in self.embedded):raise ValueError('Região D requer conectores reais e diagnóstico explícito.')
            # Always validate the archive, including connector node identity and
            # independent equality to the beam-end torsor. Never infer a split.
            nodal_index=NodalCaseIndex(case,diagnostic_embedded=True)
        if case.status!='VERIFICAR':raise ValueError('Resposta MEF não aceite.')
        self.rows=[r for r in case.contact_points if r['pad']==p.name]
        if not self.rows or not sources:raise ValueError('Sem contacto ou fontes físicas rastreadas.')
        if any(s.pad!=p.name or s.case!=case.case or s.kind!=case.kind for s in sources):raise ValueError('Fontes de outro elemento/caso.')
        if any(not np.isfinite([s.N_kN,s.Hx_kN,s.Hy_kN,s.Mx_kNm,s.My_kNm,s.Mz_kNm,s.x1,s.y1,s.x2,s.y2]).all() for s in sources):raise ValueError('Fonte física não finita.')
        self.sources=sources;self.xy=np.asarray([(r['x_m']-p.x,r['y_m']-p.y) for r in self.rows])
        self.geometry_cache=geometry_cache
        mesh=case.horizontal_audit.get('punching_mesh',{}).get(p.name)
        identity=(repr(p),native_triangle_diagnostic,tuple((r['node'],r['x_m'],r['y_m'],r['area_m2']) for r in self.rows),
                  None if mesh is None else tuple(tuple(tags) for tags in mesh)) if geometry_cache is not None else None
        previous=geometry_cache.plates.get(p.name) if geometry_cache is not None else None
        if previous is not None and previous[0]==identity:
            _,token,cells,area,tree,centres=previous
            recorded=np.asarray([r['area_m2'] for r in self.rows]);q=np.asarray([r['q_effective_kPa'] for r in self.rows]);R=np.asarray([r['soil_R_kN'] for r in self.rows])
            if not np.all(np.isfinite(np.r_[recorded,q,R])) or np.any(q<0) or not np.allclose(q*recorded,R,rtol=1e-6,atol=1e-7):raise ValueError('Pressões incompatíveis com reações.')
            geometry_cache.plate_hits+=1
        else:
            try:_,cells,q,R=tributaries(p,self.rows)
            except ValueError:
                if mesh is None:raise
                _,cells,q,R=tributaries(p,self.rows,mesh,allow_triangles=native_triangle_diagnostic)
            area=shapely.area(cells);tree=shapely.STRtree(cells);centres=shapely.centroid(cells);token=object()
            if geometry_cache is not None:geometry_cache.plates[p.name]=(identity,token,cells,area,tree,centres)
        self.geometry_token=token;self.cells=cells;self.q=q;self.R=R;self.area=area
        self.cell_tree=tree;self.cell_centres=centres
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
        if self.region_d:
            # Diagnostic hybrid reference only: retain physical non-beam sources
            # and reconstructed contact, use measured connector nodal actions
            # instead of the concentrated equivalent beam wrench.
            for i,(pos,f) in enumerate(nodal_index.beams[p.name]):
                if pos is None:raise ValueError('Região D: nervura interna não qualificada.')
                self.points.append((Point(_local(p,*pos)),f'INTERFACE_NODAL:{i}',f))
        else:
            for b in case.beam_actions:
                if p.name not in (b.get('start'),b.get('end')):continue
                if b.get('internal_rib'):raise ValueError('Nervura incremental: transferência distribuída requer recuperação composta.')
                for end,key in [('A','start'),('B','end')]:
                    if b[key]!=p.name:continue
                    f=np.asarray(b.get('global_force_'+end,[]),dtype=float)
                    if f.shape!=(6,) or not np.isfinite(f).all():raise ValueError('Força de extremidade de viga indisponível.')
                    self.points.append((Point(_local(p,*b['global_'+end])),'VIGA:'+str(b.get('name')),-f))
        buffered_base=self.base.buffer(EPS);shapely.prepare(buffered_base)
        if any(not buffered_base.covers(g) for g,*_ in self.points+self.lines):raise ValueError('Fonte fora da placa física.')
        if not np.isfinite(self.density).all() or any(not np.isfinite(v).all() for _,_,v in self.points):raise ValueError('Força não finita.')
        # Immutable source geometry within this case; keep summation order.
        self.point_tree=shapely.STRtree([g for g,_,_ in self.points])
        self.line_tree=shapely.STRtree([g for g,_ in self.lines])
        self.point_wrenches=[_wrench(v[:3],v[3:],self._xy(g)) for g,_,v in self.points]
        self.indices=np.arange(6) if self.horizontal else np.array([2,3,4])
        whole_weights=self._region_weights(self.base)
        self.whole=self.integrate(self.base,weights=whole_weights)
        # Independently compare actual spring-node resultant, not reconstructed centroids.
        # Do not silently use q*reconstructed_cell_area as the actual FE
        # reaction. Preserve the recorded nodal forces; quantify transport,
        # measure and clipping errors separately.
        actual=np.c_[[r.get('soil_Rx_kN',0) for r in self.rows],[r.get('soil_Ry_kN',0) for r in self.rows],self.R]
        a=radians(p.angle_deg);cx=shapely.get_x(self.cell_centres);cy=shapely.get_y(self.cell_centres)
        centres=np.c_[cos(a)*cx-sin(a)*cy,sin(a)*cx+cos(a)*cy]
        ii,aa,xx,yy=whole_weights
        self.contact_breakdown=contact_breakdown(self.xy,centres,self.density,self.area,actual,clipped=(ii,aa,np.c_[xx,yy]))
        node_ground=self.contact_breakdown['nodal']
        discrete=node_ground+self.whole['applied']
        force_scale=max(1.,sum(np.linalg.norm(f*a) for f,a in zip(self.density,self.area)),sum(abs(s.N_kN)+abs(s.Hx_kN)+abs(s.Hy_kN) for s in sources),sum(np.linalg.norm(v[:3]) for _,_,v in self.points))
        moment_scale=max(1.,force_scale*max(p.B,p.L),sum(abs(s.Mx_kNm)+abs(s.My_kNm)+abs(s.Mz_kNm) for s in sources))
        self.tol=np.array([max(1e-5,1e-7*force_scale)]*3+[max(1e-5,1e-7*moment_scale)]*3)
        self.discrete=discrete
        self.reconstruction=self.whole['ground']-node_ground
        if not np.allclose(self.reconstruction,self.contact_breakdown['direct_error'],rtol=1e-8,atol=1e-7):raise ValueError('Decomposição da reconstrução não coincide com o contacto integral.')
        if np.any(abs(discrete[self.indices])>self.tol[self.indices]):raise ValueError('Equilíbrio discreto da placa não satisfeito; confirmar interfaces/cargas.')
        self.nodal_reference=None;self.nodal_error='Ações nodais equivalentes não validadas.'
        if nodal_index is not None:
            try:
                nr=nodal_index.field(p.name,[p.x,p.y])
                if not np.array_equal(nr.indices,self.indices):raise ValueError('Componentes nodais e físicas incompatíveis.')
                if not nr.equilibrium:raise ValueError('Equilíbrio das ações nodais equivalentes não demonstrado.')
                if np.any(abs((nr.ground_wrench-node_ground)[self.indices])>self.tol[self.indices]):raise ValueError('Contacto nodal independente divergente.')
                if np.any(abs((nr.applied_wrench+nr.beam_wrench-self.whole['applied'])[self.indices])>self.tol[self.indices]):raise ValueError('Ações nodais equivalentes divergentes das fontes físicas integrais.')
                self.nodal_reference=nr;self.nodal_error=None
            except (ValueError,TypeError,KeyError,ArithmeticError) as exc:self.nodal_error=str(exc)

    def nodal_plate_summary(self):
        known=lambda v:[float(x) if i in self.indices else None for i,x in enumerate(v)]
        return dict(contact_centroid_transport=known(self.contact_breakdown['centroid_transport']),contact_measure_error=known(self.contact_breakdown['measure_error']),contact_clipping_error=known(self.contact_breakdown['clipping_error']),contact_reconstruction_error=known(self.reconstruction),nodal_reference=self.nodal_reference.summary() if self.nodal_reference is not None else dict(status='NÃO AVALIÁVEL',reason=self.nodal_error,design_eligible=False))

    def _xy(self,geom):
        x,y=_global(self.p,geom.x,geom.y);return x-self.p.x,y-self.p.y

    def _region_weights(self,region):
        cache=self.geometry_cache;key=(self.geometry_token,region.wkb) if cache is not None else None
        weights=cache.get_region(key) if cache is not None else None
        if weights is None:
            ids=np.sort(self.cell_tree.query(region,predicate='intersects'))
            shapely.prepare(region)
            inside=shapely.covers(region,self.cells[ids]);area=self.area[ids].copy()
            cent=self.cell_centres[ids].copy()
            if np.any(~inside):
                inter=shapely.intersection(self.cells[ids[~inside]],region)
                area[~inside]=shapely.area(inter);cent[~inside]=shapely.centroid(inter)
            mask=area>0
            if abs(sum(area)-region.area)>max(1e-8,1e-7*region.area):raise ValueError('Área tributária não conservada.')
            cent=cent[mask];a=radians(self.p.angle_deg);x=cos(a)*shapely.get_x(cent)-sin(a)*shapely.get_y(cent);y=sin(a)*shapely.get_x(cent)+cos(a)*shapely.get_y(cent)
            weights=(ids[mask],area[mask],x,y)
            if cache is not None:cache.put_region(key,weights)
        return weights

    def integrate(self,region,*,weights=None):
        ids,area,x,y=self._region_weights(region) if weights is None else weights
        f=self.density[ids]*area[:,None]
        ground=np.r_[f.sum(axis=0),sum(y*f[:,2]),-sum(x*f[:,2]),sum(x*f[:,1]-y*f[:,0])]
        applied=np.zeros(6);included=[]
        if region.area>EPS:
            for s in self.areas:applied+=_source_wrench(s,self._xy(region.centroid),region.area/self.base.area)
        buffered=region.buffer(EPS);shapely.prepare(buffered)
        for i in np.sort(self.point_tree.query(buffered,predicate='covers')):
            applied+=self.point_wrenches[i];included.append(self.points[i][1])
        for i in np.sort(self.line_tree.query(region,predicate='intersects')):
            line,s=self.lines[i]
            part=line.intersection(region)
            if part.length>EPS:
                applied+=_source_wrench(s,self._xy(part.centroid),part.length/line.length);included.append(s.source)
        return dict(ground=ground,applied=applied,total=ground+applied,area=float(region.area),included=included)

    def cut(self,origin_global,normal_global,*,include_split_wrenches=False):
        """Two complementary half-plates about one infinite physical cut."""
        n=np.array(normal_global,dtype=float);o=np.asarray(origin_global,dtype=float)
        if n.shape!=(2,) or o.shape!=(2,) or not np.isfinite(np.r_[n,o]).all() or np.linalg.norm(n)<=EPS:raise ValueError('Plano de corte inválido.')
        n/=np.linalg.norm(n)
        if self.embedded and not self.region_d:
            from .native_joint_wrench import require_cut_outside_supports
            require_cut_outside_supports(self.embedded,self.p.name,o,n)
        a=radians(self.p.angle_deg);c,s=cos(a),sin(a);rot=np.array([[c,s],[-s,c]])
        localn=rot@n;localo=np.asarray(_local(self.p,*o));t=np.array([-localn[1],localn[0]])
        span=max(np.linalg.norm(np.asarray(x)-localo) for x in self.base.exterior.coords)+1.
        line=LineString([localo-span*t,localo+span*t]);chord=line.intersection(self.base).difference(self.base.boundary)
        if chord.length<=EPS:return dict(status='SEM CORTE INTERIOR',reason='Plano fora da placa ou coincidente com bordo livre.',**diagnostic('SEM_INTERIOR'))
        conflicts=[self.points[i][1] for i in self.point_tree.query(line,predicate='dwithin',distance=EPS)]
        crossing_ids=np.sort(self.line_tree.query(line,predicate='intersects'))
        conflicts += [self.lines[i][1].source for i in crossing_ids if self.lines[i][0].intersection(line).length>EPS]
        if conflicts:return dict(status='NÃO AVALIÁVEL',reason='Carga concentrada coincidente com corte; não repartir arbitrariamente.',interferences=sorted(set(conflicts)),**diagnostic('CARGA_COINCIDENTE'))
        sides=[]
        for sign in (-1,1):
            half=Polygon([localo-span*t,localo+span*t,localo+span*t+sign*span*localn,localo-span*t+sign*span*localn]);region=self.base.intersection(half)
            if region.area<=EPS:return dict(status='SEM CORTE INTERIOR',reason='Uma das partições não tem área interior.',**diagnostic('SEM_INTERIOR'))
            sides.append(self.integrate(region))
        closure=sides[0]['total']+sides[1]['total']-self.whole['total']
        if abs(sum(v['area'] for v in sides)-self.base.area)>max(1e-8,1e-7*self.base.area) or np.any(abs(closure[self.indices])>self.tol[self.indices]):raise ValueError('Partições do corte não conservam a resultante.')
        # transport wrenches from plate centre to the same point on the cut.
        delta=o-np.array([self.p.x,self.p.y]);tglobal=np.array([-n[1],n[0]])
        def output(v,sign):
            def shift(w):return np.r_[w[:3],w[3:]-np.cross([*delta,0.],w[:3])]
            w=shift(v['total']);w0=shift(v['ground']);wa=shift(v['applied']);localM=float(w[3:5]@tglobal)
            # Positive sagging = bottom tension for an upward exterior console.
            out=dict(side=sign,area_m2=v['area'],wrench_global=[float(x) if i in self.indices else None for i,x in enumerate(w)],ground_Fz_kN=float(w0[2]),applied_Fz_kN=float(wa[2]),V_signed_kN=float(w[2]),M_bottom_signed_kNm=-sign*localM,source_labels=v['included'])
            if include_split_wrenches:out.update(ground_wrench=[float(x) if i in self.indices else None for i,x in enumerate(w0)],applied_wrench=[float(x) if i in self.indices else None for i,x in enumerate(wa)])
            return out
        out=dict(status='RESULTANTE — POR VERIFICAR',boundary_required_for_each_side='Oposto do torsor exterior de cada lado; não é fluxo MEF diretamente recuperado.',width_m=float(chord.length),segments=1 if chord.geom_type=='LineString' else len(getattr(chord,'geoms',[])),normal_global=n.tolist(),origin_global_m=o.tolist(),sides=[output(v,s) for v,s in zip(sides,(-1,1))],partition_residual=[float(x) if i in self.indices else None for i,x in enumerate(closure)],crossing_lines=sorted(set(self.lines[i][1].source for i in crossing_ids if self.lines[i][0].crosses(line))),scope=SCOPE,**diagnostic('RESULTANTE'))
        if self.region_d:
            out.update(status='REGIÃO D — REFERÊNCIA HÍBRIDA DIAGNÓSTICA',scope='Contacto e fontes físicas com forças discretas medidas dos conectores; não é fluxo contínuo nem resistência de região D.',design_eligible=False,region_d_diagnostic=True)
        if self.nodal_reference is not None:
            out['nodal_reference']=self.nodal_reference.cut(o,n,out['sides'])
        return out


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
    individual=result.mesh_audit.get('individual_design')
    if individual:
        from .network_individual_design import plate_candidates
        faces=plate_candidates(result)
    eligible=[c for c in result.cases if c.status=='VERIFICAR'];plan=defaultdict(list);unresolved=[]
    for p in pads:
        entry=byname[p.name];name=owners.get(p.name,p.name)
        # Isolated independent rectangular pads already have a specialised
        # section recovery; avoid redundant computation.
        if config.get('independent_mef') and entry['kind']=='isolated':continue
        nominal=p.h-float(entry.get('geometry',{}).get('c_nom',project.geometry.c_nom))-1.5*float(entry.get('geometry',{}).get('nominal_bar_diameter_mm',project.geometry.nominal_bar_diameter_mm))/1000
        candidate=not config.get('audit_cut_selection') and all((name,k) in design for k in ('x','y'))
        d=min(design[name,k]['d_mm']/1000 for k in ('x','y')) if candidate else nominal
        if individual:
            fs=[faces.get((p.name,k)) for k in ('x_inf','x_sup','y_inf','y_sup')]
            candidate=not config.get('audit_cut_selection') and name==p.name and all(fs)
            d=min(f['d_mm']/1000 for f in fs) if candidate else nominal
        if not 0<d<p.h:
            result.warnings.append(f'{p.name}: altura útil de referência inválida; cortes físicos por verificar.');unresolved.append(dict(member=p.name,physical_element=name,**diagnostic('ALTURA_UTIL')));continue
        stations=plan_member(p,entry,config,d,('menor d das quatro faces/direções candidatas — referência conservadora, não adotada' if individual else 'menor d das duas direções de armadura candidata (não adotada)') if candidate else 'd nominal fixo para auditoria discreta; não d adotado' if config.get('audit_cut_selection') else 'd nominal h−c−1,5φ; armadura por definir')
        if not stations:
            unresolved.append(dict(member=p.name,physical_element=name,**diagnostic('SEM_ESTACOES')))
            result.warnings.append(f'{p.name}: sem estações físicas identificadas; cortes por verificar.')
        plan[name].extend(stations)
    if config.get('audit_cut_selection') is not None:
        from .partition_audit import select_cut_plans
        selected=select_cut_plans([r for rows in plan.values() for r in rows],config['audit_cut_selection'])
        plan=defaultdict(list)
        for r in selected:plan[owners.get(r['member'],r['member'])].append(r)
    if config.get('audit_cut_selection') is not None:
        unresolved=[v for v in unresolved if v['member'] in {r['member'] for r in config['audit_cut_selection']}]
    manifest=dict(stations=[dict(physical_element=name,**r) for name,rows in plan.items() for r in rows],unresolved=unresolved,local_strip_required=bool(config.get('local_strip_audit')),scope='Cadastro dos cortes físicos previstos; não aprovação resistente.')
    result.mesh_audit['physical_cut_manifest']=manifest
    geometry_cache=CutGeometryCache()
    for index,c in enumerate(eligible):
        report('Cortes integrais da placa',index,len(eligible),c.case)
        physical={v['name']:NetworkPad(**v) for v in c.horizontal_audit.get('punching_union_pads',[])}
        merged_sources=defaultdict(list)
        for v in c.horizontal_audit.get('punching_union_sources',[]):merged_sources[v['pad']].append(NetworkSpatialAction(**v))
        original={p.name:p for p in pads};audit=[];nodal_audit={}
        try:nodal_index=NodalCaseIndex(c);nodal_index_error=None
        except (ValueError,TypeError,KeyError,ArithmeticError) as exc:nodal_index=None;nodal_index_error=str(exc)
        for name,rows in plan.items():
            checkpoint();p=physical.get(name) or original.get(name)
            try:
                if name in joined:raise ValueError('Interface equalDOF: fluxo não recuperado por este método.')
                if p is None:raise ValueError('Geometria física da união indisponível.')
                field=PlateField(p,c,merged_sources[name] if name in physical else sources[c.case,name],geometry_cache,nodal_index=nodal_index)
                if nodal_index_error:field.nodal_error=nodal_index_error
                nodal_audit[name]=field.nodal_plate_summary()
                from .local_strip_balance import StripField,flexure_diagnostic
                strip=None;strip_error=None;cut_mesh=None;cut_mesh_error=None
                if field.nodal_reference is not None and result.mesh_audit.get("physical_plates"):
                    try:
                        from .plate_field_coverage import validated_strip_rows
                        from .cut_section_resistance import ElementCutMesh
                        erows=validated_strip_rows(name,c.plate_elements,c.horizontal_audit.get("adaptive_shell_fields",[]),result.mesh_audit["physical_plates"].get(name))
                        cut_mesh=ElementCutMesh(erows,nodal_index.points[name],field.nodal_reference)
                    except (ValueError,TypeError,KeyError,ArithmeticError) as exc:cut_mesh_error=str(exc)
                if config.get('local_strip_audit'):
                    try:
                        archived=c.horizontal_audit.get('adaptive_shell_fields',[])
                        field_manifest=result.mesh_audit.get('physical_plates')
                        if field_manifest is not None:
                            from .plate_field_coverage import validated_strip_rows
                            rows_for_strip=validated_strip_rows(name,c.plate_elements,archived,field_manifest.get(name))
                        else:
                            # Legacy synthetic/archived fields: geometry checked by StripField.
                            # No resistant qualification follows from this diagnostic.
                            rows_for_strip=c.plate_elements+archived
                        strip=StripField(field,rows_for_strip);strip_error=None
                    except ValueError as exc: strip_error=str(exc)
                base=dict(physical_element=name,scope=SCOPE,equilibrium_discrete=[float(x) if i in field.indices else None for i,x in enumerate(field.discrete)],reconstruction_error=[float(x) if i in field.indices else None for i,x in enumerate(field.reconstruction)])
                for r in rows:
                    checkpoint();v={**base,**r}
                    try:v.update(field.cut(r['origin_global'],r['normal_global']))
                    except (ValueError,ArithmeticError,shapely.errors.GEOSException) as exc:v.update(status='NÃO AVALIÁVEL',reason=str(exc),**diagnostic('RECUPERACAO'))
                    if cut_mesh is not None and v.get('status')!='SEM CORTE INTERIOR':
                        def unavailable(exc):return dict(status='NÃO AVALIÁVEL',reason=str(exc),design_eligible=False)
                        try:
                            from .element_partition import partition_cut
                            v['element_partition_6d']=partition_cut(cut_mesh,r['origin_global'],r['normal_global'])
                        except (ValueError,TypeError,KeyError,ArithmeticError,np.linalg.LinAlgError) as exc:v['element_partition_6d']=unavailable(exc)
                        try:
                            v['element_cut_6d']=cut_mesh.cut(r['origin_global'],r['normal_global'],v.get('width_m'))
                        except (ValueError,TypeError,KeyError,ArithmeticError,np.linalg.LinAlgError) as exc:v['element_cut_6d']=unavailable(exc)
                        if individual and c.kind=='ELU':
                            nominal_member=original[r['member']]
                            fs={f:next((z for z in result.design_screen if z.get('element')==r['member'] and z.get('face')==f),None) for f in ('x_inf','x_sup','y_inf','y_sup')}
                            try:
                                from .cut_section_resistance import compare_resistance
                                v['element_cut_resistance']=compare_resistance(v['element_cut_6d'],nominal_member,fs,project.materials,owner=name,location=r['location'])
                            except (ValueError,TypeError,KeyError,ArithmeticError,np.linalg.LinAlgError) as exc:v['element_cut_resistance']=unavailable(exc)
                            try:
                                from .section_nmv import compare_partition
                                v['element_cut_nmv']=compare_partition(cut_mesh,v['element_partition_6d'],nominal_member,fs,project.materials,owner=name,location=r['location'],width_m=v.get('width_m'),segments=v.get('segments'))
                            except (ValueError,TypeError,KeyError,ArithmeticError,np.linalg.LinAlgError) as exc:v['element_cut_nmv']=unavailable(exc)
                    elif cut_mesh_error:
                        v['element_cut_6d']=dict(status='NÃO AVALIÁVEL',reason=cut_mesh_error,design_eligible=False)
                        v['element_partition_6d']=dict(v['element_cut_6d'])
                    try:
                        if not config.get('local_strip_audit'):
                            audit.append(v);continue
                        if strip is None:raise ValueError(strip_error)
                        local=strip.audit(r['origin_global'],r['normal_global'],r['side'],r['strip_width_m'],r['strip_length_m'])
                        if c.kind=='ELU' and r['location']=='face':
                            local_diagnostic=flexure_diagnostic(local,project.materials,r['d_reference_m'],r['strip_axis_aligned'] and name==r['member'])
                            if local_diagnostic:local.update(local_diagnostic)
                        v['local_strip']=local
                    except (ValueError,ArithmeticError,shapely.errors.GEOSException) as exc:v['local_strip']=dict(status='NÃO AVALIÁVEL',reason=str(exc))
                    audit.append(v)
            except (ValueError,TypeError,KeyError,ArithmeticError,shapely.errors.GEOSException) as exc:
                code='INTERFACE' if name in joined else 'GEOMETRIA' if p is None else 'RECUPERACAO'
                audit.extend(dict(physical_element=name,**r,status='NÃO AVALIÁVEL',reason=str(exc),scope=SCOPE,**diagnostic(code)) for r in rows)
        c.horizontal_audit['physical_plate_cuts']=audit
        c.horizontal_audit['physical_cut_nodal_plate_audit']=nodal_audit
        c.horizontal_audit['physical_cut_coverage']=coverage_summary(audit,manifest)
    result.mesh_audit['physical_cut_geometry_cache']={'plate_hits':geometry_cache.plate_hits,'region_hits':geometry_cache.region_hits,'region_bytes':geometry_cache.bytes,'scope':'Só geometria; forças e equilíbrio recalculados em cada caso.'}


def export_rows(result):
    """Flat results for both partitions; unavailable values stay blank."""
    labels=('Fx_kN','Fy_kN','Fz_kN','Mx_kNm','My_kNm','Mz_kNm')
    manifest=result.mesh_audit.get('physical_cut_manifest')
    for c in result.cases:
        if c.status!='VERIFICAR':continue
        for r in checked_rows(c.horizontal_audit.get('physical_plate_cuts',[]),manifest):
            origin=r.get('origin_global');normal=r.get('normal_global')
            origin=origin if isinstance(origin,(list,tuple)) and len(origin)==2 else (None,None)
            normal=normal if isinstance(normal,(list,tuple)) and len(normal)==2 else (None,None)
            header=dict(caso=c.case,tipo=c.kind,elemento=r.get('member'),placa_fisica=r.get('physical_element'),corte=r.get('id'),posicao=r.get('location'),lado_apoio=r.get('side'),d_referencia_m=r.get('d_reference_m'),base_d=r.get('d_reference_basis'),x_corte_m=origin[0],y_corte_m=origin[1],nx=normal[0],ny=normal[1],largura_m=r.get('width_m'),segmentos=r.get('segments'),estado=r['status'],motivo=r.get('reason'),codigo_diagnostico=r.get('cut_reason_code'),acao_necessaria=r.get('cut_next_action'),ambito=r.get('scope'),linhas_intersetadas=', '.join(r.get('crossing_lines',[])),interferencias=', '.join(r.get('interferences',[])))
            ec=r.get('element_cut_6d',{});er=r.get('element_cut_resistance',{})
            header.update(corte_elemento_estado=ec.get('status'),corte_elemento_motivo=ec.get('reason'),corte_elemento_atravessados=ec.get('crossed_elements'),corte_elemento_nos=ec.get('interface_nodes'),corte_elemento_arestas=ec.get('interface_edges'),corte_resistencia_estado=er.get('status'),corte_resistencia_motivo=er.get('reason'),corte_resistencia_amostras=er.get('samples'),corte_NM_satisfeitas=er.get('nm_satisfied'),corte_V_min_excedido=er.get('V_min_exceeded'),corte_V_candidato_excedido=er.get('V_candidate_exceeded'))
            plate=c.horizontal_audit.get('physical_cut_nodal_plate_audit',{}).get(r.get('physical_element'),{})
            ref=plate.get('nodal_reference',{})
            header.update(referencia_nodal_placa_estado=ref.get('status'),referencia_nodal_placa_motivo=ref.get('reason'))
            for i,k in enumerate(labels):
                for key,field in [('transporte_centroide','contact_centroid_transport'),('erro_medida','contact_measure_error'),('erro_recorte','contact_clipping_error')]:
                    values=plate.get(field)
                    header[key+'_'+k]=values[i] if isinstance(values,(list,tuple)) and len(values)==6 else None
                for key,field in [('equilibrio_discreto','equilibrium_discrete'),('erro_reconstrucao','reconstruction_error'),('residual_particao','partition_residual')]:
                    values=r.get(field)
                    header[key+'_'+k]=values[i] if isinstance(values,(list,tuple)) and len(values)==6 else None
            for side in r.get('sides') or [None]:
                row=dict(header)
                if side:
                    row.update(lado_particao=side['side'],area_m2=side['area_m2'],Rsolo_kN=side['ground_Fz_kN'],Fz_aplicado_kN=side['applied_Fz_kN'],M_tracao_inferior_assinado_kNm=side['M_bottom_signed_kNm'],fontes=', '.join(side['source_labels']))
                    row.update(zip(labels,side['wrench_global']))
                    e=next((x for x in ec.get('sides',[]) if x['side']==side['side']),None)
                    if e:
                        for k,x in zip(labels,e['element_interface_wrench']):row['elemento_interface_'+k]=x
                        for k,x in zip(labels,e['equilibrium_residual']):row['elemento_residual_'+k]=x
                    ref=r.get('nodal_reference')
                    if ref:
                        row.update(referencia_nodal_estado=ref['status'],referencia_nodal_nos_coincidentes=ref['coincident_nodes'])
                        for lim in ref['limits']:
                            suffix={-1:'menos',1:'mais',0:'sem_coincidencia'}[lim['coincident_nodes_assigned_to']]
                            v=next(x for x in lim['sides'] if x['side']==side['side'])
                            for k,x in zip(labels,v['wrench_global']):row['nodal_'+suffix+'_'+k]=x
                            row['nodal_'+suffix+'_M_inferior_kNm']=v['M_bottom_signed_kNm']
                yield row


def export_discrete_partition_rows(result):
    """One row per physical cut / unilateral limit / side. No approval."""
    for c in result.cases:
        for r in c.horizontal_audit.get('physical_plate_cuts',[]):
            p=r.get('element_partition_6d');nmv=r.get('element_cut_nmv',{})
            if not p:continue
            base=dict(caso=c.case,tipo=c.kind,elemento=r.get('member'),placa_fisica=r.get('physical_element'),corte=r.get('id'),posicao=r.get('location'),estado=p.get('status'),motivo=p.get('reason'),continuo_qualificado=p.get('continuum_qualified',False),nmv_estado=nmv.get('status'),nmv_motivo=nmv.get('reason'),adotado=False)
            if not p.get('limits'):yield base;continue
            for lim in p['limits']:
                for side in lim['sides']:
                    row=dict(base,limite=lim['coincident_nodes_assigned_to'],lado=side['side'],equilibrio=side['equilibrium'])
                    for field in ('element_transfer_global','external_wrench_global','complete_element_residual','residual_global'):
                        row.update({field+'_'+k:v for k,v in zip(('Fx_kN','Fy_kN','Fz_kN','Mx_kNm','My_kNm','Mz_kNm'),side[field])})
                    sample=next((x for x in nmv.get('records',[]) if x['limit']==row['limite'] and x['side']==row['lado']),{})
                    row.update({'nmv_'+k:v for k,v in sample.items() if k not in ('limit','side')})
                    yield row
