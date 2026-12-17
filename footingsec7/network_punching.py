"""Punçoamento EC2 de placas em rede: recuperação por volumes de controlo.

Referencial primeira geração, §6.4.3/4, §6.4.5. Reconstrução de pressão por células de área conservativa (tensorial ou Q4).
As comparações são relativas a armaduras candidatas ou explicitamente de
ensaio. A geometria unida e a transferência de momentos são rastreadas;
contornos residuais, interferências e falta de convergência não recebem
aprovação. Não confundir diagnóstico com dimensionamento integral.
"""
from collections import defaultdict, OrderedDict
from hashlib import sha256
from math import cos,sin,radians,sqrt,pi,isfinite,hypot
import numpy as np
from .data import Geometry
from .extended import ExtendedProject
from .foundation import punching_vrdmax,punching_u0
from .network_geo_checks import _comparison,_pending
from .calc import _line_distribution
from shapely.errors import GEOSException

REF='NP EN 1992-1-1:2010 + AC:2012 + A1:2019, 6.4.2–6.4.5 (6.48–6.51), 9.4.3'


class PunchingGeometryCache:
    """Calculation-local LRU for geometry only; estimate numeric/geometry bytes.

    Oversized entries are returned but not retained. The bound is NOT a bound
    on total process memory (GEOS and Python object overhead are additional).
    """
    def __init__(self,max_bytes=96*1024*1024):
        self.max_bytes=max(0,int(max_bytes));self.bytes=0;self.entries=OrderedDict()
        self.hits=0;self.evictions=0

    def get_or_build(self,key,builder,estimate):
        if key in self.entries:
            self.hits+=1;self.entries.move_to_end(key);return self.entries[key][0]
        value=builder();size=int(estimate(value))
        if size<=self.max_bytes:
            while self.entries and self.bytes+size>self.max_bytes:
                _,(_,old)=self.entries.popitem(last=False);self.bytes-=old;self.evictions+=1
            self.entries[key]=(value,size);self.bytes+=size
        return value


def _cached(cache,key,builder,estimate):
    if isinstance(cache,PunchingGeometryCache):return cache.get_or_build(key,builder,estimate)
    if key not in cache:cache[key]=builder()
    return cache[key]


def _geometry_identity(p,rows,mesh):
    # Exact coordinates, node identities, spring areas and connectivity.
    raw=(repr(p),tuple((r.get('node'),r['x_m'],r['y_m'],r['area_m2']) for r in rows),
         None if mesh is None else tuple(tuple(t) for t in mesh))
    return sha256(repr(raw).encode('utf-8')).hexdigest()


def _cell_size(value):
    import shapely
    xy,cells,areas=value
    return xy.nbytes+areas.nbytes+sum(len(v) for v in shapely.to_wkb(cells))+len(cells)*256+512


def _contour_size(value):
    contours,_=value
    return sum(sum(v.nbytes for v in c[4:7])+len(c[1].wkb)+len(c[2])*128+512 for c in contours)+512


def _local(p,x,y):
    a=radians(p.angle_deg);c,s=cos(a),sin(a);x,y=x-p.x,y-p.y
    return c*x+s*y,-s*x+c*y


def _horizontal(p,hx,hy):
    a=radians(p.angle_deg);c,s=cos(a),sin(a)
    return c*hx+s*hy,-s*hx+c*hy


def _moment(p,mx,my):
    a=radians(p.angle_deg);c,s=cos(a),sin(a)
    return c*mx-s*my,s*mx+c*my


def _edges(v,low,high):
    return np.r_[low,(v[1:]+v[:-1])/2,high]


def tributaries(p,points,mesh=None,*,allow_triangles=False):
    """Recover disjoint cells only if the actual mesh is a full tensor grid.
    Verify actual spring area and force; no inferred rectangular cells for
    adaptive/unstructured meshes. Coordinates in pad-local axes.
    """
    import shapely
    if not points:raise ValueError('Sem reações de contacto nodais.')
    xy=np.array([_local(p,r['x_m'],r['y_m']) for r in points]);xy=np.round(xy,9)
    if mesh is not None:
        from .punching_mesh import recover_cells
        cells=recover_cells(p,points,mesh,xy,allow_triangles=allow_triangles)
        recorded=np.array([r['area_m2'] for r in points]);q=np.array([r['q_effective_kPa'] for r in points]);R=np.array([r['soil_R_kN'] for r in points])
        if not np.all(np.isfinite(np.r_[recorded,q,R])) or np.any(q<0) or not np.allclose(q*recorded,R,rtol=1e-6,atol=1e-7):raise ValueError('Pressões incompatíveis com reações.')
        return xy,cells,q,R
    if p.footprint_local is not None:raise ValueError('Contorno poligonal sem conectividade de malha.')
    xx,yy=np.unique(xy[:,0]),np.unique(xy[:,1])
    if len(xx)<2 or len(yy)<2 or len(xx)*len(yy)!=len(xy) or len(set(map(tuple,xy)))!=len(xy):
        raise ValueError('Malha não tensorial: reconstrução de pressões por células não qualificada.')
    if max(abs(xx[0]+p.B/2),abs(xx[-1]-p.B/2),abs(yy[0]+p.L/2),abs(yy[-1]-p.L/2))>1e-7:
        raise ValueError('Contorno nodal diferente da geometria registada.')
    ix,iy=np.searchsorted(xx,xy[:,0]),np.searchsorted(yy,xy[:,1]);ex,ey=_edges(xx,-p.B/2,p.B/2),_edges(yy,-p.L/2,p.L/2)
    cells=shapely.box(ex[ix],ey[iy],ex[ix+1],ey[iy+1]);area=shapely.area(cells)
    recorded=np.array([r['area_m2'] for r in points]);q=np.array([r['q_effective_kPa'] for r in points]);R=np.array([r['soil_R_kN'] for r in points])
    if not np.all(np.isfinite(np.r_[recorded,q,R])) or np.any(q<0) or not np.allclose(area,recorded,rtol=1e-6,atol=1e-9) or not np.allclose(q*recorded,R,rtol=1e-6,atol=1e-7):
        raise ValueError('Áreas tributárias/pressões incompatíveis com as reações do motor.')
    return xy,cells,q,R


def _support_shape(x,y,b,l,shape):
    from shapely.geometry import Point,box
    if min(b,l)<=0 or not all(isfinite(v) for v in (x,y,b,l)) or shape not in ('rectangular','circular'):
        raise ValueError('Secção de apoio inválida.')
    if shape=='circular':
        if abs(b-l)>1e-8:raise ValueError('Pilar circular: dimensões inconsistentes.')
        return Point(x,y).buffer(b/2,quad_segs=64)
    if max(b/l,l/b)>=4:raise ValueError('Apoio alongado: punçoamento de pilar fora do domínio.')
    return box(x-b/2,y-l/2,x+b/2,y+l/2)


def _segments(geometry):
    if geometry.is_empty:return []
    if geometry.geom_type in ('LineString','LinearRing'):
        co=list(geometry.coords);return [(a,b) for a,b in zip(co,co[1:]) if hypot(b[0]-a[0],b[1]-a[1])>1e-11]
    return [s for child in getattr(geometry,'geoms',[]) for s in _segments(child)]


def _W(segments,i,origin):
    """Integral exacta de |x| ou |y| sobre os segmentos (6.40)."""
    total=0.
    for a,b in segments:
        u,v=a[i]-origin,b[i]-origin;L=hypot(b[0]-a[0],b[1]-a[1]);u0,v0=abs(u),abs(v)
        total+=L*((u0+v0)/2 if u*v>=0 else (u0*u0+v0*v0)/(2*(u0+v0)))
    return total


def _k(r):return float(np.interp(r,[.5,1,2,3],[.45,.60,.70,.80]))


def _grid_weights(p,xy,cells,support,dmm,radii_override=None):
    """Exact clipped tributary area and first moments for each sampled contour.
    Uses the actual free edge, never counts the free edge as resisting length.
    Cache is managed per calculation, not across projects.
    """
    import shapely
    from .calculation_progress import checkpoint
    from shapely.geometry import box
    from .punching_mesh import physical_base
    x,y,b,l,shape=support;d=dmm/1000;face=_support_shape(*support);base=physical_base(p)
    from .punching_support_geometry import audit_support_footprint
    geom=audit_support_footprint(base,support,angle_deg=p.angle_deg)
    if not geom['contained']:
        raise ValueError(f"Pilar fora do contorno da fundação. {geom['status']}; {100*geom['outside_fraction']:.2f}% da face fora do betão. Confirmar geometria e transferência da carga; não recortar a face resistente.")
    # Include transitions where control contour first intersects a free edge.
    gaps=[x-b/2+p.B/2,p.B/2-x-b/2,y-l/2+p.L/2,p.L/2-y-l/2]
    radii=sorted(set([0.,*np.linspace(.025*d,2*d,64),*[g for g in gaps if 0<g<2*d]]))
    if radii_override is not None:
        radii=sorted(set([0.,2*d,*radii_override]))
        if any(not isfinite(a) or a<0 for a in radii):raise ValueError("Afastamento de controlo inválido.")
    # Query only the tributaries intersecting each control region. Keep the
    # full, original ordering for the dot products and independent area audit.
    cells=np.asarray(cells,dtype=object);cell_tree=shapely.STRtree(cells)
    out=[]
    for a in radii:
        checkpoint()
        full=face if a==0 else face.buffer(a,quad_segs=32)
        candidates=[('equidistante',full)]
        # EC2 6.4.2(4): compare open perimeter to the closed one even when
        # the equidistant contour fits. Extend the loaded rectangle to the
        # relevant free edge, then remove the free edge itself.
        if a>0 and shape=='rectangular' and p.footprint_local is None and (abs(x)>1e-8 or abs(y)>1e-8):
            sides=[i for i,g in enumerate(gaps) if 1e-8<g<2*d+1e-8]
            groups=[(i,) for i in sides]+[(i,j) for i in sides for j in sides if i<j and i//2!=j//2]
            for group in groups:
                ext=list(face.bounds)
                for i in group:ext[[0,2,1,3][i]]=(-p.B/2,p.B/2,-p.L/2,p.L/2)[i]
                candidates.append(('aberto_'+''.join(map(str,group)),box(*ext).buffer(a,quad_segs=32)))
        for kind,full in candidates:
            region=full.intersection(base)
            # Physical boundary intersection; remove lengths coincident with free edges.
            line=full.boundary.intersection(base).difference(base.boundary)
            seg=_segments(line);u=sum(hypot(v[0]-z[0],v[1]-z[1]) for v,z in seg)
            if u<1e-8:continue
            ids=np.sort(cell_tree.query(region,predicate='intersects'))
            inter=shapely.intersection(cells[ids],region);local_area=shapely.area(inter);cent=shapely.centroid(inter)
            ar=np.zeros(len(cells));cx=np.zeros(len(cells));cy=np.zeros(len(cells));ar[ids]=local_area
            mask=local_area>0
            cx[ids[mask]]=shapely.get_x(cent[mask]);cy[ids[mask]]=shapely.get_y(cent[mask])
            if not np.isclose(sum(ar),region.area,rtol=1e-6,atol=1e-9):raise ValueError('Integração de área do perímetro não conservativa.')
            # No moment transport from pressure centroid to spring node. This is
            # continuous pressure recovery, not an exact discrete nodal balance.
            # Topological admissibility of the ordinary punching model. A
            # residual cut across opposite free edges is not a validated
            # edge/corner punching mechanism (unless symmetric concentric).
            # Keep its computed diagnostic and require a separate check.
            from shapely.geometry import LineString
            hit=[]
            if p.footprint_local is None:
                edges=[LineString([(-p.B/2,-p.L/2),(-p.B/2,p.L/2)]),LineString([(p.B/2,-p.L/2),(p.B/2,p.L/2)]),LineString([(-p.B/2,-p.L/2),(p.B/2,-p.L/2)]),LineString([(-p.B/2,p.L/2),(p.B/2,p.L/2)])]
                hit=[i for i,e in enumerate(edges) if region.intersection(e).length>1e-8]
            merged=shapely.line_merge(line) if line.geom_type=='MultiLineString' else line
            multiple=merged.geom_type=='MultiLineString' and len(merged.geoms)>1
            residual=multiple or len(hit)>2 or ({0,1}<=set(hit) or {2,3}<=set(hit))
            out.append((float(a),region,seg,u,ar,ar*(cy-y),ar*(cx-x),full.length-u>1e-7,kind,residual))
    if not out or out[0][0]!=0:raise ValueError('Perímetro na face indisponível.')
    return out, face.distance(base.boundary)<2*d+1e-8


def _source_point(p,s):
    x,y=_local(p,s.x1,s.y1);mx,my=_moment(p,s.Mx_kNm,s.My_kNm)
    return (x,y,s.N_kN,mx,my,s.source)


def _beam_points(p,case):
    out=[]
    for b in case.beam_actions:
        if p.name not in (b.get('start'),b.get('end')):continue
        if b.get('internal_rib'):raise ValueError('Nervura incremental: transferência de punçoamento exige secção composta.')
        for end,key in [('A','start'),('B','end')]:
            if b[key]!=p.name:continue
            v=b.get('global_force_'+end)
            if v is None or len(v)!=6 or not all(isfinite(t) for t in v):raise ValueError('Forças globais da viga indisponíveis.')
            x,y=_local(p,*b['global_'+end]);mx,my=_moment(p,v[3],-v[4])
            # globalForce = forças internas resistentes. Ação da viga sobre
            # a placa = -globalForce; N positivo para baixo.
            out.append((x,y,v[2],mx,my,'VIGA:'+str(b.get('name'))))
    return out


def evaluate(p,case,support,node,src,steel,mat,cache,*,radii_override=None,beta_mode="general"):
    from shapely.geometry import Point,LineString
    from .calculation_progress import checkpoint
    if beta_mode not in ('general','simplified'):
        raise ValueError('Método de β desconhecido.')
    simplified=beta_mode=='simplified'
    from .punching_beta import SIMPLIFIED_BETA,simplified_class,simplified_stress
    x,y,b,l,shape=support
    dx,dy=(r['d_mm'] for r in steel);dmm=(dx+dy)/2;d=dmm/1000
    if min(dx,dy)<=0 or max(dx,dy)>=p.h*1000:raise ValueError('Alturas úteis inválidas.')
    rho=min(.02,sqrt(min(.02,steel[0]['As_provided']/(1000*dx))*min(.02,steel[1]['As_provided']/(1000*dy))))
    k=min(2.,1+sqrt(200/dmm));vbase=max(.18/mat.gamma_c*k*(100*rho*mat.fck)**(1/3),.035*k**1.5*sqrt(mat.fck));vmax=punching_vrdmax(mat)
    rows=[r for r in case.contact_points if r['pad']==p.name]
    mesh=case.horizontal_audit.get('punching_mesh',{}).get(p.name)
    # Reuse verified tributary geometry across supports and combinations.
    # Revalidate forces/pressures on EVERY call, including cache hits.
    import shapely
    identity=_geometry_identity(p,rows,mesh)
    def build_cells():
        try:xy,cells,_,_=tributaries(p,rows)
        except ValueError:
            if mesh is None:raise
            xy,cells,_,_=tributaries(p,rows,mesh)
        return xy,cells,shapely.area(cells)
    xy,cells,cell_areas=_cached(cache,('mesh',identity),build_cells,_cell_size)
    q=np.array([r['q_effective_kPa'] for r in rows]);R=np.array([r['soil_R_kN'] for r in rows]);areas=np.array([r['area_m2'] for r in rows])
    if not np.all(np.isfinite(np.r_[q,R,areas])) or np.any(q<0) or not np.allclose(cell_areas,areas,rtol=1e-6,atol=1e-9) or not np.allclose(q*areas,R,rtol=1e-6,atol=1e-7):raise ValueError('Áreas/pressões incompatíveis com reações.')
    key=('contour',identity,support,dmm,None if radii_override is None else tuple(radii_override))
    contours,edge=_cached(cache,key,lambda:_grid_weights(p,xy,cells,support,dmm,radii_override),_contour_size)
    # A merged geometry or declared continuity must not be interpreted as a free edge.
    # All source loads within this pad are retained, in their physical locations.
    point=[_source_point(p,s) for s in src if s.shape=='point'];beam=_beam_points(p,case)
    ident='REACAO_NODAL:'+str(node);extra='REACAO_NODAL_ADICIONAL:'+str(node)+':REF:'
    matching=[v for v in point if v[-1]==ident or v[-1].startswith(extra)]
    if len(matching)!=1 or hypot(matching[0][0]-x,matching[0][1]-y)>1e-6:raise ValueError('Ação pontual do pilar não identificada univocamente.')
    from .punching_mesh import physical_base
    qdead=sum(s.N_kN for s in src if s.shape=='area')/physical_base(p).area
    # Line sources are integrated physically; overlapping loaded areas require
    # a separate control volume/region D. Never call this an isolated column proof.
    lines=[(LineString([_local(p,s.x1,s.y1),_local(p,s.x2,s.y2)]),s) for s in src if s.shape=='line']
    # Full spatial resultant in support-local Cartesian axes, at shell z=0.
    # A missing horizontal reaction must not be interpreted as a known zero.
    have_h=all('soil_Rx_kN' in r and 'soil_Ry_kN' in r for r in rows)
    if have_h:
        hq=np.array([_horizontal(p,r['soil_Rx_kN']/r['area_m2'],r['soil_Ry_kN']/r['area_m2']) for r in rows])
        if not np.isfinite(hq).all():raise ValueError('Reações tangenciais não finitas.')
        area_total=physical_base(p).area
        ha=np.array([0.,0.,0.])
        hp=[]
        for s in src:
            hx,hy=_horizontal(p,s.Hx_kN,s.Hy_kN)
            if s.shape=='area':ha+=np.array([hx,hy,s.Mz_kNm])/area_total
            elif s.shape=='point':hp.append((*_local(p,s.x1,s.y1),hx,hy,s.Mz_kNm))
        for v in case.beam_actions:
            if p.name not in (v.get('start'),v.get('end')):continue
            for end,side in [('A','start'),('B','end')]:
                if v[side]!=p.name:continue
                f=v['global_force_'+end];hx,hy=_horizontal(p,-f[0],-f[1])
                hp.append((*_local(p,*v['global_'+end]),hx,hy,-f[5]))
    # The independent reference program validates centred columns, uniform
    # net pressure and concentric load. The symmetric clipped contour is valid
    # in this restricted domain; it is not an edge/corner eccentricity case.
    symmetric=(p.footprint_local is None and abs(x)<1e-8 and abs(y)<1e-8 and len(point)==1 and not beam and not lines
        and np.allclose(q,q[0],rtol=1e-8,atol=1e-8)
        and abs(matching[0][3])+abs(matching[0][4])<1e-8)
    gaps=[x-b/2+p.B/2,p.B/2-x-b/2,y-l/2+p.L/2,p.L/2-y-l/2]
    results=[];interference=False;reverse=False;beam_terminals=False
    reference_u={v[0]:v[3] for v in contours if v[-2]=='equidistante'}
    # Determine one coefficient for this support from the eligible ordinary
    # contours up to 2d. Do not classify a polygonal union or a residual cut
    # using the bounding rectangle. Where several ordinary configurations
    # are eligible, retain the most adverse of the Fig. 6.21N classes.
    beta_class=None;beta_fixed=None
    if simplified and p.footprint_local is None:
        sides=[LineString([(-p.B/2,-p.L/2),(-p.B/2,p.L/2)]),LineString([(p.B/2,-p.L/2),(p.B/2,p.L/2)]),LineString([(-p.B/2,-p.L/2),(p.B/2,-p.L/2)]),LineString([(-p.B/2,p.L/2),(p.B/2,p.L/2)])]
        classes=[]
        for a,reg,seg,u,ar,ay,ax,clipped,kind,residual in contours:
            if not (0<a<=2*d+1e-8) or residual or (kind!='equidistante' and u>=reference_u.get(a,float('inf'))-1e-8):continue
            hit=[i for i,line in enumerate(sides) if reg.intersection(line).length>1e-8]
            cls=simplified_class(hit)
            if cls is not None:classes.append(cls)
        if classes:
            beta_class=max(classes,key=SIMPLIFIED_BETA.__getitem__);beta_fixed=SIMPLIFIED_BETA[beta_class]
    point_beam=point+beam
    point_geom=np.asarray([Point(v[0],v[1]) for v in point_beam],dtype=object)
    hp_geom=np.asarray([Point(v[0],v[1]) for v in hp],dtype=object) if have_h else None
    line_tree=shapely.STRtree([line for line,_ in lines])
    for a,reg,seg,u,ar,ay,ax,clipped,kind,residual in contours:
        checkpoint()
        buffered=reg.buffer(1e-9);shapely.prepare(buffered)
        inside=np.flatnonzero(shapely.covers(buffered,point_geom))
        line_parts=[]
        for i in np.sort(line_tree.query(reg,predicate='intersects')):
            line,s=lines[i];part=line.intersection(reg)
            if part.length>1e-10:line_parts.append((s,part.length/line.length,part.centroid))
        soil=float(q@ar);smx=float(q@ay);smy=float(q@ax)
        N=qdead*float(sum(ar));Mx=qdead*float(sum(ay));My=qdead*float(sum(ax));trans=0.
        for i in inside:
            px,py,n,mx,my,label=point_beam[i]
            N+=n;Mx+=mx+n*(py-y);My+=my+n*(px-x)
            if label.startswith('VIGA:'):trans+=n;beam_terminals=True
            elif label.startswith('REACAO_NODAL') and label!=matching[0][-1]:interference=True
        for s,fraction,center in line_parts:
            interference=True;mx,my=_moment(p,s.Mx_kNm,s.My_kNm)
            N+=s.N_kN*fraction;Mx+=fraction*(mx+s.N_kN*(center.y-y));My+=fraction*(my+s.N_kN*(center.x-x))
        gross_mx,gross_my=Mx,My
        V=N-soil;Mx-=smx;My-=smy
        wrench=None
        if have_h:
            hx=float(hq[:,0]@ar)+ha[0]*float(sum(ar))
            hy=float(hq[:,1]@ar)+ha[1]*float(sum(ar))
            mz=float(hq[:,1]@ax-hq[:,0]@ay)+ha[2]*float(sum(ar))+ha[1]*float(sum(ax))-ha[0]*float(sum(ay))
            for i in np.flatnonzero(shapely.covers(buffered,hp_geom)):
                px,py,fx,fy,t=hp[i]
                hx+=fx;hy+=fy;mz+=t+(px-x)*fy-(py-y)*fx
            for s,f,center in line_parts:
                fx,fy=_horizontal(p,s.Hx_kN,s.Hy_kN)
                hx+=f*fx;hy+=f*fy;mz+=f*(s.Mz_kNm+(center.x-x)*fy-(center.y-y)*fx)
            wrench=[float(hx),float(hy),float(-V),float(-Mx),float(My),float(mz)]
        eligible=kind=='equidistante' or u<reference_u.get(a,float('inf'))-1e-8
        reverse|=eligible and (V < -1e-6 or matching[0][2]<=0)
        beta_details={}
        if simplified and residual:
            ved=abs(V)/(u*dmm);method='Corte residual: tensão média diagnóstica, não é uma verificação de punçoamento'
        elif symmetric and kind=='equidistante':
            ved=abs(V)/(u*dmm);method='6.49, pilar centrado e pressão uniforme, beta=1'
        elif clipped:
            dist=_line_distribution(seg,d,x,y,V,Mx,My)
            if dist.get('rank',0)<3 or dist.get('residual',1)>1e-6 or not isfinite(dist['vmax_MPa']):raise ValueError('Contorno aberto sem distribuição equilibrada.')
            from .punching_beta import general_open,inward_at_u1
            beta_details=general_open(seg,x,y,b,l,dmm,V,Mx,My,_W,_k,shape=='circular')
            ved=max(dist['vmax_MPa'],beta_details['vEd_MPa']);method='Envolvente 6.39/6.51 com transporte ao centróide e distribuição linear equilibrada — beta de bordo por fundamentar'
            # Exact reference branch only at u1, with no second edge clipping.
            if shape=='rectangular' and p.footprint_local is None and kind=='equidistante' and abs(a-2*d)<1e-8:
                if all(g<1e-8 or g>=2*d-1e-8 for g in gaps):
                    reduced=inward_at_u1(seg,x,y,b,l,d,V,Mx,My,gaps,_W,_k)
                    if reduced:
                        ved=max(ved,reduced['vEd_MPa']);beta_details['inward']=reduced;method+='; '+reduced['method']
        else:
            if shape=='circular':
                # 6.42 at u1 is not transplanted to arbitrary a; use general W.
                kx=ky=.6
            else:kx,ky=_k(l/b),_k(b/l)
            wx,wy=_W(seg,1,y),_W(seg,0,x)
            if min(wx,wy)<=1e-12:raise ValueError('W do perímetro nulo.')
            ved=(abs(V)/u+kx*max(abs(Mx),abs(gross_mx))/wx+ky*max(abs(My),abs(gross_my))/wy)/dmm
            method='6.51 por direção, envolvente dos momentos brutos e líquidos; soma conservadora das majorações (não expressão biaxial literal)'
        # At face no automatic relief of gross force by the soil: use at least
        # the same sectional distribution with soil credit removed when larger.
        if a==0 and not (simplified and residual):
            # Never give credit for favourable transfer at the column face
            # from an idealized coincident beam end (region D).
            ownN,ownMx,ownMy=matching[0][2:5]
            if symmetric and kind=='equidistante':
                ved=max(ved,abs(N)/(u*dmm),abs(ownN)/(u*dmm))
            elif not clipped:
                ved=max(ved,(abs(N)/u+kx*abs(gross_mx)/wx+ky*abs(gross_my)/wy)/dmm,
                        (abs(ownN)/u+kx*abs(ownMx)/wx+ky*abs(ownMy)/wy)/dmm)
            else:
                for nn,mmx,mmy in [(N,gross_mx,gross_my),(ownN,ownMx,ownMy)]:
                    gd=_line_distribution(seg,d,x,y,nn,mmx,mmy)
                    if gd.get('rank',0)<3 or gd.get('residual',1)>1e-6:raise ValueError('Distribuição bruta da face não equilibrada.')
                    ved=max(ved,gd['vmax_MPa'],general_open(seg,x,y,b,l,dmm,nn,mmx,mmy,_W,_k,shape=='circular')['vEd_MPa'])
            if p.footprint_local is not None and shape=='rectangular':
                face_geom=_support_shape(*support);base_geom=physical_base(p)
                x0,y0,x1,y1=face_geom.bounds
                sides=[LineString([(x0,y0),(x0,y1)]),LineString([(x1,y0),(x1,y1)]),LineString([(x0,y0),(x1,y0)]),LineString([(x0,y1),(x1,y1)])]
                flush=[0. if base_geom.boundary.buffer(1e-8).covers(side) else 1. for side in sides]
                u0=punching_u0(b,l,d,flush,shape,u)
            else:u0=punching_u0(b,l,d,gaps,shape,u)
            if u0<=1e-8:raise ValueError('Perímetro resistente na face nulo.')
            ved*=u/u0
            u=u0
            limit=vmax
        else:limit=vbase*2*d/a if a>0 else vmax
        # Preserve the general calculation for independent comparison; it is
        # not silently discarded even if the user requests simplified beta.
        general_ved=ved
        applied_beta=None
        if simplified and not residual and beta_fixed is not None:
            force=max(abs(V),abs(N),abs(matching[0][2])) if a==0 else abs(V)
            ved=simplified_stress(beta_fixed,force,u,dmm)
            applied_beta=beta_fixed
            method='β simplificado Fig. 6.21N — '+beta_class+'; aplicabilidade a confirmar (6.4.3(6), 6.4.4(2))'
        elif simplified and residual:
            method='Corte residual / região D: fora do domínio de β simplificado; valores apenas diagnósticos'
        elif simplified:
            method+='; β simplificado sem classificação geométrica demonstrada'
        results.append(dict(a_m=a,u_m=u,Vred_kN=V,Mx_red_kNm=Mx,My_red_kNm=My,
            Rsoil_kN=soil,downward_inside_kN=N,beam_N_inside_kN=trans,Mx_gross_kNm=gross_mx,My_gross_kNm=gross_my,
            wrench_6d_local=wrench,
            beta=ved*u*dmm/abs(V) if abs(V)>1e-8 else None,vEd_MPa=ved,vRd_MPa=limit,ratio=ved/limit,
            method=method,clipped=clipped,contour_kind=kind,beta_details=beta_details,eligible=eligible,mechanism_pending=bool(residual and (simplified or not symmetric))))
        if simplified:
            results[-1].update(beta=applied_beta,beta_mode=beta_mode,beta_class=beta_class if applied_beta is not None else None,beta_applicability_pending=True,vEd_general_MPa=None if residual else general_ved,general_ratio=None if residual else general_ved/limit)
            if applied_beta is not None:
                results[-1].update(vEd_simplified_MPa=ved,beta_force_kN=force)
            if residual:
                # A cut is not a punching-resistance comparison. Keep the
                # integrated force and mean stress only, without an EC2 6.50
                # resistance or utilization assigned to a different mechanism.
                results[-1].update(vRd_MPa=None,ratio=None,diagnostic_mean_v_MPa=ved)
    if not any(r['a_m']>0 for r in results):raise ValueError('Sem perímetro resistente exterior à face.')
    face=results[0]
    valid=[g for g in results[1:] if g['eligible'] and not g['mechanism_pending']]
    excluded=[g for g in results[1:] if g['eligible'] and g['mechanism_pending']]
    if simplified:
        gov=max(valid,key=lambda r:r['ratio']) if valid else None
        unresolved=max(excluded,key=lambda r:r['vEd_MPa']) if excluded else None
    else:
        gov=max(valid,key=lambda r:r['ratio']) if valid else max(excluded,key=lambda r:r['ratio'])
        unresolved=max(excluded,key=lambda r:r['ratio']) if excluded else None
    # Do not multiply gross force by the beta of near-zero reduced shear:
    # that quotient can diverge even with a finite moment and finite stress.
    # Gross face distribution is an independent conservative screening check.
    # Full beta for 6.53 at u1 is still required for eccentric edge cases.
    face['method']='6.53, AC:2012: ação bruta; envolvente da ação do pilar e das ações no volume; '+face['method']
    if not simplified:face['beta']=None
    if not edge and not symmetric and face['vRd_MPa'] is not None:
        # 6.53 uses beta at u1, not only a distribution at the column face.
        # Use gross actions (no favourable soil or beam deduction) at u1.
        at2=next((v for v in reversed(contours) if abs(v[0]-2*d)<1e-8 and not v[-3] and v[-2]=='equidistante'),None)
        if at2 is not None:
            seg2,u2=at2[2],at2[3];wx2,wy2=_W(seg2,1,y),_W(seg2,0,x)
            if min(wx2,wy2)>1e-12:
                own=matching[0];kx,ky=(.6,.6) if shape=='circular' else (_k(l/b),_k(b/l))
                gross=abs(own[2])+u2*(kx*abs(own[3])/wx2+ky*abs(own[4])/wy2)
                value=gross/(face['u_m']*dmm)
                if simplified and face.get('beta') is not None:
                    face['vEd_general_MPa']=max(face['vEd_general_MPa'],value)
                    face['general_ratio']=face['vEd_general_MPa']/face['vRd_MPa']
                else:
                    face['vEd_MPa']=max(face['vEd_MPa'],value)
                    face['ratio']=face['vEd_MPa']/face['vRd_MPa']
                    face['method']+='; envolvente adicional de beta em u1 (6.53)'
                    if simplified:
                        face['vEd_general_MPa']=face['vEd_MPa'];face['general_ratio']=face['ratio']
    general_governing=max((g for g in valid if g.get('general_ratio') is not None),key=lambda g:g['general_ratio'],default=None) if simplified else None
    from .punching_beta import audit_simplified_applicability
    applicability=audit_simplified_applicability(results,beta_class=beta_class,gaps=gaps,polygon=p.footprint_local is not None,interference=interference,reverse=reverse,beam_terminals=beam_terminals,residual=unresolved is not None) if simplified else None
    return dict(beta_applicability=applicability,face=face,governing=gov,general_governing=general_governing,perimeters=results,d_mm=dmm,rho=rho,beta_mode=beta_mode,beta_class=beta_class,beta_simplified=beta_fixed,beta_applicability_pending=simplified,
        edge=edge and not symmetric,interference=interference,reverse=reverse,source=matching[0][-1],unqualified_contour=unresolved,
        note='Pressão efetiva por células tributárias; peso/aterro menos impulsão e ações pontuais/lineares dentro do contorno, incluindo forças globais das vigas. Armadura candidata; confirmar amarração, tensões de membrana, regiões D e convergência local.')


def _supports(p,entry,config):
    if entry['kind']=='isolated':
        g=Geometry(**entry['geometry']);return [(str(entry['nodes'][0]),(g.column_offset_x,g.column_offset_y,g.bx,g.bx if g.column_shape=='circular' else g.ly,g.column_shape))]
    ext=ExtendedProject.from_dict(entry['extended']);out=[]
    for s in ext.supports:out.append((str(s.node),(s.x,s.y,s.bx,s.bx if s.shape=='circular' else s.ly,s.shape)))
    for r in config.get('supplemental_nodal_loads',[]):
        if r.get('foundation')!=p.name:continue
        if not r.get('xyz') or not all(k in r for k in ('bx','ly','shape')):continue
        x,y=_local(p,*r['xyz'][:2]);out.append((str(r['node']),(x,y,r['bx'],r['bx'] if r['shape']=='circular' else r['ly'],r['shape'])))
    return out


def _union_frame(physical, member):
    """Use the original support axes without replacing the physical polygon."""
    from dataclasses import replace
    from .punching_mesh import physical_base
    angle=radians(physical.angle_deg);c,s=cos(angle),sin(angle)
    q=replace(physical,angle_deg=member.angle_deg)
    verts=tuple(_local(q,physical.x+c*x-s*y,physical.y+s*x+c*y)
                for x,y in list(physical_base(physical).exterior.coords)[:-1])
    return replace(q,B=2*max(abs(x) for x,y in verts),L=2*max(abs(y) for x,y in verts),footprint_local=verts)


def _global_support(p,support):
    x,y,*rest=support;a=radians(p.angle_deg);c,s=cos(a),sin(a)
    return (p.x+c*x-s*y,p.y+s*x+c*y,*rest)


def punching_checks(result,config,entries,project,pads,spatial_sources):
    from .calculation_progress import report, checkpoint
    from dataclasses import replace
    from .foundation_network import NetworkPad
    from .network_opensees3d import NetworkSpatialAction
    from .network_rebar_search import choose_pair
    from .punching_reinforcement import propose
    beta_mode=getattr(project,'network_punching_beta_mode','general')
    beta_options={} if beta_mode=='general' else dict(beta_mode=beta_mode)
    byname={e['name']:e for e in entries};cache=PunchingGeometryCache();srcs=defaultdict(list)
    for s in spatial_sources:srcs[s.case,s.pad].append(s)
    steel={(r['element'],r['section'][0]):r for r in result.design_screen if r.get('section','').startswith(('x —','y —')) and r.get('As_provided') and r.get('d_mm')}
    individual=result.mesh_audit.get('individual_design')
    if individual:
        from .network_individual_design import plate_candidates
        faces=plate_candidates(result)
        steel={(n,k[0]):r for (n,k),r in faces.items() if k.endswith('_inf')}
    joined={n for pair in config.get('continuity_pairs',[]) for n in pair}
    owners={m:u['name'] for u in result.union_audit for m in u.get('members',[])}
    all_details=defaultdict(list);contexts={};trial={};exterior_sources={}
    def cover(name):return byname[name].get('geometry',{}).get('c_nom',project.geometry.c_nom)
    eligible=[c for c in result.cases if c.kind=='ELU' and c.status=='VERIFICAR']
    if not eligible:return
    # Group by physical support, not by load case. This allows bounded geometry
    # cache to serve successive combinations before eviction on large networks.
    # Within each case the order of supports, records and details is unchanged.
    case_contexts=[]
    for case_index,c in enumerate(eligible):
        records=c.horizontal_audit.setdefault('ec2_candidate_checks',[])
        physical={v['name']:NetworkPad(**v) for v in c.horizontal_audit.get('punching_union_pads',[])}
        union_src=defaultdict(list)
        for v in c.horizontal_audit.get('punching_union_sources',[]):union_src[v['pad']].append(NetworkSpatialAction(**v))
        case_contexts.append((case_index,c,records,physical,union_src))
    support_groups=[(p,_supports(p,byname[p.name],config)) for p in pads]
    total_tasks=len(eligible)*sum(max(1,len(supports)) for _,supports in support_groups)
    completed=0;first_success={};support_index=-1
    for p,supports in support_groups:
        if not supports:
            for _,c,records,_,_ in case_contexts:
                report('Punçoamento e regiões D',completed,total_tasks,f'{c.case} · {p.name}');completed+=1
                records.append(_pending(p.name,'Punçoamento / apoios de parede',REF,'Sem pilar pontual no cadastro; extremidades de parede e regiões D exigem verificação própria.'))
            continue
        for node,support in supports:
            support_index+=1
            for case_index,c,records,physical,union_src in case_contexts:
                report('Punçoamento e regiões D',completed,total_tasks,f'{c.case} · {p.name} · nó {node}');completed+=1
                label='Punçoamento — nó '+node
                try:
                    if p.name in joined:raise ValueError('Interface equalDOF: fluxo transmitido no corte exige recuperação de subdomínio; não tratar como bordo livre.')
                    cover_m=cover(p.name);q=p;sup=support;source=srcs[c.case,p.name];basis='armadura candidata da placa'
                    if p.name in owners:
                        name=owners[p.name]
                        if name not in physical:raise ValueError('União sem geometria física e ações após fusão: recalcular com recuperação de placas.')
                        q=_union_frame(physical[name],p)
                        gx,gy,b,l,shape=_global_support(p,support);sup=(*_local(q,gx,gy),b,l,shape);source=union_src[name]
                        cover_m=max(cover(m) for m,o in owners.items() if o==name)
                        # A union has one physical reinforcement layout. Do not
                        # import incompatible candidates from the original pads.
                        if all((name,k) in steel for k in ('x','y')) and abs((p.angle_deg+45)%90-45)<1e-8:
                            bars=[steel[name,'x'],steel[name,'y']]
                            if round(p.angle_deg/90)%2:bars.reverse()
                        else:
                            # Explicit minimum catalogue trial, NOT adopted steel
                            # or a flexural design of the union. Enables numerical
                            # demand recovery even on adaptive meshes.
                            key=(name,cover_m,q.h)
                            if key not in trial:
                                geo=replace(project.geometry,h=q.h,c_nom=cover_m)
                                pair=choose_pair([(0.,0.,0.),(0.,0.,0.)],geo,project.materials)
                                trial[key]=[dict(d_mm=r.d_mm,As_provided=r.As_provided_mm2_per_m,bars=f'Ø{r.diameter_mm:g}//{r.spacing_mm:g}') for r,_ in pair] if pair else None
                            bars=trial[key];basis='armadura mínima de ensaio (não dimensionada à flexão nem adotada); eixos locais do apoio'
                            if bars is None:raise ValueError('Sem disposição mínima admissível para a união.')
                    else:
                        if all((p.name,k) in steel for k in ('x','y')):
                            bars=[steel[p.name,'x'],steel[p.name,'y']]
                        else:
                            key=(p.name,cover_m,q.h)
                            if key not in trial:
                                pair=choose_pair([(0.,0.,0.),(0.,0.,0.)],replace(project.geometry,h=q.h,c_nom=cover_m),project.materials)
                                trial[key]=[dict(d_mm=r.d_mm,As_provided=r.As_provided_mm2_per_m,bars=f'Ø{r.diameter_mm:g}//{r.spacing_mm:g}') for r,_ in pair] if pair else None
                            bars=trial[key];basis='armadura mínima de ensaio (não dimensionada à flexão nem adotada)'
                            if bars is None:raise ValueError('Sem disposição mínima admissível para a comparação.')
                    if not source:raise ValueError('Sem ações espaciais rastreadas.')
                    v=evaluate(q,c,sup,node,source,bars,project.materials,cache,**beta_options)
                    if individual and v['reverse'] and q.name==p.name:
                        if all((p.name,k+'_sup') in faces for k in ('x','y')):
                            bars=[faces[p.name,k+'_sup'] for k in ('x','y')];basis='base candidata superior — inversão, sem crédito de reforço não ancorado'
                            v=evaluate(q,c,sup,node,source,bars,project.materials,cache,**beta_options)
                        else:basis+='; face superior indisponível — hipótese de ensaio sem aprovação'
                    v.update(case=c.case,physical_element=q.name,steel_basis=basis,steel_trial=bars,local_angle_deg=q.angle_deg,local_origin_m=(q.x,q.y),support_local_m=tuple(sup[:2]))
                    if q.name!=p.name:v['note']+=' União física: integração sobre a placa total, com as ações já fundidas; '+basis+'.'
                    elif 'ensaio' in basis:v['note']+=' '+basis+'.'
                    for title,g in [('face u0',v['face']),('perímetro crítico',v['governing'])]:
                        if g is None:
                            records.append(_pending(p.name,label+' / '+title,REF,'Sem perímetro convencional demonstrado; consultar cortes residuais.'));continue
                        if g.get('mechanism_pending') and beta_mode=='simplified':
                            records.append(_pending(p.name,label+' / '+title,REF,'Face/contorno residual sem mecanismo de punçoamento demonstrado.'));continue
                        note=v['note']+' '+g['method']
                        if v['edge']:note+=' Bordo/canto: comparação de alternativas abertas e beta; pormenor e aplicabilidade por confirmar.'
                        if v['interference']:note+=' Interferência com outros apoios/carga de parede.'
                        if v['reverse']:note+=' Inversão de esforço: verificar armadura da face oposta e ligação.'
                        row=_comparison(p.name,label+' / '+title,g['vEd_MPa'],g['vRd_MPa'],'MPa',REF,note)
                        row.update(g,ratio=g['ratio'],d_mm=v['d_mm'],rho=v['rho'],support_node=node,physical_element=q.name,steel_basis=basis)
                        if g.get('mechanism_pending'):row['status']='POR VERIFICAR';row['note']+=' Contorno residual sem mecanismo de punçoamento qualificado; valores meramente diagnósticos.'
                        elif row['status']=='NÃO OK':row['status']='CANDIDATO DESFAVORÁVEL'
                        elif v.get('beta_applicability_pending') or v['edge'] or v['interference'] or v['reverse'] or q.name!=p.name or 'ensaio' in basis or v['unqualified_contour'] is not None:row['status']='POR VERIFICAR'
                        if v.get('beta_applicability_pending'):
                            row['note']+=' β simplificado solicitado; aplicabilidade regulamentar não demonstrada. Comparação geral conservada em vEd_general_MPa. '+ ' '.join(v['beta_applicability']['reasons'])
                            row['beta_applicability']=v['beta_applicability']
                        records.append(row)
                    if beta_mode=='simplified' and v['face'].get('general_ratio') is not None:
                        g=v['face']
                        row=_comparison(p.name,label+' / face — comparação geral',g['vEd_general_MPa'],g['vRd_MPa'],'MPa',REF,'Comparação geral independente de β simplificado; não constitui verificação final.')
                        row.update(a_m=0.,u_m=g['u_m'],support_node=node,physical_element=q.name,status='CANDIDATO DESFAVORÁVEL' if g['general_ratio']>1 else 'POR VERIFICAR')
                        records.append(row)
                    if beta_mode=='simplified' and v.get('general_governing') is not None:
                        g=v['general_governing']
                        row=_comparison(p.name,label+' / envolvente geral independente',g['vEd_general_MPa'],g['vRd_MPa'],'MPa',REF,'Comparação pelo método geral em todos os perímetros convencionais elegíveis; não é aprovação regulamentar.')
                        row.update(a_m=g['a_m'],u_m=g['u_m'],support_node=node,physical_element=q.name,status='CANDIDATO DESFAVORÁVEL' if g['general_ratio']>1 else 'POR VERIFICAR')
                        records.append(row)
                    if v['unqualified_contour'] is not None:
                        g=v['unqualified_contour']
                        records.append(dict(_pending(p.name,'Esforço transverso residual — nó '+node,REF+'; EC2 6.2 / 6.5','Contorno interrompido por bordos opostos ou várias fronteiras; não constitui mecanismo de punçoamento demonstrado. Verificar corte unidirecional e região D.'),diagnostic_effect_MPa=g['vEd_MPa'],diagnostic_ratio=g['ratio'],Vred_kN=g['Vred_kN'],Rsoil_kN=g['Rsoil_kN'],Mx_red_kNm=g['Mx_red_kNm'],My_red_kNm=g['My_red_kNm'],a_m=g['a_m'],u_m=g['u_m'],physical_element=q.name,support_node=node))
                    detail=dict(element=p.name,node=node,**v)
                    if v['interference'] or v['reverse'] or v['unqualified_contour'] is not None or (v.get('beta_applicability') or {}).get('beam_terminals_in_volume') or any(abs(g.get('beam_N_inside_kN',0.))>1e-8 for g in v['perimeters']):
                        from .d_region_stm import irregular_demand
                        c.horizontal_audit.setdefault('punching_d_regions',[]).append(dict(element=p.name,node=node,**irregular_demand(v)))
                    c.horizontal_audit.setdefault('punching_details',[]).append(detail)
                    key=(p.name,node);all_details[key].append((c,detail));contexts[key]=(q,sup,cover_m);exterior_sources[key,c.case]=source
                    first_success.setdefault(key,(case_index,support_index))
                except (ValueError,KeyError,ArithmeticError,TypeError,GEOSException) as exc:records.append(_pending(p.name,label,REF,str(exc)))
    # One common candidate, not a different set of bars in each combination.
    total_elu=sum(c.kind=='ELU' for c in result.cases)
    # Preserve the original case-major ordering of first successful checks,
    # including supports whose first combination was rejected.
    report('Punçoamento e regiões D',completed,total_tasks,'Concluído')
    for index,key in enumerate(sorted(all_details,key=first_success.__getitem__)):
        items=all_details[key]
        report('Armaduras de punçoamento',index,len(all_details),f'{key[0]} · nó {key[1]}')
        q,sup,cover_m=contexts[key]
        try:proposal=propose(q,sup,[v for c,v in items],project.materials,cover_m*1000,_support_shape)
        except (ValueError,KeyError,ArithmeticError,TypeError,GEOSException) as exc:proposal={'status':'POR VERIFICAR','reason':str(exc)}
        if proposal.get('rings'):
            from .punching_closure import audit_outer_actual
            for c,v in items:
                checkpoint()
                try:
                    ext=evaluate(q,c,sup,key[1],exterior_sources[key,c.case],v['steel_trial'],project.materials,cache,radii_override=(proposal['aout_m'],),**beta_options)
                    audit_outer_actual(proposal,c.case,ext)
                except (ValueError,KeyError,ArithmeticError,TypeError,GEOSException) as exc:
                    audit_outer_actual(proposal,c.case,None,error=str(exc))
            proposal['adverse']=sum(g['status']=='NÃO OK' for g in proposal['perimeter_checks'])
            proposal['outer_pending']=sum(g['status']=='POR VERIFICAR' for g in proposal['perimeter_checks'] if g['contour_kind']=='exterior 6.54')
            proposal['resistance_comparisons_satisfied']=bool(proposal['coverage_ok'] and not proposal['adverse'] and not proposal['inner_pending'] and not proposal['outer_pending'] and all(g['status']=='OK COMPARAÇÃO' for g in proposal['perimeter_checks']))
            if not proposal['resistance_comparisons_satisfied'] and not proposal['anchorage_geometry_adverse']:
                proposal['status']='CANDIDATO — RESISTÊNCIA DOS CONTORNOS NÃO DEMONSTRADA'
            proposal['reason']+=' Contorno exterior: ações e reação efetivamente integradas para cada ELU, quando disponíveis.'
        if beta_mode=='simplified':
            proposal['beta_applicability_pending']=True
            proposal['beta_applicability_conflicts']=sum(v['beta_applicability']['simplified_below_general_above'] for _,v in items)
            proposal['beta_applicability_cases_with_conflict']=sum(v['beta_applicability']['simplified_below_general_above']>0 for _,v in items)
            proposal['resistance_comparisons_satisfied']=False
            if proposal.get('status')=='SEM NECESSIDADE INDICADA':proposal['status']='POR VERIFICAR'
            proposal['reason']+=' β simplificado: aplicabilidade regulamentar ainda não demonstrada; não adotar.'
        proposal.update(element=key[0],node=key[1],physical_element=q.name,elu_evaluated=len(items),elu_total=total_elu,complete=len(items)==total_elu,local_angle_deg=q.angle_deg,local_origin_m=(q.x,q.y))
        if len(items)!=total_elu:proposal['reason']+=' Envolvente ELU incompleta; não adotar.'
        if any('ensaio' in v['steel_basis'] for c,v in items):proposal['reason']+=' Armadura longitudinal de ensaio, não adotada; rever antes de utilizar.'
        result.design_screen.append(dict(proposal,section='Punçoamento — nó '+key[1]))
        for c,v in items:
            v['reinforcement_summary']={k:x for k,x in proposal.items() if k not in ('rings','perimeter_checks','anchorage_checks')}

            for row in proposal.get("perimeter_checks",[]):
                if row["case"]==c.case:
                    c.horizontal_audit.setdefault("punching_reinforced_checks",[]).append(dict(element=key[0],node=key[1],**row))
