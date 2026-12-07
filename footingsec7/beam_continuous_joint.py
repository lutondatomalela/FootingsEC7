"""Continuous longitudinal bars through a near-collinear beam joint.

Postprocessing only. No FE changes. A shared physical bar is evaluated once,
not two overlapping anchors. The idealized face actions and differential bond
screen are not a validated D-region stress field, splice, or execution detail.
Coordinates in metres for external geometry; internal path lengths in mm.
"""
from math import atan2, cos, sin, tan, pi, ceil, isfinite
import numpy as np
from shapely.geometry import LineString, Point
from .cage_geometry import _polyline_distance
from .foundation import concrete_properties
from .joint_d_regions import straight_bond_screen
from .section_biaxial import candidate_bars, check_candidate_biaxial
from .beam_longitudinal_reserve import longitudinal_reserve
from .beam_span_actions import uniform_span_actions
from .network_beam_anchorage import connected_ray_length
from dataclasses import replace


def _unit(v):
    p=np.asarray(v,float);norm=np.linalg.norm(p)
    if p.shape!=(2,) or not np.isfinite(p).all() or norm<1e-10:raise ValueError('Direção de viga inválida.')
    return p/norm


def _left(v):return np.array([-v[1],v[0]])


def _cross(a,b):return float(a[0]*b[1]-a[1]*b[0])


def _fillet(a,b,u,v,r):
    """Tangent arc connecting two oriented lines. No sharp kink or offset jump."""
    turn=atan2(_cross(u,v),float(u@v))
    if abs(turn)<1e-9:
        if abs(_cross(b-a,u))>1e-6 or (b-a)@u<=0:raise ValueError('Linhas paralelas sem continuidade física.')
        L=float(np.linalg.norm(b-a));return np.asarray([a,b]),L,0.,0.,turn
    if abs(turn)>pi/6:raise ValueError('Ligação fora do domínio de quase alinhamento (30 graus).')
    t,s=np.linalg.solve(np.column_stack([u,v]),b-a)
    setback=r*tan(abs(turn)/2)
    if min(t,s)<setback-1e-7:raise ValueError('Dobra tangente não cabe entre os planos de referência.')
    c=a+t*u;start=c-setback*u;stop=c+setback*v
    center=start+np.sign(turn)*r*_left(u);rad=start-center
    angles=np.linspace(0,turn,25)
    arc=np.array([center+cos(x)*rad+sin(x)*_left(rad) for x in angles])
    if np.linalg.norm(arc[-1]-stop)>1e-6:raise ArithmeticError('Erro de tangência da dobra.')
    return np.vstack([a,arc,b]),float(t+s-2*setback),r*abs(turn),r*(1-cos(abs(turn)/48)),turn


def common_joint_paths(base,face,end_a,end_b,beam_a,beam_b,cand_a,cand_b,cover,mat,*,pad_h_m,pad_cover_m,domain="support_face"):
    """Use near planes of the actual wholly supported face and actual bar axes.

    Each endpoint descriptor has global_A/B and side. The two endpoints must
    be at the same node. Match y in the direction of travel and z exactly.
    A bar radius plus cover and circular-arc sagitta must fit the receiving
    prism. A full-fyd mandrel screen is applied even for small turns. No
    splices, bar offsets or different diameters are silently credited.
    """
    if not all(isfinite(x) and x>0 for x in (cover,pad_h_m,pad_cover_m)) or base.is_empty or not base.is_valid:raise ValueError('Prisma da ligação inválido.')
    def data(e):
        s=e['side'];a,b=np.asarray(e['global_A'],float),np.asarray(e['global_B'],float)
        if s not in ('A','B') or a.shape!=(2,) or b.shape!=(2,) or not np.isfinite(np.r_[a,b]).all():raise ValueError('Extremidade inválida.')
        u=_unit(b-a);return (a if s=='A' else b),u,(u if s=='A' else -u),float(np.linalg.norm(b-a))
    O,ua,da,La=data(end_a);P,ub,db,Lb=data(end_b)
    if np.linalg.norm(P-O)>1e-7:raise ValueError('As vigas não partilham o mesmo nó físico.')
    if face is None or face.is_empty or not face.is_valid or face.geom_type!='Polygon' or not base.buffer(1e-8).covers(face) or not face.buffer(1e-8).covers(Point(O)):raise ValueError('Face física comum não validada.')
    if domain not in ("support_face","receiving_prism"):raise ValueError("Domínio de transferência inválido.")
    u,v=-da,db
    turn=atan2(_cross(u,v),float(u@v))
    if abs(turn)>pi/6:raise ValueError('Vigas não suficientemente alinhadas para esta topologia.')
    phi=float(cand_a['beam_bar_diameter_mm'])
    if phi!=float(cand_b['beam_bar_diameter_mm']):raise ValueError('Diâmetros diferentes sem ligação demonstrada.')
    aa=np.asarray(candidate_bars(beam_a,cand_a,cover,mat),float);bb=np.asarray(candidate_bars(beam_b,cand_b,cover,mat),float)
    if len(aa)!=len(bb):raise ValueError('Número de varões diferente sem ligação demonstrada.')
    # Match the transverse coordinate relative to the direction of travel.
    ya=aa[:,0]*float(ua@u);yb=bb[:,0]*float(ub@v)
    dist_a=max(float((np.asarray(q)-O)@da) for q in face.exterior.coords)
    dist_b=max(float((np.asarray(q)-O)@db) for q in face.exterior.coords)
    if not 0<dist_a<La or not 0<dist_b<Lb:raise ValueError('Planos de referência fora dos vãos.')
    cover_mm=pad_cover_m*1000;fcd=concrete_properties(replace(mat,fck=min(mat.fck,55.)))['fcd'];fyd=concrete_properties(mat)['fyd'];margin=cover_mm+phi/2
    ab_min=min([margin]+[abs(a-b)/2 for a in aa[:,1] for b in aa[:,1] if abs(a-b)>1e-7])
    mandrel=5*ceil(max((4 if phi<=16 else 7)*phi,pi*phi**2/4*fyd*(1/ab_min+1/(2*phi))/fcd)/5.)
    radius=(mandrel+phi)/2
    support_distances=(dist_a,dist_b)
    if domain=='receiving_prism':
        # Explore a physically available transfer region, not an assumed
        # effective anchorage length. Each plane is common to all bars; never
        # cross a gap or count disconnected concrete. 1 mm construction of
        # the diagnostic plane inside the covered polygon (not a tolerance
        # relaxation or an allowance for execution).
        safe_ray=base.buffer(-margin/1000,quad_segs=64)
        distances=[]
        for arr,axis,direction,L,dmin in ((aa,ua,da,La,dist_a),(bb,ub,db,Lb,dist_b)):
            l=min(connected_ray_length(safe_ray,O+y*_left(axis)/1000,direction) for y,z,A in arr)
            l=min(l,L)-.001
            if l<dmin-1e-8:raise ValueError('Prisma coberto não contém os planos da face do apoio.')
            distances.append(l)
        dist_a,dist_b=distances
    clear=max(20.,mat.max_aggregate_mm+5,phi);paths=[];seen=set()
    for i,(y,z,A) in enumerate(aa):
        matches=[j for j in range(len(bb)) if abs(ya[i]-yb[j])<=1e-7 and abs(z-bb[j,1])<=1e-7 and abs(A-bb[j,2])<=1e-7]
        if len(matches)!=1 or matches[0] in seen:raise ValueError('Correspondência física dos varões não demonstrada.')
        j=matches[0];seen.add(j)
        if abs(z)+margin>pad_h_m*500+1e-7:raise ValueError('Recobrimento vertical insuficiente na ligação.')
        a=1000*dist_a*da+y*_left(ua);b=1000*dist_b*db+bb[j,0]*_left(ub)
        xy,straight,arc,sag,angle=_fillet(a,b,u,v,radius)
        world=O+xy/1000;safe=base.buffer(-(margin+sag)/1000,quad_segs=64)
        if safe.is_empty or not safe.buffer(1e-9).covers(LineString(world)):raise ValueError('Trajeto contínuo fora do betão com recobrimento.')
        xyz=np.c_[world*1000,np.full(len(world),z)]
        # Include both full span axes to check all shared bars against each
        # other, without counting the nominal centre overlap twice.
        xa=O+La*da+y*_left(ua)/1000;xb=O+Lb*db+bb[j,0]*_left(ub)/1000
        full=np.vstack([[* (xa*1000),z],xyz,[*(xb*1000),z]])
        paths.append(dict(bar_A=i+1,bar_B=j+1,phi_mm=phi,area_mm2=float(A),axis_mm=xyz.tolist(),full_axis_mm=full.tolist(),straight_mm=straight,arc_mm=arc,sag_mm=sag,mandrel_mm=mandrel,ab_mm=ab_min,turn_deg=angle*180/pi))
    smallest=float('inf')
    for i,a in enumerate(paths):
        for b in paths[i+1:]:
            gap=_polyline_distance(np.asarray(a['full_axis_mm']),np.asarray(b['full_axis_mm']))-phi-a['sag_mm']-b['sag_mm']
            smallest=min(smallest,gap)
            if gap<clear-1e-7:raise ValueError('Distância livre insuficiente entre varões contínuos.')
    return dict(paths=paths,domain=domain,support_distance_A_m=support_distances[0],support_distance_B_m=support_distances[1],angle_deg=float(turn*180/pi),distance_A_m=dist_a,distance_B_m=dist_b,min_clear_mm=smallest,clear_required_mm=clear,mandrel_mm=mandrel,scope='Trajetos contínuos candidatos; no prisma receptor, a extensão geométrica não é comprimento eficaz demonstrado; sem estribos, arranques, armadura da sapata, restantes vigas ou validação STM.')


def face_actions(row,side,distance_m):
    """Transport along the original uniform-load beam, not a new FE solve."""
    L=float(row['span_m']);w=float(row['uniform_weight_per_m_kN'] if 'uniform_weight_per_m_kN' in row else row['uniform_weight_kN_m'])
    if side not in ('A','B') or not isfinite(distance_m) or not 0<distance_m<L:raise ValueError('Plano de avaliação inválido.')
    uniform_span_actions(row['end_A'],row['end_B'],L,w)
    x=distance_m if side=='A' else L-distance_m
    n,vy,vz,t,my,mz=map(float,row['end_A'])
    return [-n,-vy,-vz+w*x,-t,-my-vz*x+w*x*x/2,-mz+vy*x]


def stress_intervals(beam,candidate,cover,mat,actions):
    """Signed tensile stress interval, with conservative supplementary demand."""
    r=check_candidate_biaxial(beam,candidate,cover,mat,actions);q=longitudinal_reserve(beam,candidate,cover,mat,actions,r)
    if not q['passed'] or q['concrete_screen']>1+1e-9 or q['stirrup_ratio']>1+1e-9:raise ValueError('Comparação concomitante na face não satisfeita.')
    bars=np.asarray(r['bar_centroids_yz_mm2']);fyd=concrete_properties(mat)['fyd'];add=(np.asarray(q['torsion_per_bar_mm2'])+np.asarray(q['shear_per_bar_mm2']))*fyd/bars[:,2]
    ss=-np.asarray([x['steel_compression_MPa'] for x in r['checks']]);lo=ss.min(axis=0);hi=(ss+add).max(axis=0)
    if not np.isfinite(np.r_[lo,hi]).all() or np.any(lo< -fyd-1e-7) or np.any(hi>fyd+1e-7):raise ValueError('Tensões na face inválidas.')
    return lo,hi


def differential_bond(paths,states,expected_ids,mat):
    """Necessary screen for change in axial bar force, matched by ELU identity.
    Credit only straight segments, no curved bond. Not an anchorage check of
    interrupted bars and not proof of actual force transfer or confinement.
    """
    ids=[str(r['case']) for r in states];expected=list(map(str,expected_ids))
    if not expected or len(set(expected))!=len(expected) or len(set(ids))!=len(ids) or set(ids)!=set(expected):raise ValueError('Cobertura ELU da ligação incompleta.')
    if not paths:raise ValueError('Sem varões contínuos.')
    n=len(paths);indices=set(range(1,n+1))
    if {p['bar_A'] for p in paths}!=indices or {p['bar_B'] for p in paths}!=indices:raise ValueError('Correspondência dos varões incompleta ou repetida.')
    fyd=concrete_properties(mat)['fyd']
    for row in states:
        for k in ('lo_A','hi_A','lo_B','hi_B'):
            vals=np.asarray(row[k],float)
            if vals.shape!=(n,) or not np.isfinite(vals).all() or np.any(abs(vals)>fyd+1e-7):raise ValueError('Inventário de tensões incompatível.')
    out=[]
    for p in paths:
        i,j=p['bar_A']-1,p['bar_B']-1;phi=p['phi_mm'];A=p['area_mm2'];fbd,*_=straight_bond_screen(phi,mat)
        if not all(isfinite(x) and x>0 for x in (phi,A,p['straight_mm'],fbd)) or abs(A-pi*phi**2/4)>1e-7*max(1.,A):raise ValueError('Geometria de aderência inválida.')
        max_diff=-1.;governing=None
        for row in states:
            a,b,c,d=(float(row[k][t]) for k,t in [('lo_A',i),('hi_A',i),('lo_B',j),('hi_B',j)])
            if not all(isfinite(x) for x in (a,b,c,d)) or a>b or c>d:raise ValueError('Intervalo de tensões inválido.')
            delta=max(abs(a-d),abs(b-c))*A/1000
            if delta>max_diff:max_diff=delta;governing=dict(case=row['case'],stress_A_MPa=[a,b],stress_B_MPa=[c,d])
        capacity=pi*phi*p['straight_mm']*fbd/1000
        out.append(dict(bar_A=i+1,bar_B=j+1,force_change_kN=max_diff,bond_screen_kN=capacity,ratio=max_diff/capacity,governing=governing))
    return dict(variant_count=len(ids),passed=all(r['ratio']<=1+1e-9 for r in out),bars=out,scope='Comparação necessária da variação concomitante da força axial dos varões contínuos; aderência desfavorável e só nos tramos retos. Não demonstra repartição de tensões, fendilhação local, confinamento, força de desvio ou resistência integral do nó.')


def bar_transfer_envelope(paths, states, expected_cases):
    """Bound the end-force resultant on each bar within matched load cases.

    For tensile-positive end forces, the vector on the surrounding concrete
    is -Ta*u + Tb*v. Resolve it along the bisector and its signed left normal.
    Endpoint stresses are interval bounds. Extremes in different rows or
    components must not be added as if they were simultaneous.
    """
    ids = [row['case'] for row in states]
    expected = list(expected_cases)
    if not ids or len(ids) != len(set(ids)) or sorted(expected) != sorted(ids):
        raise ValueError('Cobertura ELU da transferência incompleta.')
    count = len(paths)
    if not count or any(sorted(p[key] for p in paths) != list(range(1, count+1))
                        for key in ('bar_A', 'bar_B')):
        raise ValueError('Correspondência dos varões inválida.')
    bounds = np.array([[s[k] for k in ('lo_A','hi_A','lo_B','hi_B')] for s in states], float)
    if (bounds.shape != (len(ids),4,count) or not np.isfinite(bounds).all()
        or np.any(bounds[:,0] > bounds[:,1]) or np.any(bounds[:,2] > bounds[:,3])):
        raise ValueError('Intervalos de tensão inválidos.')
    results = []
    for path in paths:
        area = float(path['area_mm2'])
        angle = float(path['turn_deg']) * pi/180
        if not isfinite(angle) or abs(angle) > pi/6+1e-10 or not isfinite(area) or area <= 0:
            raise ValueError('Geometria do varão fora do domínio.')
        i, j = path['bar_A']-1, path['bar_B']-1
        factor = area/1000  # MPa * mm² to kN
        normal = factor*sin(angle/2)*np.stack(
            [bounds[:,0,i]+bounds[:,2,j], bounds[:,1,i]+bounds[:,3,j]], axis=1)
        longitudinal = factor*cos(angle/2)*np.stack(
            [bounds[:,2,j]-bounds[:,1,i], bounds[:,3,j]-bounds[:,0,i]], axis=1)
        def envelope(values):
            low = int(np.argmin(values.min(axis=1)))
            high = int(np.argmax(values.max(axis=1)))
            return dict(min_kN=float(values[low].min()), case_min=ids[low],
                        max_kN=float(values[high].max()), case_max=ids[high])
        results.append(dict(bar_A=i+1, bar_B=j+1, turn_deg=path['turn_deg'],
                            longitudinal=envelope(longitudinal), normal=envelope(normal)))
    return dict(cases=len(ids), bars=results,
                scope='Resultante das forças de extremidade por varão nos eixos da bissetriz. '
                      'Limites por componente. A distribuição local de aderência, as pressões na '
                      'curva e a resistência do confinamento exigem verificação própria.')
