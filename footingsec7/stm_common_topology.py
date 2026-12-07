"""Solve equilibrated STM forces on ONE explicit physical topology per ELU.
No free support reactions or invented boundary loads. Capacities bound the LP;
measured geometry, faces, anchorage, splitting and overlaps are rechecked with
actual concomitant axial forces for every case. A feasible equilibrium is not
proof of a compatible stress field, and does not qualify an entire foundation.
"""
from copy import deepcopy
from math import pi,isfinite
import numpy as np
from scipy.optimize import linprog
from .foundation import concrete_properties
from .joint_d_regions import straight_bond_screen
from .d_region_stm import verify_control_volume_stm
from .variant_coverage import compare_variant_ids


def _vec(x):
    p=np.asarray(x,float)
    if p.shape!=(3,) or not np.isfinite(p).all():raise ValueError('Coordenadas/ações 3D inválidas.')
    return p


def _steel_capacity(bars,p,q,u,materials):
    """Necessary force capacity for a straight parallel tie, equal steel stress.
    Bad geometry is independently rejected by the detailed verifier. No hook,
    coupler, confinement or bond reduction credited.
    """
    areas=[];stresses=[];fyd=concrete_properties(materials)['fyd']
    for bar in bars:
        phi=float(bar['phi_mm']);a,b=_vec(bar['start_xyz']),_vec(bar['end_xyz'])
        if not isfinite(phi) or not 0<phi<=40:raise ValueError('Diâmetro de varão inválido.')
        if (b-a)@u<0:a,b=b,a
        span=np.linalg.norm(b-a)
        if span<=1e-9 or (b-a)@u/span<1-1e-8:return 0.
        avail=min(float((p-a)@u),float((b-q)@u))*1000
        fbd,_,_=straight_bond_screen(phi,materials)
        stress=min(fyd,4*fbd*max(0.,avail)/phi) if avail>=max(10*phi,100.)-1e-8 else 0.
        areas.append(pi*phi**2/4);stresses.append(stress)
    return sum(areas)*min(stresses)/1000 if areas else 0.


def _capacity(member,xyz,geometry,materials):
    i,j=member['i'],member['j'];p,q=xyz[i],xyz[j];u=(q-p)/np.linalg.norm(q-p);key=frozenset((i,j))
    group='strut_sections' if member['kind']=='strut' else 'tie_bars'
    values=[v for v in geometry[group] if frozenset((v['i'],v['j']))==key]
    if len(values)!=1:raise ValueError(f'{i}–{j}: geometria física única necessária.')
    d=values[0]
    if member['kind']=='tie':return _steel_capacity(d['bars'],p,q,u,materials)
    cp=concrete_properties(materials);area=float(d['width_m'])*float(d['height_m'])*1e6
    if not isfinite(area) or area<=0 or min(float(d['width_m']),float(d['height_m']))<=0:raise ValueError('Secção de biela inválida.')
    capacity=.6*(1-materials.fck/250)*cp['fcd']*area/1000
    if capacity<=0 or not isfinite(capacity):raise ValueError('Resistência de biela inválida.')
    # Also bound the axial force using the declared actual transverse steel.
    for z in geometry.get('spreading_zones') or []:
        if frozenset((z['i'],z['j']))!=key:continue
        a,b,H=(float(z[x]) for x in ('a_mm','b_mm','H_mm'))
        if not all(isfinite(x) and x>0 for x in (a,b,H)) or a>b or (b>H/2 and a>H/2):raise ValueError('Geometria de dispersão inválida.')
        coeff=.25*((b-a)/b if b<=H/2 else 1-.7*a/(H/2))
        if coeff<=1e-12:continue
        center=_vec(z['center_xyz']);direction=_vec(z['direction_xyz']);norm=np.linalg.norm(direction)
        if norm<=1e-10:raise ValueError('Direção de dispersão inválida.')
        direction/=norm
        trans=_steel_capacity(z['bars'],center-b/2000*direction,center+b/2000*direction,direction,materials)
        capacity=min(capacity,trans/coeff)
    return capacity


def solve_common_topology(nodes,members,geometry,materials,cases,*,expected_case_ids):
    """Common geometry: members {i,j,kind}, kind strut/tie. Cases carry exact
    case id, interior and boundary loads, reference wrenches and physical faces.
    Each case is independently solved, never envelopes of unrelated components.
    """
    xyz={k:_vec(v) for k,v in nodes.items()};names=list(xyz);ix={k:i for i,k in enumerate(names)}
    if not names or not members or not cases or not expected_case_ids:raise ValueError('Topologia/combinações STM vazias.')
    expected=[(str(k),'ELU') for k in expected_case_ids];actual=[(str(c['case']),'ELU') for c in cases]
    identity=compare_variant_ids(expected,actual)
    if not identity['variant_identity_ok']:return dict(status='BLOQUEADO — COMBINAÇÕES STM INCOMPLETAS',coverage=identity,cases=[])
    A=np.zeros((3*len(names),len(members)));cost=[];bounds=[];caps=[];seen=set()
    for k,m in enumerate(members):
        i,j=m['i'],m['j'];key=frozenset((i,j));kind=m['kind']
        if i not in ix or j not in ix or len(key)!=2 or key in seen or kind not in ('strut','tie'):raise ValueError('Topologia STM inválida/repetida.')
        seen.add(key);v=xyz[j]-xyz[i];L=float(np.linalg.norm(v))
        if L<=1e-9:raise ValueError('Comprimento STM nulo.')
        u=v/L;A[3*ix[i]:3*ix[i]+3,k]=u;A[3*ix[j]:3*ix[j]+3,k]=-u
        cap=_capacity(m,xyz,geometry,materials);caps.append(dict(i=i,j=j,kind=kind,capacity_kN=cap))
        bounds.append((-cap,0.) if kind=='strut' else (0.,cap));cost.append(-L if kind=='strut' else L)
    # Avoid unused or twice credited geometry across the physical topology.
    declared=[frozenset((m['i'],m['j'])) for group in ('strut_sections','tie_bars') for m in geometry[group]]
    if len(set(declared))!=len(declared) or set(declared)!=seen:raise ValueError('Geometria e topologia não coincidentes.')
    out=[]
    for c in cases:
        i,b=c['interior_loads'],c['boundary_loads']
        if (set(i)|set(b))-set(xyz):raise ValueError('Ações em nós desconhecidos.')
        loads=np.concatenate([_vec(i.get(k,(0,0,0)))+_vec(b.get(k,(0,0,0))) for k in names])
        solution=linprog(cost,A_eq=A,b_eq=-loads,bounds=bounds,method='highs',options={'primal_feasibility_tolerance':1e-8,'dual_feasibility_tolerance':1e-8})
        if not solution.success or solution.x is None:
            out.append(dict(case=c['case'],status='NÃO OK — TOPOLOGIA PROPOSTA SEM EQUILÍBRIO RESISTENTE',reason=str(solution.message)));continue
        if np.max(abs(A@solution.x+loads))>max(1e-7,1e-8*np.max(abs(loads))):
            out.append(dict(case=c['case'],status='NÃO OK — RESÍDUO DE EQUILÍBRIO'));continue
        forces=[dict(i=m['i'],j=m['j'],N_kN=0. if abs(float(f))<1e-8 else float(f)) for m,f in zip(members,solution.x)]
        g=deepcopy(geometry);g['external_faces']=c['external_faces']
        review=verify_control_volume_stm(c['detail'],nodes,forces,i,b,materials,physical_geometry=g)
        out.append(dict(case=c['case'],status=review['status'],forces=forces,review=review))
    return dict(status='NÃO OK — TOPOLOGIA OU PORMENOR DESFAVORÁVEL' if any(r['status'].startswith('NÃO OK') for r in out) else 'COMPARAÇÕES CONDICIONAIS — REGIÃO D POR VALIDAR',coverage=identity,capacity_bounds=caps,cases=out,limitations='Topologia/volumes e cargas de fronteira explicitamente fornecidos. Equilíbrio plástico e limites necessários, não solução única de rigidez ou demonstração integral do campo de tensões. Validação da distribuição real, pormenorização executiva e convergência continua obrigatória.')
