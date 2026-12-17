"""Straight longitudinal anchorage and joint clearance audit on T3 candidates.

Uses the actual recovered section, same bar centroids and all concomitant
sample states. No reduction of stress through a D region, no credit for a
bend, lap or mechanical anchorage. The concrete is the individual receiving
plate plus its own beam strip; no adjacent beam or other pad is credited.
Not an anchorage design or proof of EC2 8.4 / 6.5 compliance.
"""
from collections import defaultdict
from itertools import combinations
from math import isfinite, pi
import numpy as np
from shapely.geometry import Polygon
from shapely.ops import unary_union
from .network_beam_anchorage import connected_ray_length
from .joint_d_regions import straight_bond_screen
from .network_concrete_weight import plan_weight
from .network_continuous_mesh import physical_domains
from .cage_geometry import _segment_distance
from .foundation_network import NetworkError

SCOPE=('Triagem de amarração reta desde a secção conforme, EC2 8.4.2–8.4.4; '
       'η1=0,7, α1…5=1; máximo por varão das tensões absolutas N–My–Mz acrescidas da '
       'reserva para V/T. Não verifica plano de início regulamentar, compressão, '
       'escoras/nós, fendilhação, montagem, estribos, pilar, grelha da sapata ou dobras. '
       'Planos médios coincidentes assumidos; não adotar armaduras.')
HEADERS=['Fundação física','Viga','Varões previstos','Varões com comprimento suficiente','Comprimento necessário máximo (mm)','Comprimento disponível mínimo (mm)','Estado','Motivo / âmbito']
BAR_HEADERS=['Fundação física','Viga','Varão','y (mm)','z (mm)','Tensão de ensaio (MPa)','Caso condicionante','fbd (MPa)','Comprimento necessário (mm)','Disponível desde a secção (mm)','Comparação geométrica']
GAP_HEADERS=['Fundação física','Viga A','Varão A','Viga B','Varão B','Distância livre (mm)','Limite de triagem (mm)','Estado']


def screen_terminal(base,center,axis,height,cover,phi,bars,states,mat):
    p,u=np.asarray(center,float),np.asarray(axis,float);a=np.asarray(bars,float)
    if p.shape!=(2,) or u.shape!=(2,) or not np.isfinite(np.r_[p,u]).all() or abs(np.linalg.norm(u)-1)>1e-8:raise ValueError('Secção/eixo inválidos.')
    if a.ndim!=2 or a.shape[1]!=3 or len(a)==0 or not np.isfinite(a).all() or len(set(map(tuple,a[:,:2])))!=len(a):raise ValueError('Cadastro de varões inválido.')
    if not all(isfinite(x) and x>0 for x in (height,cover,phi)) or not np.allclose(a[:,2],pi*phi**2/4,atol=1e-6,rtol=1e-8):raise ValueError('Diâmetro/área/recobrimento incompatíveis.')
    if not base.is_valid or base.is_empty or not states or len({k for k,_ in states})!=len(states):raise ValueError('Domínio ou estados de amarração inválidos.')
    stresses=np.asarray([v for _,v in states],float)
    if stresses.shape!=(len(states),len(a)) or not np.isfinite(stresses).all() or np.any(stresses<0):raise ValueError('Tensões individuais incompletas ou inválidas.')
    from .foundation import concrete_properties
    fyd=concrete_properties(mat)['fyd']
    if np.any(stresses>fyd+1e-8):raise ValueError('Tensão de ensaio excede fyd.')
    margin=cover+phi/2000.;safe=base.buffer(-margin,quad_segs=64);v=np.array([-u[1],u[0]]);rows=[];paths=[]
    for i,(y,z,area) in enumerate(a):
        k=int(np.argmax(stresses[:,i]));sig=float(stresses[k,i]);fbd,_,lb=straight_bond_screen(phi,mat,sigma_sd_MPa=max(sig,1e-9))
        q=p+v*y/1000.;z_ok=abs(z)/1000+margin<=height/2+1e-8
        length=1000*connected_ray_length(safe,q,-u) if z_ok else 0.
        ok=bool(z_ok and length+1e-6>=lb)
        rows.append(dict(bar=i+1,y_mm=y,z_mm=z,stress_MPa=sig,governing_case=states[k][0],fbd_MPa=fbd,required_mm=lb,available_mm=length,passed=ok))
        # Only draw the required physical straight route if it actually fits.
        # An impossible bar is retained in the denominator, never silently skipped.
        if ok:paths.append((i+1,phi,np.r_[q*1000,z],np.r_[q*1000-u*lb,z]))
    return rows,paths


def archive_terminal_bond_geometry(result,pads,beams):
    """Called in the solver, AFTER physical plate merging. Never re-use the
    registry input polygons at the downstream catalogue stage."""
    from hashlib import sha256
    from shapely.affinity import affine_transform
    from shapely.geometry import box
    domain,plates,soil,_=physical_domains(pads,beams)
    expected=result.mesh_audit.get('geometry_sha256')
    signature=sha256(domain.wkb+soil.wkb).hexdigest()
    if expected is not None and expected!=signature:raise NetworkError('Amarração T3: geometria física não coincide com o solver.')
    base_by={p.name:(p,poly) for p,poly in zip(pads,plates)}
    weights,_=plan_weight(pads,beams);strips={}
    for i,b in enumerate(beams):
        r=weights[i];dx,dy=r['direction'];strips[b.name]=affine_transform(box(0,-b.b/2,r['length'],b.b/2),[dx,-dy,dy,dx,*r['origin']])
    manifest=result.mesh_audit.get('continuous_terminal_manifest',[]);requested=set(result.mesh_audit.get('conforming_requested_members',[]));archive=[]
    for s in manifest:
        m,b=s['member'],s['beam']
        if m not in requested or s.get('center_m') is None or s.get('axis') is None:continue
        p,poly=base_by[m]
        if abs(p.h-s['height_m'])>1e-8:raise NetworkError('Amarração T3: cotas/alturas incompatíveis.')
        concrete=unary_union([poly,strips[b]])
        archive.append(dict(member=m,beam=b,center_m=s['center_m'],axis=s['axis'],width_m=s['width_m'],height_m=s['height_m'],wkb_hex=concrete.wkb_hex))
    result.mesh_audit['continuous_bond_geometry']=dict(geometry_sha256=signature,terminals=archive)


def attach_terminal_bond(result,mat,cover):
    source=result.mesh_audit.get('continuous_interaction_trials');result.mesh_audit.pop('continuous_bond_trials',None)
    if not source:return
    from shapely import from_wkb
    from shapely.errors import GEOSException
    manifest=result.mesh_audit.get('continuous_terminal_manifest',[]);requested=set(result.mesh_audit.get('conforming_requested_members',[]));by={r['beam']:r for r in source['rows']}
    geometry=result.mesh_audit.get('continuous_bond_geometry',{});geometry_rows=geometry.get('terminals',[])
    matching=geometry.get('geometry_sha256')==result.mesh_audit.get('geometry_sha256',geometry.get('geometry_sha256'))
    geo=defaultdict(list)
    if matching:
        for g in geometry_rows:geo[g['member'],g['beam']].append(g)
    rows=[];paths=defaultdict(list);gaps=[]
    for s in manifest:
        m,b=s['member'],s['beam']
        if m not in requested:continue
        row=dict(member=m,beam=b,expected_bars=None,bars=[],status='BLOQUEADO',reason='Candidato resistente ou terminal indisponível.',design_eligible=False);rows.append(row)
        rr=by.get(b);candidate=rr.get('candidate') if rr else None
        if not candidate:continue
        row['expected_bars']=len(candidate['centroids'])
        try:
            cs=[x for x in rr['cases'] if x['member']==m]
            if len(cs)!=rr['selected_variants'] or any(x['comparison']!='SATISFEITA — POR VERIFICAR' for x in cs):raise ValueError('Cobertura da amostra incompleta.')
            states=[(x['case'],x['bond_trial_stress_MPa']) for x in cs]
            gg=geo[m,b]
            if len(gg)!=1 or any(gg[0].get(k)!=s.get(k) for k in ('center_m','axis','width_m','height_m')):raise ValueError('Geometria física do terminal ausente, repetida ou incoerente.')
            domain=from_wkb(bytes.fromhex(gg[0]['wkb_hex']))
            br,pp=screen_terminal(domain,s['center_m'],s['axis'],s['height_m'],cover,candidate['diameter_mm'],candidate['centroids'],states,mat)
            row.update(bars=br,status='COMPARAÇÃO GEOMÉTRICA SATISFEITA — POR VERIFICAR' if all(x['passed'] for x in br) else 'COMPRIMENTO RETO NÃO DEMONSTRADO',reason=SCOPE)
            paths[m].extend((b,*q) for q in pp)
        except (ValueError,TypeError,KeyError,ArithmeticError,NetworkError,GEOSException) as exc:row['reason']=str(exc)
    # Compare only the explicitly modelled longitudinal routes at each joint.
    # All other bars/cages remain unverified. A clearance deficit is not a
    # proof that a different layout cannot be built.
    for m,pp in paths.items():
        for (b,i,d,p,q),(b2,j,d2,p2,q2) in combinations(pp,2):
            if b==b2:continue
            free=_segment_distance(p,q,p2,q2)-(d+d2)/2
            limit=max(20.,d,d2,mat.max_aggregate_mm+5)
            if free<limit-1e-6:gaps.append(dict(member=m,beam_a=b,bar_a=i,beam_b=b2,bar_b=j,free_mm=free,limit_mm=limit,collision=bool(free< -1e-6)))
    result.mesh_audit['continuous_bond_trials']=dict(rows=rows,clearance_deficits=gaps,scope=SCOPE,design_eligible=False,expected_terminals=len(rows),with_complete_straight_geometry=sum(bool(r['bars']) and len(r['bars'])==r['expected_bars'] and all(x['passed'] for x in r['bars']) for r in rows))


def summary_rows(result):
    for r in result.mesh_audit.get('continuous_bond_trials',{}).get('rows',[]):
        b=r['bars'];yield [r['member'],r['beam'],r['expected_bars'],sum(x['passed'] for x in b),max((x['required_mm'] for x in b),default=None),min((x['available_mm'] for x in b),default=None),r['status'],r['reason']]


def bar_rows(result):
    for r in result.mesh_audit.get('continuous_bond_trials',{}).get('rows',[]):
        for b in r['bars']:yield [r['member'],r['beam'],b['bar'],b['y_mm'],b['z_mm'],b['stress_MPa'],b['governing_case'],b['fbd_MPa'],b['required_mm'],b['available_mm'],'SATISFEITA — POR VERIFICAR' if b['passed'] else 'NÃO DEMONSTRADA']


def gap_rows(result):
    for r in result.mesh_audit.get('continuous_bond_trials',{}).get('clearance_deficits',[]):yield [r['member'],r['beam_a'],r['bar_a'],r['beam_b'],r['bar_b'],r['free_mm'],r['limit_mm'],'COLISÃO' if r['collision'] else 'DISTÂNCIA LIVRE INSUFICIENTE']
