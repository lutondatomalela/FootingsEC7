"""Bounded 3D interference screen for the hypothetical hooked beam bars.

Not a cage design. Only nominal candidate axes in the two horizontal layers
and the proposed 90° paths are present. No pillar, slab, links, side bars or
construction tolerances. An adverse result rejects this hypothesis only.
"""
from math import isfinite, pi, cos
import numpy as np
from .cage_geometry import _polyline_distance


def hook_paths(h,port,pad_height_m,beam,side,*,segments=24,faces=('inferior','superior'),require_candidate_alignment=True):
    """Reconstruct the original single-layer hypothesis and its vertical mirror.

    Extend each axis to the nominal exterior beam section using the exact
    transverse coordinate. Chord error is bounded separately for each arc.
    Returns mm, in the pad-local origin defined by the beam nominal joint.
    """
    if not isinstance(segments,int) or not 8<=segments<=96:raise ValueError('Número de cordas inválido.')
    if not faces or len(set(faces))!=len(faces) or any(f not in ('inferior','superior') for f in faces):raise ValueError('Faces inválidas.')
    group=h.get('group');height=1000*float(pad_height_m);phi=float(h['phi_mm']);z0=float(h['z_start_mm'])
    origin=np.asarray(port['nominal_xy_m'],float);cut=np.asarray(port['cut_xy_m'],float)
    if not group or len(group['paths'])!=len(h['rows']) or group['count']!=len(h['rows']) or (require_candidate_alignment and not h.get('candidate_z_aligned')):
        raise ValueError('Camada hipotética sem correspondência geométrica integral com o candidato.')
    d=origin-cut; length=np.linalg.norm(d)
    if origin.shape!=(2,) or cut.shape!=(2,) or not np.isfinite(np.r_[origin,cut,height,phi,z0]).all() or min(height,phi,z0,length)<=0:raise ValueError('Referência da ligação inválida.')
    u=d/length;result=[]
    for i,(axis,g) in enumerate(zip(h['rows'],group['paths']),1):
        start,tangent,end=(np.asarray(q,float) for q in (axis['start_xy_m'],g['tangent_xy_m'],g['end_xy_m']))
        r=float(g['radius_mm']);tail=float(g['tail_mm']);straight=float(g['straight_mm'])
        if any(q.shape!=(2,) for q in (start,tangent,end)) or not np.isfinite(np.r_[start,tangent,end,r,tail,straight]).all() or min(r,tail,straight)<0 or r==0 or tail==0:
            raise ValueError('Dobra hipotética inválida.')
        # All paths must remain on the same longitudinal bar axis.
        if not np.allclose((tangent-start)*1000,straight*u,rtol=1e-8,atol=1e-5) or not np.allclose((end-tangent)*1000,r*u,rtol=1e-8,atol=1e-5):raise ValueError('Dobra não coincide com o eixo do varão.')
        offset=(start-origin)-((start-origin)@u)*u;entry=cut+offset
        if (start-entry)@u < -1e-9:raise ValueError('Início da dobra fora da secção de entrada.')
        zmax=z0+r+tail
        if zmax>height-phi/2+1e-6 or z0<phi/2-1e-6:raise ValueError('Dobra fora da altura nominal.')
        theta=np.linspace(0,pi/2,segments+1);xy=(tangent-origin)*1000+r*np.sin(theta)[:,None]*u;z=z0+r*(1-np.cos(theta))
        arc=np.column_stack([xy,z]);pts=[np.r_[(entry-origin)*1000,z0],np.r_[(start-origin)*1000,z0]]
        # Drop a coincident station, not a physical segment. Store exact
        # zero sag on straight portions and a guaranteed sag bound on arcs.
        points=[pts[0]];sag=[]
        def add(p,e):
            if np.linalg.norm(p-points[-1])>1e-8:points.append(p);sag.append(e)
        add(pts[1],0.);add(arc[0],0.);err=r*(1-cos(pi/(4*segments)))
        for p in arc[1:]:add(p,err)
        add(np.r_[(end-origin)*1000,zmax],0.)
        for face in faces:
            p=np.array(points,copy=True)
            if face=='superior':p[:,2]=height-p[:,2]
            result.append(dict(id=f'{beam}/{side}/{face}/{i}',beam=beam,side=side,face=face,phi_mm=phi,origin_xy_m=origin.tolist(),points_mm=p.tolist(),sag_mm=sag.copy()))
    return result


def audit_interference(ports,pad_height_m):
    bars=[];missing=[]
    for p in ports:
        try:bars.extend(hook_paths(p['hook_hypothesis'],p['entry'],pad_height_m,p['beam'],p['side']))
        except (ValueError,TypeError,KeyError,ArithmeticError) as exc:missing.append(dict(beam=p['beam'],side=p['side'],reason=str(exc)))
    ids=[b['id'] for b in bars]
    if len(set(ids))!=len(ids):raise ValueError('Varões hipotéticos duplicados.')
    # Use common local origin for numerical conditioning at large global XY.
    origin=np.asarray(bars[0]['origin_xy_m']) if bars else np.zeros(2); clashes=[];uncertain=[];min_clear=None;tests=0;cross=0
    for i,a in enumerate(bars):
        pa=np.asarray(a['points_mm'],float)+np.r_[(np.asarray(a['origin_xy_m'])-origin)*1000,0.];sa=np.asarray(a['sag_mm'])
        for b in bars[i+1:]:
            pb=np.asarray(b['points_mm'],float)+np.r_[(np.asarray(b['origin_xy_m'])-origin)*1000,0.];sb=np.asarray(b['sag_mm']);rad=(a['phi_mm']+b['phi_mm'])/2
            # Only geometric overlap; do not assume orthogonal crossings need
            # the same spacing as parallel bars, or that touching is acceptable.
            err=sa[:,None]+sb[None,:];sep=np.maximum(0.,np.maximum(pa.min(axis=0)-pb.max(axis=0),pb.min(axis=0)-pa.max(axis=0)))
            if np.linalg.norm(sep)>rad+float(err.max())+1e-6:continue
            v=_polyline_distance(pa,pb,matrix=True)-rad;lo,hi=float(np.min(v-err)),float(np.min(v+err));tests+=1
            different=(a['beam'],a['side'])!=(b['beam'],b['side']);cross+=int(different)
            min_clear=lo if min_clear is None else min(min_clear,lo)
            row=dict(bar_A=a['id'],bar_B=b['id'],between_ports=different,clearance_lower_mm=lo,clearance_upper_mm=hi)
            if hi < -1e-6:clashes.append(row)
            elif lo < 1e-6:uncertain.append(row)
    return dict(status='HIPÓTESE COM INTERFERÊNCIAS' if clashes else 'HIPÓTESE INCOMPLETA — POR VERIFICAR' if missing or uncertain else 'SEM SOBREPOSIÇÃO DETETADA NESTA HIPÓTESE — POR VERIFICAR',bars=len(bars),pairs_tested=tests,cross_port_pairs_tested=cross,clashes=clashes,uncertain=uncertain,missing=missing,minimum_near_clearance_lower_mm=min_clear,adopted=False,scope='Grelhas longitudinais hipotéticas das vigas, duas camadas espelhadas e troços até às secções exteriores. Apenas sobreposição geométrica com limite do erro das cordas. Não verifica estribos, varões laterais, pilares, grelha da sapata, folgas regulamentares, tolerâncias, sequência de montagem ou resistência. A colisão rejeita esta hipótese, não todas as alternativas.')
