"""Physical convergence audit for the continuous T3 network.
Compare the same actions/geometry/contact parameters; separate sampled
contact forces from independently reconstructed Winkler pressure.
"""
from collections import defaultdict
from math import isfinite
import numpy as np
from .foundation_network import NetworkError
from .network_interfaces import boundary


def _clip_positive(v):
    out=[]
    for a,b in zip(v,np.roll(v,-1,axis=0)):
        if a[2]>=0:out.append(a)
        if (a[2]<0<b[2]) or (b[2]<0<a[2]):out.append(a+(b-a)*(-a[2]/(b[2]-a[2])))
    return np.asarray(out)


def pressure_triangle(v,ks):
    """Integrate max(0, -uz)*ks exactly over a triangle with linear uz.
    v = x,y,-uz. Returns area, vertical force, first moments, max pressure.
    """
    v=np.asarray(v,float)
    if v.shape!=(3,3) or not np.all(np.isfinite(v)) or not isfinite(ks) or ks<=0:raise NetworkError('Convergência T3: triângulo de pressão inválido.')
    if np.max(v[:,2])<=0:return np.zeros(5)
    q=_clip_positive(v)
    if len(q)<3:return np.zeros(5)
    res=np.zeros(5)
    for j in range(1,len(q)-1):
        t=q[[0,j,j+1]];area=abs(np.linalg.det(np.column_stack((t[1,:2]-t[0,:2],t[2,:2]-t[0,:2]))))/2;p=ks*np.maximum(t[:,2],0.)
        res[:2]+=[area,area*p.mean()];res[2:4]+=area/12*(t[:,:2].sum(axis=0)*p.sum()+t[:,:2].T@p);res[4]=max(res[4],p.max())
    return res


def reconstruct_pressure(field,pads):
    from shapely.geometry import Polygon
    from shapely.ops import unary_union
    from shapely.strtree import STRtree
    try:
        from shapely import constrained_delaunay_triangles
    except ImportError as exc:
        raise NetworkError("Rede T3 experimental: requer Shapely >= 2.1 e GEOS >= 3.10.") from exc
    nodes=field['nodes'];elements=field['elements'];ids={r['node']:i for i,r in enumerate(nodes)}
    tags=[e.get('element') for e in elements]
    if not nodes or not elements or not pads or len(ids)!=len(nodes) or (any(t is not None for t in tags) and (None in tags or len(set(tags))!=len(tags))) or len({p.name for p in pads})!=len(pads):raise NetworkError('Convergência T3: cadastro vazio ou identificadores duplicados.')
    xy=np.asarray([r['xy'] for r in nodes]);w=-np.asarray([r['displacements'][2] for r in nodes]);ps=[Polygon(boundary(p)) for p in pads];tree=STRtree(ps);out=np.zeros((len(pads),5));areas=np.zeros(len(pads));hmax=np.zeros(len(pads));counts=np.zeros(len(pads),int)
    if xy.shape!=(len(nodes),2) or w.shape!=(len(nodes),) or not np.isfinite(np.r_[xy.ravel(),w]).all():raise NetworkError('Convergência T3: campo de deslocamentos inválido.')
    pieces=[[] for p in pads];seen_faces=set()
    for e in elements:
        tags=e['nodes']
        if len(tags)!=3 or len(set(tags))!=3 or any(k not in ids for k in tags) or tuple(sorted(tags)) in seen_faces:raise NetworkError('Convergência T3: conectividade inválida ou repetida.')
        seen_faces.add(tuple(sorted(tags)))
        ix=[ids[i] for i in tags];v=xy[ix];z=w[ix];poly=Polygon(v);J=np.column_stack((v[1]-v[0],v[2]-v[0]))
        if not poly.is_valid or np.linalg.det(J)<=1e-12:raise NetworkError('Convergência T3: triângulo degenerado ou não orientado.')
        inv=np.linalg.inv(J);h=np.max(np.linalg.norm(v-np.roll(v,1,axis=0),axis=1))
        for k in tree.query(poly,predicate='intersects'):
            clip=poly.intersection(ps[k]);area=clip.area
            if area<=1e-12:continue
            areas[k]+=area;hmax[k]=max(hmax[k],h);counts[k]+=1;pieces[k].append(clip)
            ts=[clip] if clip.geom_type=='Polygon' and len(clip.exterior.coords)==4 and not clip.interiors else list(constrained_delaunay_triangles(clip).geoms)
            if abs(sum(t.area for t in ts)-area)>1e-9:raise NetworkError('Convergência T3: cobertura de pressão incompatível.')
            for t in ts:
                x=np.asarray(t.exterior.coords[:-1]);uv=(inv@(x-v[0]).T).T;N=np.column_stack([1-uv.sum(axis=1),uv]);d=pressure_triangle(np.column_stack([x,N@z]),pads[k].ks_kN_m3);out[k,:4]+=d[:4];out[k,4]=max(out[k,4],d[4])
    result={}
    for k,p in enumerate(pads):
        a,f,x,y,q=out[k]
        tol=1e-7*max(1.,ps[k].area);merged=unary_union(pieces[k])
        if abs(areas[k]-ps[k].area)>tol or merged.symmetric_difference(ps[k]).area>tol or abs(areas[k]-merged.area)>tol:raise NetworkError('Convergência T3: área de apoio incompleta ou sobreposta.')
        result[p.name]=dict(contact_area_m2=a,contact_fraction=a/areas[k],Rz_kN=f,Mx_kNm=y-p.y*f,My_kNm=-(x-p.x*f),q_peak_kPa=q,mesh_max_edge_m=hmax[k],contact_triangles=int(counts[k]))
    return result


def summarize_case(result,case,pads):
    """Raw network result as a dict from an explicitly selected study."""
    rows=[r for r in result['cases'] if r['case']==case]
    if len(rows)!=1 or rows[0]['status']!='VERIFICAR':raise NetworkError('Convergência T3: caso não resolvido ou ambíguo.')
    c=rows[0];audit=c['nodal_equilibrium'];field=audit.get('continuous_field')
    if not field or any('element' not in e for e in field.get('elements',[])):raise NetworkError('Convergência T3: campo discreto ou identificação de elementos em falta.')
    rec=reconstruct_pressure(field,pads);metrics={};properties={};src=defaultdict(lambda:np.zeros(6))
    contact=c['contact_points'];names={p.name for p in pads}
    if not contact or any(r['pad'] not in names for r in contact) or len(contact)!=len({r['point'] for r in contact}) or len(contact)!=result['mesh_audit'].get('contact_points'):
        raise NetworkError('Convergência T3: cadastro de quadratura incompleto ou duplicado.')
    if not c['applied_loads']:raise NetworkError('Convergência T3: ações físicas em falta.')
    for r in c['applied_loads']:
        if r['pad'] not in names or type(r['source_index']) is not int or r['source_index']<0:raise NetworkError('Convergência T3: fonte sem identificação válida.')
        f=np.array([r['Hx_kN'],r['Hy_kN'],-r['N_kN']]);m=np.array([-r['Mx_kNm'],r['My_kNm'],r['Mz_kNm']]);src[(r['pad'],r['source_index'],r['source'],r['shape'])]+=np.r_[f,m+np.cross([r['x_m'],r['y_m'],0.],f)]
    if not np.isfinite(np.asarray(list(src.values()))).all() or len({k[1] for k in src})!=len(src) or len(src)!=audit['load_audit'].get('verified_source_count',len(src)):raise NetworkError('Convergência T3: cobertura/identidade das fontes incompatível.')
    for p in pads:
        rr=[r for r in c['contact_points'] if r['pad']==p.name]
        if not rr:raise NetworkError('Convergência T3: contacto da sapata ausente.')
        interfaces={(r['mu'],r['kt_kN_m3']) for r in rr}
        if len(interfaces)!=1:raise NetworkError('Convergência T3: parâmetros de contacto incoerentes.')
        properties[p.name]=[p.h,p.Ecm_MPa,p.nu,p.gamma_kN_m3,p.ks_kN_m3,*next(iter(interfaces))]
        xyz=np.array([[r['x_m']-p.x,r['y_m']-p.y,0.] for r in rr]);force=np.array([[r['soil_Rx_kN'],r['soil_Ry_kN'],r['soil_R_kN']] for r in rr]);w=np.array([r['area_m2'] for r in rr]);q=np.array([r['q_effective_kPa'] for r in rr]);disp=np.array([r['displacement_Z_mm'] for r in rr]);area=float(sum(w))
        from shapely.geometry import Polygon
        expected_area=Polygon(boundary(p)).area
        if not np.isfinite(np.r_[xyz.ravel(),force.ravel(),w,q,disp]).all() or np.min(w)<=0 or np.min(force[:,2]) < -1e-7 or abs(area-expected_area)>1e-7*max(1.,expected_area) or not np.allclose(q*w,force[:,2],rtol=1e-8,atol=1e-7):raise NetworkError('Convergência T3: pesos, pressões ou reações de contacto incompatíveis.')
        T=np.r_[force.sum(axis=0),np.cross(xyz,force).sum(axis=0)];d=rec[p.name];d.update(sample_q_max_kPa=max(r['q_effective_kPa'] for r in rr),sample_contact_fraction=w[force[:,2]>1e-7].sum()/w.sum(),ground_wrench=T.tolist(),sample_settlement_max_mm=max(-r['displacement_Z_mm'] for r in rr),reconstruction_Rz_error_kN=float(d['Rz_kN']-T[2]));metrics[p.name]=d
    return dict(case=case,kind=c['kind'],mesh=result['mesh_audit'],metrics=metrics,properties=properties,steps=audit['steps'],contact_dofs=audit.get('contact_dofs'),penalty_factor=audit['penalty_factor'],applied_wrench=audit['applied_wrench'],sources=[dict(key=list(k),wrench=v.tolist()) for k,v in sorted(src.items())],beam_weight_kN=audit['load_audit']['beam_weight_kN'],design_eligible=False)


def assess_series(series,tolerance=.05):
    """Two physically refined transitions, 5% relative with documented absolute
    floors. Does not assess resistant sections or authorize a global mesh."""
    if len(series)<3 or not isfinite(tolerance) or not 0<tolerance<1:raise NetworkError('Convergência T3: série insuficiente.')
    ref=series[0];seen=set();trans=[]
    for r in series:
        if any(r[k]!=ref[k] for k in ('case','kind','steps','penalty_factor','properties')) or r.get('contact_dofs')!=ref.get('contact_dofs') or r['mesh']['geometry_sha256']!=ref['mesh']['geometry_sha256'] or set(r['metrics'])!=set(ref['metrics']) or r['mesh']['mesh_sha256'] in seen:raise NetworkError('Convergência T3: proveniência incompatível.')
        if abs(r['beam_weight_kN']-ref['beam_weight_kN'])>1e-6 or not np.allclose(r['applied_wrench'],ref['applied_wrench'],atol=1e-5,rtol=1e-8) or [a['key'] for a in r['sources']]!=[a['key'] for a in ref['sources']] or not np.allclose([a['wrench'] for a in r['sources']],[a['wrench'] for a in ref['sources']],atol=1e-5,rtol=1e-7):raise NetworkError('Convergência T3: ações físicas alteradas.')
        seen.add(r['mesh']['mesh_sha256'])
    for a,b in zip(series,series[1:]):
        if not b['mesh']['max_edge_m']<a['mesh']['max_edge_m'] or not b['mesh']['elements']>a['mesh']['elements']:raise NetworkError('Convergência T3: malha global não refinada.')
        comparisons=[];not_refined=[]
        def add(p,k,x,y,floor):
            if not all(isfinite(v) for v in (x,y)):raise NetworkError('Convergência T3: métrica não finita.')
            diff=abs(y-x);allowed=max(floor,tolerance*max(abs(x),abs(y)));comparisons.append(dict(pad=p,metric=k,before=x,after=y,error=diff,limit=allowed,passed=bool(diff<=allowed)))
        for p,m in a['metrics'].items():
            n=b['metrics'][p]
            if not n['mesh_max_edge_m']<m['mesh_max_edge_m'] or not n['contact_triangles']>m['contact_triangles']:not_refined.append(p)
            for k,floor in [('q_peak_kPa',.1),('sample_q_max_kPa',.1),('sample_settlement_max_mm',.01),('contact_fraction',.001),('sample_contact_fraction',.001),('Rz_kN',.1),('Mx_kNm',.1),('My_kNm',.1)]:add(p,k,m[k],n[k],floor)
            for k,x,y in zip(('Fx','Fy','Fz','Mx','My','Mz'),m['ground_wrench'],n['ground_wrench']):add(p,'ground_'+k,x,y,.1)
        trans.append(dict(comparisons=comparisons,count=len(comparisons),passed_count=int(sum(c['passed'] for c in comparisons)),not_refined_pads=not_refined,passed=not not_refined and all(c['passed'] for c in comparisons)))
    return dict(transitions=trans,two_stable_transitions=all(r['passed'] for r in trans[-2:]),tolerance=tolerance,mesh_recommended=False,design_eligible=False)
