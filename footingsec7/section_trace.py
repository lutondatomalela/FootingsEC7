"""Consistent 1D interface recovery from complementary ShellMITC4 partitions.
P1 traction preserves nodal virtual work and the full wrench. A subinterval
remains a mesh-dependent diagnostic, not a unique continuum stress field.
"""
import numpy as np
SCOPE='Traço P1 consistente do corte integral; preserva trabalho virtual nodal e torsor. Faixa local dependente da malha, sem qualificação resistente automática.'
OK='TRAÇO CONSISTENTE — POR VERIFICAR'


def _read(h,o,n):
    data=h['head_nodal_trace']; points=data['nodes']; edges=data['edges']
    ids=[p['node'] for p in points]; idx={v:i for i,v in enumerate(ids)}
    if len(ids)<2 or not edges or len(idx)!=len(ids):raise ValueError('Interface vazia ou nós duplicados.')
    xy=np.asarray([p['xy_m'] for p in points],float);t=np.array([-n[1],n[0]])
    if xy.shape!=(len(ids),2) or not np.isfinite(xy).all() or np.max(abs((xy-o)@n))>1e-7:raise ValueError('Interface não colinear.')
    s=(xy-o)@t; vv=[p['force_couple_global'] for p in points]
    if any(len(v)!=6 for v in vv):raise ValueError('Torsor nodal incompleto.')
    known=[i for i in range(6) if all(v[i] is not None for v in vv)]
    if any(v[i] is not None for v in vv for i in range(6) if i not in known) or not {2,3,4}<=set(known):raise ValueError('Componentes nodais inconsistentes.')
    val=np.array([[float(v[i]) if i in known else 0. for i in range(6)] for v in vv])
    if not np.isfinite(val).all():raise ValueError('Torsor não finito.')
    keys=set();links=[];deg=np.zeros(len(ids),int)
    for a,b in edges:
        k=tuple(sorted((a,b)))
        if a==b or k in keys or a not in idx or b not in idx:raise ValueError('Arestas de interface inválidas.')
        keys.add(k);i,j=idx[a],idx[b]
        if s[j]<s[i]:i,j=j,i
        L=s[j]-s[i]
        if L<=1e-9:raise ValueError('Aresta degenerada.')
        links.append((i,j,L));deg[[i,j]]+=1
    if np.any((deg<1)|(deg>2)):raise ValueError('Topologia de traço não linear.')
    intervals=sorted((s[i],s[j]) for i,j,L in links)
    if any(b>c+1e-8 for (a,b),(c,d) in zip(intervals,intervals[1:])):raise ValueError('Segmentos sobrepostos.')
    return ids,xy,s,val,known,links,keys


def recover_local_trace(negative,positive,origin,normal,width,side):
    """Use both sides at node level; integrate original physical local width.
    n points into selected half; -Fn tension, +Mt bottom tension.
    All six resultants refer to the station at shell midplane.
    """
    out=dict(status='NÃO AVALIÁVEL',scope=SCOPE)
    try:
        o=np.asarray(origin,float);n0=np.asarray(normal,float);width=float(width)
        if o.shape!=(2,) or n0.shape!=(2,) or not np.isfinite(np.r_[o,n0,width]).all() or np.linalg.norm(n0)<1e-9 or side not in (-1,1) or width<=0:raise ValueError('Referencial/faixa inválida.')
        n=n0/np.linalg.norm(n0)*side;t=np.array([-n[1],n[0]])
        a,b=(positive,negative) if side==1 else (negative,positive)
        ids,xy,s,v,known,links,keys=_read(a,o,n)
        ids2,xy2,s2,v2,known2,_,keys2=_read(b,o,n)
        if set(ids)!=set(ids2) or keys!=keys2 or known!=known2:raise ValueError('Interfaces não coincidem nó a nó.')
        index={v:i for i,v in enumerate(ids2)};order=[index[i] for i in ids]
        if not np.allclose(xy,xy2[order],atol=1e-8,rtol=0):raise ValueError('Coordenadas complementares distintas.')
        residual=v+v2[order];scale=np.maximum(1.,np.maximum(abs(v),abs(v2[order])))
        rr=float(np.max(abs(residual[:,known])/scale[:,known]))
        if rr>1e-6:raise ValueError(f'Ação–reação nodal não satisfeita: {rr:.6g}.')
        mass=np.zeros((len(ids),len(ids)))
        for i,j,L in links:mass[np.ix_([i,j],[i,j])]+=L/6*np.array([[2.,1.],[1.,2.]])
        q=np.linalg.solve(mass,v)
        if not np.isfinite(q).all() or not np.allclose(mass@q,v,rtol=1e-9,atol=1e-8):raise ValueError('Reconstrução nodal não satisfeita.')
        def wrench(lo,hi):
            value=np.zeros(6);length=0.;intervals=[]
            for i,j,L in links:
                left=max(lo,s[i]);right=min(hi,s[j])
                if right<=left:continue
                length+=right-left;intervals.append([float(left),float(right)])
                for z in (-1/np.sqrt(3),1/np.sqrt(3)):
                    p=(left+right)/2+z*(right-left)/2;u=(p-s[i])/L
                    f=(1-u)*q[i]+u*q[j];r=np.r_[p*t,0.]
                    value+=np.r_[f[:3],f[3:]+np.cross(r,f[:3])]*(right-left)/2
            return value,length,sorted(intervals)
        full,L,_=wrench(-np.inf,np.inf)
        direct=np.r_[v[:,:3].sum(0),(v[:,3:]+np.cross(np.c_[xy-o,np.zeros(len(ids))],v[:,:3])).sum(0)]
        if not np.allclose(full[known],direct[known],rtol=1e-8,atol=1e-7):raise ValueError('Traço não conserva torsor nodal.')
        local,local_len,intervals=wrench(-width/2,width/2)
        # Independent conservative nodal control volumes. Each edge is split
        # at its midpoint, each half belongs to its incident node. Spread that
        # node's actual force and couple over its dual length, transporting the
        # moment from the nodal location. This preserves the full discrete
        # wrench, but does NOT imply a unique continuum traction field. Local
        # differences from the P1 trace are recovery sensitivity diagnostics.
        dual_len=np.zeros(len(ids));duals=[];local_edges=[]
        for i,j,edge_length in links:
            mid=(s[i]+s[j])/2
            duals.extend(((i,s[i],mid),(j,mid,s[j])))
            dual_len[[i,j]]+=edge_length/2
            if min(width/2,s[j])-max(-width/2,s[i])>1e-9:local_edges.append(float(edge_length))
        nodal_wrench=np.c_[v[:,:3],v[:,3:]+np.cross(np.c_[xy-o,np.zeros(len(ids))],v[:,:3])]
        def dual_wrench(lo,hi):
            value=np.zeros(6);length=0.
            for i,left,right in duals:
                overlap=max(0.,min(right,hi)-max(left,lo))
                value+=overlap/dual_len[i]*nodal_wrench[i];length+=overlap
            return value,length
        dual_full,dual_full_length=dual_wrench(-np.inf,np.inf)
        dual_local,dual_local_length=dual_wrench(-width/2,width/2)
        if (not np.allclose(dual_full[known],direct[known],rtol=1e-8,atol=1e-7)
            or abs(dual_full_length-L)>1e-8 or abs(dual_local_length-local_len)>1e-8):
            raise ValueError('Volumes duais não conservam o torsor e a extensão física.')
        if local_len<=1e-8:raise ValueError('Faixa fora da interface.')
        def transformed(v):
            q=np.r_[v[:2]@n,v[:2]@t,v[2],v[3:5]@n,v[3:5]@t,v[5]]
            k=set(range(6)) if len(known)==6 else {2,3,4}
            return [float(x) if i in k else None for i,x in enumerate(q)]
        f=transformed(full);loc=transformed(local);dual_loc=transformed(dual_local);expected=a['head_fixed_6d']
        if len(expected)!=6 or any((x is None)!=(y is None) or (x is not None and not np.isclose(x,y,rtol=1e-8,atol=1e-6)) for x,y in zip(f,expected)):raise ValueError('Traço incompatível com torsor integral auditado.')
        out.update(status=OK,side=side,width_requested_m=width,width_intersected_m=float(local_len),width_complete=bool(abs(local_len-width)<=1e-7),interface_length_m=float(L),intervals_m=intervals,components=['Fn','Ft','Fz','Mn','Mt','Mz'],full_6d=f,local_6d=loc,dual_local_6d=dual_loc,dual_full_6d=transformed(dual_full),dual_difference_6d=[None if x is None else float(y-x) for x,y in zip(loc,dual_loc)],max_local_edge_m=max(local_edges) if local_edges else None,local_edge_count=len(local_edges),dual_scope='Volumes duais nodais com transporte do momento; comparação de sensibilidade, não limite certificado de erro.',nodal_action_reaction_residual=rr,interface_nodes=len(ids),interface_edges=len(links),max_nodal_reproduction=float(np.max(abs(mass@q-v))),traction_nodes=[dict(s_m=float(si),xy_m=xy[i].tolist(),traction_global=[float(x) if j in known else None for j,x in enumerate(q[i])]) for i,si in enumerate(s)],N_tension_kN=None if loc[0] is None else -loc[0],M_bottom_kNm=loc[4],V_kN=loc[2])
    except (ValueError,TypeError,KeyError,ArithmeticError,np.linalg.LinAlgError) as exc:out['reason']=str(exc)
    return out


def export_rows(result):
    for c in result.cases:
        for p in c.horizontal_audit.get('complementary_partitions',[]):
            if 'local_trace' not in p:continue
            v=p['local_trace'];yield dict(caso=c.case,tipo=c.kind,member=p['member'],physical_element=p['physical_element'],id=p['id'],**{k:x for k,x in v.items() if k!='traction_nodes'})
