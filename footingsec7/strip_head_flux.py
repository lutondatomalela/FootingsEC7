"""Discrete head transfer for an exactly meshed strip.

Use the actual consistent nodal loads, classified by physical source. Soil
springs and area loads are apportioned by Q4 tributaries (weak equilibrium).
No unique division of a corner nodal force between adjacent interfaces: report
componentwise interval bounds, not a fictitious continuum traction field.
"""
from collections import Counter
import numpy as np
from shapely.geometry import Point, LineString
from shapely.ops import unary_union

EPS=1e-7
SCOPE='Torsor nodal de interface na cabeça da faixa; intervalos marginais sob repartição do mesmo vetor nodal por fração 0..1. Não limitam forças físicas opostas não identificáveis, não são esforços concomitantes dos extremos nem resistência EC2.'


def head_flux(target, o, n, coords, ids, choose, frac, internal, soil, bf, applied, sources, rows, tags, known_idx, shell_tags=None):
    out=dict(status='NÃO AVALIÁVEL',scope=SCOPE)
    try:
        if sources is None or rows is None:raise ValueError('Sem proveniência das cargas físicas nodais.')
        n=np.asarray(n);t=np.array([-n[1],n[0]])
        # Identify the actual internal mesh interface before classifying sources.
        # A load on the physical free edge is not a load on the cut. In
        # particular, a wall or column at a free edge must not be rejected
        # solely because it lies on the boundary of the selected polygon.
        def edges(cells):return Counter(tuple(sorted((int(a),int(b)))) for cell in cells for a,b in zip(cell,np.roll(cell,-1)))
        all_edges=edges(ids);sel_edges=edges(ids[choose])
        if any(v>2 for v in all_edges.values()):raise ValueError('Topologia de arestas não conforme.')
        cut=[e for e,count in sel_edges.items() if count==1 and all_edges[e]==2]
        if not cut:raise ValueError('Sem interface física interior.')
        interface=unary_union([LineString(coords[list(e)]) for e in cut])
        # Point loads or line loads along the interface are ambiguous. A line
        # crossing transversely can be attributed by actual element quadrature.
        inside={}; crossing=set(); selected_shells=set(shell_tags[j] for j in choose) if shell_tags is not None else set()
        for i,s in sources.items():
            if s.shape=='area':inside[i]=None;continue
            if s.shape=='point':g=Point(s.x1,s.y1)
            elif s.shape=='line':g=LineString([(s.x1,s.y1),(s.x2,s.y2)])
            else:raise ValueError('Forma física não recuperada.')
            if g.distance(interface)<=EPS:
                if s.shape!='line' or shell_tags is None or g.intersection(interface).length>EPS:
                    raise ValueError('Ação física sobre/atravessa fronteira: '+s.source)
                crossing.add(i)
            inside[i]=target.covers(g)
        idx={tag:i for i,tag in enumerate(tags)}; valid_shells=set(shell_tags or []); split_wrenches={i:np.zeros(6) for i in crossing}
        nodal=np.zeros_like(internal);allocated=np.zeros_like(internal)
        for r in rows:
            if r['node'] not in idx:continue
            i=idx[r['node']];flag=inside[r['source_index']]
            v=np.array([r['Hx_kN'],r['Hy_kN'],-r['N_kN'],-r['Mx_kNm'],r['My_kNm'],r['Mz_kNm']],dtype=float)
            nodal[i]+=v
            if r['source_index'] in crossing:
                shell=r.get('shell_tag')
                if shell not in valid_shells:raise ValueError('Carga linear sem proveniência de elemento válida.')
                if shell in selected_shells:
                    allocated[i]+=v
                    split_wrenches[r['source_index']]+=np.r_[v[:3],v[3:]+np.cross(np.r_[coords[i]-o,0.],v[:3])]
            else:allocated[i]+=v*(frac[i] if flag is None else float(flag))
        # Independently integrate physical clipped lengths and their first
        # moments. A source attribution based on a wrong element tag must fail.
        for i in crossing:
            s=sources[i];g=LineString([(s.x1,s.y1),(s.x2,s.y2)]);part=g.intersection(target)
            if part.length>1e-12:
                f=part.length/g.length;xy=np.array([part.centroid.x,part.centroid.y]);v=f*np.array([s.Hx_kN,s.Hy_kN,-s.N_kN,-s.Mx_kNm,s.My_kNm,s.Mz_kNm])
                expected=np.r_[v[:3],v[3:]+np.cross(np.r_[xy-o,0.],v[:3])]
            else:expected=np.zeros(6)
            if not np.allclose(split_wrenches[i],expected,rtol=1e-7,atol=1e-5):
                raise ValueError('Integração da ação linear recortada incompatível: '+s.source)
        if not np.allclose(nodal,applied,rtol=1e-8,atol=1e-7):raise ValueError('Proveniência nodal não reproduz as cargas aplicadas.')
        whole=frac>=1-1e-8;partial=(frac>1e-10)&~whole
        if np.any(np.linalg.norm(allocated[frac<=1e-10],axis=1)>1e-7) or np.any(np.linalg.norm((allocated-nodal)[whole],axis=1)>1e-7):raise ValueError('A interpolação nodal da ação não está contida no lado físico declarado.')
        ext=allocated+frac[:,None]*soil-bf*whole[:,None]
        res=internal-ext
        if not np.isfinite(res).all():raise ValueError('Fluxo nodal não finito.')
        # Only edges shared with a non-selected cell transmit interface force.
        normal_distance=(coords-o)@n
        head=[e for e in cut if max(abs(normal_distance[list(e)]))<=EPS]
        if not head:raise ValueError('Cabeça sem aresta de interface física interior.')
        hn={i for e in head for i in e};other={i for e in cut if e not in head for i in e}
        if any(not partial[i] for i in hn):raise ValueError('Topologia de fronteira incompatível.')
        unique=sorted(hn-other);corners=sorted(hn&other)
        # Independent check of rigid-body and whole-star balance after replacing
        # the weak source allocation by actual source provenance.
        def local_wrenches(v):
            f=v[:,:3];m=v[:,3:]+np.cross(np.c_[coords-o,np.zeros(len(coords))],f)
            return np.c_[f[:,:2]@n,f[:,:2]@t,f[:,2],m[:,:2]@n,m[:,:2]@t,m[:,2]]
        w=local_wrenches(res);body=local_wrenches(ext).sum(axis=0)
        close=body+w[partial].sum(axis=0)
        scale=max(1.,float(np.max(np.abs(w))),float(np.max(np.abs(body))))
        if (np.max(np.abs(res[whole][:,known_idx])) if np.any(whole) else 0)>max(1e-5,1e-7*scale) or max(abs(close[known_idx]))>max(1e-5,1e-6*scale):raise ValueError('Residual após atribuição das fontes físicas excedido.')
        fixed=w[unique].sum(axis=0);amb=w[corners]
        lower=fixed+np.minimum(amb,0.).sum(axis=0);upper=fixed+np.maximum(amb,0.).sum(axis=0)
        known=lambda v:[float(x) if i in known_idx else None for i,x in enumerate(v)]
        out.update(status='INTERVALO NODAL — POR VERIFICAR',components=['Fn','Ft','Fz','Mn','Mt','Mz'],head_length_m=sum(float(np.linalg.norm(coords[a]-coords[b])) for a,b in head),head_edges=len(head),head_unique_nodes=len(unique),head_ambiguous_nodes=len(corners),head_fixed_6d=known(fixed),head_lower_6d=known(lower),head_upper_6d=known(upper),head_corner_6d=[known(v) for v in amb],source_allocated_body_6d=known(body),source_closure_6d=known(close),source_relative_residual=float(max(abs(close[known_idx]))/scale),crossing_line_sources=len(crossing))
        if not corners:
            out['head_nodal_trace']=dict(nodes=[dict(node=tags[i],xy_m=coords[i].tolist(),force_couple_global=known(res[i])) for i in sorted(hn)],edges=[[tags[i],tags[j]] for i,j in head])
    except (ValueError,TypeError,KeyError,ArithmeticError) as exc:out['reason']=str(exc)
    return out
