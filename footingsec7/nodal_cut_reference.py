"""Exact point-measure reference of archived external FE nodal actions.

This is NOT a recovered shell traction or a continuum stress reconstruction.
All forces and couples are independent input observations. No correction of a
residual, artificial cell couple or invented redistribution is permitted.
When a cut contains loaded nodes, report both limiting partitions, never half
of a point action or an independently enveloped six-vector.
"""
from collections import defaultdict
import numpy as np

SCOPE = ('Referência discreta de ações nodais equivalentes e contacto MEF no plano '
         'de corte; não é fluxo de casca, nem convergência da secção contínua, '
         'nem verificação resistente EC2.')
EPS = 1e-8


def vector(value, n):
    a = np.asarray(value, dtype=float)
    if a.shape != (n,) or not np.isfinite(a).all():
        raise ValueError('Vetor nodal inválido.')
    return a


def reduce_wrench(xy, values, origin):
    """Sum forces and free couples, transporting to the specified planar origin."""
    xy = np.asarray(xy, dtype=float); values = np.asarray(values, dtype=float)
    if xy.shape != (len(values), 2) or values.ndim != 2 or values.shape[1] != 6:
        raise ValueError('Coordenadas/ações nodais incompatíveis.')
    if not np.isfinite(xy).all() or not np.isfinite(values).all():
        raise ValueError('Ações nodais não finitas.')
    relative = xy - vector(origin, 2)
    f = values[:, :3]
    return np.r_[f.sum(axis=0), (values[:, 3:] + np.cross(np.c_[relative, np.zeros(len(xy))], f)).sum(axis=0)]


def contact_breakdown(xy, centroids, density, areas, actual_forces, *, clipped=None):
    """Independently decompose cell reconstruction minus actual nodal contact.

    Transport term = (centroid - node) x reconstructed cell force.
    Measure term = mismatch between reconstructed and recorded reaction,
    evaluated at the real node. Optional clipped=(ids, areas, centroids)
    describes the physical-base intersection, accounting separately for the
    small geometric clipping of rounded mesh boundary coordinates. The three
    terms sum to the direct difference. All coordinates in a common plane.
    """
    xy=np.asarray(xy,float);centroids=np.asarray(centroids,float)
    density=np.asarray(density,float);areas=np.asarray(areas,float);actual=np.asarray(actual_forces,float)
    n=len(xy)
    if (xy.shape!=(n,2) or centroids.shape!=(n,2) or density.shape!=(n,3)
        or actual.shape!=(n,3) or areas.shape!=(n,) or n==0
        or not all(np.isfinite(v).all() for v in (xy,centroids,density,areas,actual))
        or np.any(areas<=0)):
        raise ValueError('Medidas de contacto incompatíveis.')
    cell=density*areas[:,None]; zeros=np.zeros((n,3))
    full=reduce_wrench(centroids,np.c_[cell,zeros],[0,0]);nodal=reduce_wrench(xy,np.c_[actual,zeros],[0,0]);clipped_wrench=full.copy()
    if clipped is not None:
        ids,ca,cc=clipped;ids=np.asarray(ids);ca=np.asarray(ca,float);cc=np.asarray(cc,float)
        if (ids.ndim!=1 or not np.issubdtype(ids.dtype,np.integer) or len(ids)==0 or len(set(ids))!=len(ids) or np.any(ids<0) or np.any(ids>=n)
            or ca.shape!=(len(ids),) or cc.shape!=(len(ids),2) or not np.isfinite(ca).all() or not np.isfinite(cc).all()
            or np.any(ca<=0) or np.any(ca-areas[ids]>np.maximum(1e-10,1e-8*areas[ids]))):
            raise ValueError('Interseção das células com a base inválida.')
        clipped_wrench=reduce_wrench(cc,np.c_[density[ids]*ca[:,None],np.zeros((len(ids),3))],[0,0])
    clip_error=clipped_wrench-full;direct=clipped_wrench-nodal
    transport=np.r_[np.zeros(3),np.cross(np.c_[centroids-xy,np.zeros(n)],cell).sum(axis=0)]
    measure=reduce_wrench(xy,np.c_[cell-actual,zeros],[0,0])
    if not np.allclose(direct,transport+measure+clip_error,rtol=1e-8,atol=1e-7):
        raise ValueError('Decomposição do transporte de contacto não conservativa.')
    return dict(nodal=nodal,centroid_transport=transport,measure_error=measure,
                clipping_error=clip_error,direct_error=direct)


class NodalCaseIndex:
    """Validate archive identities once per case. Actual loads include the
    per-source consistent nodal contributions, which can share a node ID.
    External beam end forces have the opposite sign to element resisting forces.
    Experimental equivalent beam self-weight already accounted in the exported
    global_force by the solver; incremental internal ribs are not supported.
    """
    def __init__(self,case,*,diagnostic_embedded=False):
        if case.status!='VERIFICAR':raise ValueError('Resposta nodal não aceite.')
        connector_count=case.nodal_equilibrium.get('diagnostic_connector_count',0)
        self.embedded=case.horizontal_audit.get('diagnostic_embedded_joints',[])
        if connector_count or self.embedded:
            if not diagnostic_embedded or connector_count!=len(self.embedded):raise ValueError('Ligações interpoladas: distribuição física do torsor por qualificar; referência pontual proibida.')
        if case.nodal_equilibrium.get('status')!='EQUILIBRIO_NODAL_LIVRE_CONFORME':
            raise ValueError('Equilíbrio nodal de origem não demonstrado.')
        if case.nodal_equilibrium.get('tied_groups')!=0 or case.nodal_equilibrium.get('constrained_equations_excluded')!=0:
            raise ValueError('Forças de restrição nodal por recuperar.')
        if not case.applied_loads or not case.contact_points:
            raise ValueError('Ações nodais/contacto arquivados indisponíveis.')
        self.points=defaultdict(list);self.loads=defaultdict(list);self.beams=defaultdict(list)
        self.horizontal=case.horizontal_audit.get('contact_method') in ('Contact3D','ASDimplex')
        nodes={}
        for p in case.contact_points:
            tag=p['node'];pad=p['pad'];xy=vector([p['x_m'],p['y_m']],2)
            if tag in nodes:raise ValueError('Identificador de nó de contacto duplicado.')
            nodes[tag]=(pad,xy);self.points[pad].append(p)
        for load in case.applied_loads:
            tag=load['node'];pad=load['pad'];xy=vector([load['x_m'],load['y_m']],2)
            if tag not in nodes or nodes[tag][0]!=pad or np.max(abs(nodes[tag][1]-xy))>EPS:
                raise ValueError('Ação nodal não coincide com o nó/placa MEF.')
            self.loads[pad].append(load)
        connected=set()
        for g in self.embedded:
            from .native_joint_wrench import triangle_weights
            pad=g['pad'];o=vector(g['anchor'],2);p=np.asarray(g['triangle'],float);triangle_weights(p,o)
            if not g.get('passed') or len(g['retained'])!=3 or len(set(g['retained']))!=3 or not g['beam_ends']:raise ValueError('Transferência interpolada não auditada.')
            v=np.asarray(g['retained_applied'],float)
            if v.shape!=(3,6) or not np.isfinite(v).all():raise ValueError('Forças de ligação inválidas.')
            for i,t in enumerate(g['retained']):
                if t not in nodes or nodes[t][0]!=pad or np.max(abs(nodes[t][1]-p[i]))>EPS:raise ValueError('Nó retido sem identidade física.')
            reference=np.zeros(6)
            for i,end in g['beam_ends']:
                if (i,end) in connected or end not in ('A','B') or type(i) is not int or not 0<=i<len(case.beam_actions):raise ValueError('Extremidade interpolada duplicada/inválida.')
                b=case.beam_actions[i]
                if b['start' if end=='A' else 'end']!=pad or np.max(abs(vector(b['global_'+end],2)-o))>EPS:raise ValueError('Âncora interpolada não coincide com viga.')
                reference-=vector(b['global_force_'+end],6);connected.add((i,end))
            if not np.allclose(reduce_wrench(p,v,o),reference,atol=1e-4,rtol=0):raise ValueError('Transferência interpolada não conserva torsor de extremidade.')
            for q,f in zip(p,v):self.beams[pad].append((q,f))
        for i,b in enumerate(case.beam_actions):
            if b.get('internal_rib'):
                self.beams[b['start']].append((None,None));self.beams[b['end']].append((None,None));continue
            for end,key in [('A','start'),('B','end')]:
                if (i,end) in connected:continue
                pad=b[key]
                if pad not in self.points:raise ValueError('Extremidade de viga sem placa física.')
                self.beams[pad].append((vector(b['global_'+end],2),-vector(b['global_force_'+end],6)))

    def field(self,pad,origin):
        points=self.points.get(pad,[]);loads=self.loads.get(pad,[])
        if not points or not loads:raise ValueError('Sem contacto/ações nodais identificados para a placa.')
        xy=np.array([[p['x_m'],p['y_m']] for p in points],float)
        tags={p['node']:i for i,p in enumerate(points)}
        ground=np.zeros((len(points),6));applied=ground.copy();beam=ground.copy()
        ground[:,2]=[p['soil_R_kN'] for p in points]
        if self.horizontal:
            # Missing horizontal reactions are a hard blocker, not zero.
            ground[:,:2]=[[p['soil_Rx_kN'],p['soil_Ry_kN']] for p in points]
        for load in loads:
            applied[tags[load['node']]]+=vector([load['Hx_kN'],load['Hy_kN'],-load['N_kN'],-load['Mx_kNm'],load['My_kNm'],load['Mz_kNm']],6)
        for pos,action in self.beams.get(pad,[]):
            if pos is None:raise ValueError('Nervura incremental: transferência de interface por recuperar.')
            matches=np.flatnonzero(np.max(abs(xy-pos),axis=1)<=EPS)
            if len(matches)!=1:raise ValueError('Extremidade da viga não coincide com um único nó MEF.')
            beam[matches[0]]+=action
        return NodalCutReference(xy,ground,applied,beam,origin,horizontal=self.horizontal)


class NodalCutReference:
    def __init__(self,xy,ground,applied,beam,origin,*,horizontal):
        self.xy=np.asarray(xy,float);self.origin=vector(origin,2)
        self.ground=np.asarray(ground,float);self.applied=np.asarray(applied,float);self.beam=np.asarray(beam,float)
        self.indices=np.arange(6) if horizontal else np.array([2,3,4]);self.total=self.ground+self.applied+self.beam
        self.ground_wrench=reduce_wrench(self.xy,self.ground,self.origin)
        self.applied_wrench=reduce_wrench(self.xy,self.applied,self.origin)
        self.beam_wrench=reduce_wrench(self.xy,self.beam,self.origin)
        self.residual=reduce_wrench(self.xy,self.total,self.origin)
        if not np.isfinite(self.residual).all():raise ValueError('Torsor nodal não finito.')
        # Separate force and moment scales, using the *uncombined* external
        # contributions, not a tolerance tuned to the residual.
        self.tol=np.maximum(1e-5,1e-7*sum(abs(self._at_origin(v,self.origin)).sum(axis=0) for v in (self.ground,self.applied,self.beam)))
        self.equilibrium=bool(np.all(abs(self.residual[self.indices])<=self.tol[self.indices]))

    def _at_origin(self,values,origin):
        return np.c_[values[:,:3],values[:,3:]+np.cross(np.c_[self.xy-origin,np.zeros(len(self.xy))],values[:,:3])]

    def known(self,v):return [float(x) if i in self.indices else None for i,x in enumerate(v)]

    def summary(self):
        return dict(status='EQUILÍBRIO NODAL — POR VERIFICAR' if self.equilibrium else 'RESIDUAL NODAL EXCEDIDO — POR VERIFICAR',equilibrium=self.equilibrium,components_available=self.indices.tolist(),origin_global=self.origin.tolist(),ground=self.known(self.ground_wrench),applied=self.known(self.applied_wrench),beam=self.known(self.beam_wrench),residual=self.known(self.residual),tolerance=self.known(self.tol),design_eligible=False,scope=SCOPE)

    def cut(self,origin,normal,continuous_sides=None):
        origin=vector(origin,2);n=vector(normal,2);norm=np.linalg.norm(n)
        if norm<=EPS:raise ValueError('Normal nodal inválida.')
        n=n/norm;t=np.array([-n[1],n[0]])
        distance=(self.xy-origin)@n;negative=distance < -EPS;positive=distance > EPS;on=~(negative|positive)
        ground=self._at_origin(self.ground,origin);applied=self._at_origin(self.applied+self.beam,origin);total=ground+applied
        # Evaluate both complementary half-spaces independently (not by
        # subtraction from a chosen total, and no splitting of nodal couples).
        wn,wp,wc=(total[m].sum(axis=0) for m in (negative,positive,on))
        whole=total.sum(axis=0);gn,gp,gc=(ground[m].sum(axis=0) for m in (negative,positive,on))
        an,ap,ac=(applied[m].sum(axis=0) for m in (negative,positive,on))
        tol=np.maximum(1e-5,1e-7*(abs(ground)+abs(applied)).sum(axis=0))
        def side(w,g,a,sign):
            out=dict(side=sign,wrench_global=self.known(w),ground_Fz_kN=float(g[2]),applied_Fz_kN=float(a[2]),M_bottom_signed_kNm=float(-sign*(w[3:5]@t)))
            if continuous_sides is not None:
                old=next(x for x in continuous_sides if x['side']==sign)['wrench_global']
                out['delta_from_continuous']=[None if x is None or y is None else x-y for x,y in zip(out['wrench_global'],old)]
            return out
        limits=[]
        for assigned in ((-1,1) if on.any() else (0,)):
            l,r=(wn+wc,wp) if assigned==-1 else (wn,wp+wc) if assigned==1 else (wn,wp)
            gl,gr=(gn+gc,gp) if assigned==-1 else (gn,gp+gc) if assigned==1 else (gn,gp)
            al,ar=(an+ac,ap) if assigned==-1 else (an,ap+ac) if assigned==1 else (an,ap)
            partition=l+r-whole
            limits.append(dict(coincident_nodes_assigned_to=assigned,sides=[side(l,gl,al,-1),side(r,gr,ar,1)],partition_error=self.known(partition),external_residual=self.known(l+r),equilibrium=bool(self.equilibrium and np.all(abs(partition[self.indices])<=tol[self.indices]) and np.all(abs((l+r)[self.indices])<=tol[self.indices]))))
        return dict(status='REFERÊNCIA NODAL EQUILIBRADA — POR VERIFICAR' if all(v['equilibrium'] for v in limits) else 'REFERÊNCIA NODAL NÃO EQUILIBRADA — POR VERIFICAR',origin_global=origin.tolist(),normal_global=n.tolist(),coincident_nodes=int(on.sum()),coincident_wrench=self.known(wc),limits=limits,components_available=self.indices.tolist(),design_eligible=False,scope=SCOPE)
