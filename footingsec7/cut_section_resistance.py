"""Independent nodal element-force cuts on actual mesh edges.
No interpolation across a cut element and no forced equilibrium. P1 is a
work-equivalent discrete trace, not a certified continuum stress field.
"""
from collections import defaultdict
import numpy as np
from .nodal_cut_reference import reduce_wrench,EPS

SCOPE='Corte por fronteiras MEF; forças internas reais, dois traços unilaterais e salto nodal. Não qualifica tensões contínuas, resistência EC2, ancoragens ou regiões D.'

class ElementCutMesh:
    def __init__(self,rows,points,reference):
        self.ref=reference
        if list(reference.indices)!=list(range(6)) or not reference.equilibrium:raise ValueError('Referência nodal 6D indisponível.')
        self.xy=np.asarray(reference.xy,float);self.tags=[p['node'] for p in points]
        if len(set(self.tags))!=len(self.xy) or not np.allclose(self.xy,[[p['x_m'],p['y_m']] for p in points],rtol=0,atol=EPS):raise ValueError('Nós incompatíveis.')
        self.tagindex={t:i for i,t in enumerate(self.tags)};coord={tuple(np.round(x,9)):i for i,x in enumerate(self.xy)}
        if len(coord)!=len(self.xy):raise ValueError('Coordenadas nodais ambíguas.')
        self.ids=[];self.edges=defaultdict(list);self.force=[];seen=set();missing=False
        for k,r in enumerate(rows):
            tag=r['element'];xy=np.asarray(r['corners'],float)
            if tag in seen or xy.shape!=(4,2) or not np.isfinite(xy).all():raise ValueError('Elemento inválido/duplicado.')
            seen.add(tag)
            ids=[self.tagindex[t] for t in r['node_tags']] if 'node_tags' in r else [coord[tuple(np.round(x,9))] for x in xy]
            if len(set(ids))!=4 or not np.allclose(self.xy[ids],xy,rtol=0,atol=EPS):raise ValueError('Geometria do elemento divergente.')
            self.ids.append(ids)
            for i,j in zip(ids,ids[1:]+ids[:1]):self.edges[tuple(sorted((i,j)))].append(k)
            f=r.get('global_nodal_forces')
            if f is None:missing=True
            else:
                f=np.asarray(f,float)
                if f.shape!=(4,6) or not np.isfinite(f).all():raise ValueError('Forças nodais de elemento inválidas.')
            self.force.append(f)
        self.ids=np.asarray(self.ids,int)
        if not len(self.ids) or set(self.ids.ravel())!=set(range(len(self.xy))) or any(len(v)>2 for v in self.edges.values()):raise ValueError('Topologia incompleta ou não-manifold.')
        self.available=not missing;self.max_node_error=None;self.max_element_error=None
        if self.available:
            self.force=np.asarray(self.force,float);xy=self.xy[self.ids];rel=xy-xy.mean(axis=1)[:,None,:]
            w=self.force.copy();w[:,:,3:]+=np.cross(np.dstack((rel,np.zeros(rel.shape[:2]))),self.force[:,:,:3]);er=w.sum(axis=1)
            if np.any(abs(er)>1e-6+1e-7*abs(w).sum(axis=1)):raise ValueError('Elemento não equilibrado.')
            self.max_element_error=abs(er).max(axis=0).tolist();a=np.zeros_like(reference.total);np.add.at(a,self.ids.ravel(),self.force.reshape(-1,6));err=a-reference.total
            if not np.allclose(a,reference.total,rtol=1e-7,atol=1e-5):raise ValueError('Forças de elemento não reproduzem as ações nodais independentes.')
            self.max_node_error=abs(err).max(axis=0).tolist()
    def cut(self,origin,normal,expected_width=None):
        o=np.asarray(origin,float);n=np.asarray(normal,float)
        if o.shape!=(2,) or n.shape!=(2,) or not np.isfinite(np.r_[o,n]).all() or np.linalg.norm(n)<=EPS:raise ValueError('Corte inválido.')
        n=n/np.linalg.norm(n);t=np.array([-n[1],n[0]]);d=(self.xy-o)@n;de=d[self.ids];neg=(de<-EPS).any(axis=1);pos=(de>EPS).any(axis=1)
        out=dict(scope=SCOPE,design_eligible=False,adopted=False,origin_global=o.tolist(),normal_global=n.tolist(),crossed_elements=int((neg&pos).sum()))
        if not neg.any() or not pos.any():return dict(out,status='SEM CORTE INTERIOR')
        if (neg&pos).any():return dict(out,status='CORTE NÃO CONFORME — FLUXO CONTÍNUO POR DEMONSTRAR')
        if np.any(~(neg|pos)):return dict(out,status='NÃO AVALIÁVEL',reason='Elemento degenerado no plano.')
        side_masks=(neg,pos);links=[e for e,els in self.edges.items() if len(els)==2 and neg[els[0]]!=neg[els[1]]]
        if not links:return dict(out,status='NÃO AVALIÁVEL',reason='Sem arestas de transferência.')
        sides_nodes=[set(self.ids[m].ravel()) for m in side_masks];common=sides_nodes[0]&sides_nodes[1];nodes=sorted(set(v for e in links for v in e))
        if common!=set(nodes) or np.any(abs(d[nodes])>EPS):return dict(out,status='NÃO AVALIÁVEL',reason='Interface descontínua ou topologia incompatível.')
        s=(self.xy[nodes]-o)@t;ni={k:i for i,k in enumerate(nodes)};mass=np.zeros((len(nodes),len(nodes)));intervals=[];deg=defaultdict(int)
        for a,b in links:
            i,j=ni[a],ni[b];L=abs(s[j]-s[i]);deg[a]+=1;deg[b]+=1
            if L<=EPS:raise ValueError('Aresta degenerada.')
            mass[np.ix_([i,j],[i,j])]+=L/6*np.array([[2.,1.],[1.,2.]])
            intervals.append((min(s[i],s[j]),max(s[i],s[j])))
        intervals.sort();width=sum(b-a for a,b in intervals)
        if max(deg.values())>2 or any(b>c+EPS for (_,b),(c,_) in zip(intervals,intervals[1:])):return dict(out,status='NÃO AVALIÁVEL',reason='Traço sobreposto/ramificado.')
        if expected_width is not None and abs(width-expected_width)>max(1e-6,1e-6*width):return dict(out,status='NÃO AVALIÁVEL',reason='Largura da secção incompatível.',width_m=width)
        out.update(width_m=width,interface_nodes=len(nodes),interface_edges=len(links),chords=int(1+sum(c>b+EPS for (_,b),(c,_) in zip(intervals,intervals[1:]))))
        if not self.available:return dict(out,status='CORTE CONFORME — FORÇAS INTERNAS NÃO ARQUIVADAS')
        side_rows=[];vals=[];external=self.ref.total
        for sign,m,allnodes in zip((-1,1),side_masks,sides_nodes):
            a=np.zeros_like(external);np.add.at(a,self.ids[m].ravel(),self.force[m].reshape(-1,6));inner=sorted(allnodes-common)
            v=a[nodes];vals.append(v);w=reduce_wrench(self.xy[nodes],v,o);ext=reduce_wrench(self.xy[inner],external[inner],o) if inner else np.zeros(6);res=w+ext
            if not np.allclose(a[inner],external[inner],rtol=1e-7,atol=1e-5) or not np.allclose(w,-ext,rtol=1e-7,atol=1e-5):raise ValueError('Equilíbrio unilateral não demonstrado.')
            q=np.linalg.solve(mass,v);p1=np.zeros(6)
            for a,b in links:
                i,j=ni[a],ni[b];L=abs(s[j]-s[i]);
                for g in (.5-.5/np.sqrt(3),.5+.5/np.sqrt(3)):
                    f=(1-g)*q[i]+g*q[j];x=(1-g)*self.xy[a]+g*self.xy[b];p1+=np.r_[f[:3],f[3:]+np.cross(np.r_[x-o,0.],f[:3])]*L/2
            if not np.allclose(mass@q,v,rtol=1e-8,atol=1e-6) or not np.allclose(p1,w,rtol=1e-7,atol=1e-5):raise ValueError('Traço P1 não conserva o torsor nodal.')
            side_rows.append(dict(side=sign,element_interface_wrench=w.tolist(),external_noninterface_wrench=ext.tolist(),equilibrium_residual=res.tolist(),p1_wrench=p1.tolist(),p1_traction_global=q.tolist(),N_tension_kN=float(sign*(ext[:2]@n)),M_bottom_kNm=float(-sign*(ext[3:5]@t)),Vz_kN=float(ext[2])))
        jump=vals[0]+vals[1]-external[nodes]
        if not np.allclose(vals[0]+vals[1],external[nodes],rtol=1e-7,atol=1e-5):raise ValueError('Salto nodal incompatível com ações no corte.')
        return dict(out,status='EQUILÍBRIO DISCRETO 6D DEMONSTRADO — CONDICIONAL',sides=side_rows,on_interface_wrench=reduce_wrench(self.xy[nodes],external[nodes],o).tolist(),max_interface_jump_error=abs(jump).max(axis=0).tolist(),max_node_error=self.max_node_error,max_element_error=self.max_element_error,interface_xy=self.xy[nodes].tolist())

def compare_resistance(cut,member,faces,materials,*,owner,location):
    """Conditional uniaxial and shear references on a straight P1 trace.
    Not a continuum qualification; no resistance assigned to a union, and no
    credit for anchorage, crossing reinforcement or unproved local reinforcement.
    """
    from .section_nm_batch import nm_batch
    from .individual_common_design import _base
    from .shell_section_resistance import ShellSection
    out=dict(status='POR VERIFICAR',design_eligible=False,adopted=False,scope='Comparações N–M direto e corte EC2 6.2.2 no traço nodal P1; distribuição contínua, esforços transversais acoplados e amarração por demonstrar.')
    if not cut.get('status','').startswith('EQUILÍBRIO DISCRETO') or cut.get('chords')!=1 or owner!=member.name:return dict(out,reason='Corte não qualificado, secção múltipla ou união física; não atribuir resistência a um membro.')
    h=member.h*1000;ang=np.radians(member.angle_deg);n=np.array(cut['normal_global']);t=np.array([-n[1],n[0]]);axes=np.array([[np.cos(ang),np.sin(ang)],[-np.sin(ang),np.cos(ang)]]);proj=abs(axes@n);j=int(np.argmax(proj))
    if proj[1-j]>1e-8:return dict(out,reason='Corte oblíquo relativamente à armadura; modelo uniaxial não aplicável.')
    direction=('x','y')[j];out['direction']=direction
    sec=ShellSection.from_faces(h,faces,materials)
    if sec is None:return dict(out,reason='Gaiola completa indisponível.')
    ab=_base(faces[direction+'_inf'],h);at=_base(faces[direction+'_sup'],h)
    d=min(ab['d_mm'],at['d_mm']);rho=min(.02,min(ab['As_mm2_m'],at['As_mm2_m'])/(1000*d));k=min(2.,1+np.sqrt(200/d));vmin=.035*k**1.5*np.sqrt(materials.fck);vbase=max(vmin,.18/materials.gamma_c*k*(100*rho*materials.fck)**(1/3))
    records=[]
    for side in cut['sides']:
        sign=side['side'];q=np.array(side['p1_traction_global']);N=-sign*(q[:,:2]@n);M=sign*(q[:,3:5]@t);V=abs(q[:,2]);nm=nm_batch(N,M,h=h,at=at['As_mm2_m'],ab=ab['As_mm2_m'],ct=h-at['d_mm'],cb=h-ab['d_mm'],materials=materials)
        # No favorable compression term and no reduced load near supports.
        sigma=-np.maximum(N,0)/h;vrmin=np.maximum(0,vmin+.15*sigma)*d;vrcandidate=np.maximum(0,vbase+.15*sigma)*d
        for i in range(len(N)):
            records.append(dict(side=sign,xy=cut['interface_xy'][i],N_kN_m=float(N[i]),M_bottom_kNm_m=float(M[i]),V_kN_m=float(V[i]),M_lower_kNm_m=float(nm['lower'][i]) if nm['axial_valid'][i] else None,M_upper_kNm_m=float(nm['upper'][i]) if nm['axial_valid'][i] else None,nm_satisfied=bool(nm['ok'][i]),V_min_reference_kN_m=float(vrmin[i]),V_candidate_reference_kN_m=float(vrcandidate[i]),V_min_exceeded=bool(V[i]>vrmin[i]+1e-8),V_candidate_exceeded=bool(V[i]>vrcandidate[i]+1e-8),N_tangential_kN_m=float(q[i,:2]@t),M_normal_kNm_m=float(q[i,3:5]@n),M_drilling_kNm_m=float(q[i,5])))
    return dict(out,status='COMPARAÇÕES CONDICIONAIS — POR VERIFICAR',location=location,d_mm=d,rho=rho,k=k,vmin_MPa=vmin,reference='NP EN 1992-1-1:2010 §6.1, §6.2.2 (6.2a,b), (6.3N); sem crédito resistente efetivo de Asl não ancorada.',samples=len(records),nm_satisfied=sum(r['nm_satisfied'] for r in records),V_min_exceeded=sum(r['V_min_exceeded'] for r in records),V_candidate_exceeded=sum(r['V_candidate_exceeded'] for r in records),records=records)
