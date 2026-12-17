"""Closed local strip audit from independent shell-field and external load integrations.

Piecewise constant mean Gauss resultants, one-sided interior traces, no
smoothing or imposed closure. Local strip width is the physical support
span, NOT an effective design width. The residual is a diagnostic only.
"""
from math import hypot, isfinite, sqrt
import numpy as np
import shapely
from shapely.geometry import LineString, Polygon
from shapely.geometry.polygon import orient
from shapely.strtree import STRtree
from .physical_plate_cuts import EPS, _global
from .foundation import concrete_properties

SCOPE='Faixa geométrica local; fluxos de casca por médias Gauss (traço interior), sem imposição de equilíbrio. Não é largura efetiva EC2 nem aprovação resistente.'


def _lines(g):
    if g.geom_type=='LineString':
        if g.length>EPS:yield g
    elif hasattr(g,'geoms'):
        for v in g.geoms:yield from _lines(v)


def gauss_trace(element, point):
    """Bilinear interpolation/extrapolation of the four *actual* Gauss values.

    This is a separate numerical diagnostic, not an equilibrated stress field.
    Inverse mapping is evaluated in the real Q4 geometry.
    """
    from .network_adaptive_mesh import quad_weights
    values=np.asarray(element['global_gauss'],dtype=float)
    if values.shape!=(4,8) or not np.isfinite(values).all():raise ValueError('Campo Gauss inválido.')
    w=quad_weights(element['corners'],point)
    if w is None:raise ValueError('Ponto de fronteira fora do Q4 físico.')
    xi=(2*(w[1]+w[2])-1)*sqrt(3);eta=(2*(w[2]+w[3])-1)*sqrt(3)
    N=np.array([(1-xi)*(1-eta),(1+xi)*(1-eta),(1+xi)*(1+eta),(1-xi)*(1+eta)])/4
    return N@values


def exact_interior_interval(corners, center, inward):
    """Unshifted Q4/line intersection, one-sided when on a mesh edge.

    Return transverse coordinates along (-inward_y, inward_x). A previous
    normal offset selected the side but also moved the intersection on skew
    Q4s: Gauss evaluation on the original line could then lie outside the
    element. Here only side selection uses a tolerance; no offset geometry,
    smoothing, extrapolation beyond the physical cell, or imposed closure.
    """
    xy=np.asarray(corners,float);c=np.asarray(center,float);n=np.asarray(inward,float)
    if xy.shape!=(4,2) or c.shape!=(2,) or n.shape!=(2,) or not np.isfinite(np.r_[xy.ravel(),c,n]).all() or abs(np.linalg.norm(n)-1)>1e-8:
        raise ValueError('Geometria Q4/traço inválida.')
    rel=xy-c;t=np.array([-n[1],n[0]]);d=rel@n;v=rel@t
    tol=max(1e-10,32*np.finfo(float).eps*max(1.,np.max(np.abs(xy)),np.max(np.abs(c))))
    d[np.abs(d)<=tol]=0.
    # The inward half-plane must contain actual cell area. A coincident
    # edge belonging to the exterior cell is not a second contribution.
    if np.max(d)<=0 or np.min(d)>0:return None
    cuts=[float(v[i]) for i in range(4) if d[i]==0.]
    for i in range(4):
        j=(i+1)%4
        if d[i]*d[j]<0:
            a=d[i]/(d[i]-d[j]);cuts.append(float(v[i]+a*(v[j]-v[i])))
    if len(cuts)<2:return None
    lo,hi=min(cuts),max(cuts)
    return (lo,hi) if hi-lo>1e-10 else None


class StripField:
    def __init__(self, field, elements):
        self.field=field;self.p=field.p
        self.elements=[e for e in elements if e['pad']==self.p.name]
        if not self.elements:raise ValueError('Sem campo Shell recuperado nesta placa física.')
        self.polygons=[Polygon(e['corners']) for e in self.elements]
        self.base_global=Polygon([_global(self.p,*v) for v in field.base.exterior.coords], [[_global(self.p,*v) for v in ring.coords] for ring in field.base.interiors])
        u=shapely.union_all(self.polygons);tol=max(1e-7,self.base_global.area*1e-7)
        if any(not g.is_valid or g.area<=EPS for g in self.polygons) or u.symmetric_difference(self.base_global).area>tol or abs(sum(g.area for g in self.polygons)-u.area)>tol:raise ValueError('Campo Shell não cobre integralmente a placa sem duplicação.')
        self.tree=STRtree(self.polygons)

    def edge(self,a,b,origin):
        """CCW polygon edge: outward normal right of edge; trace inside."""
        a,b,origin=map(lambda x:np.asarray(x,dtype=float),(a,b,origin));L=float(np.linalg.norm(b-a));t=(b-a)/L;n=np.array([t[1],-t[0]]);center=(a+b)/2
        # A physical free edge contributes no continuum boundary traction;
        # concentrated beam/support actions are integrated separately.
        edge=LineString([a,b]);interior=edge.difference(self.base_global.boundary.buffer(2e-8))
        w=np.zeros(6);Mnn=Mnt=Nnn=Nnt=Qn=bot=top=0.;coverage=0.;parts=0
        trace_w=np.zeros(6);trace_available=True;trace_error=None
        for seg in _lines(interior):
            c=np.asarray(seg.centroid.coords[0]);half=seg.length/2
            # inward normal gives interior trace; its tangent is the edge t.
            search=seg.buffer(2e-7)
            local_ranges=[]
            for k in self.tree.query(search):
                e=self.elements[int(k)];interval=exact_interior_interval(e['corners'],c,-n)
                if interval is None:continue
                lo,hi=max(-half,interval[0]),min(half,interval[1]);dl=hi-lo
                if dl<=1e-9:continue
                local_ranges.append((lo,hi));coverage+=dl;parts+=1
                N=np.array([[e['Nxx_kN_m'],e['Nxy_kN_m']],[e['Nxy_kN_m'],e['Nyy_kN_m']]])
                M=np.array([[e['Mxx_kNm_m'],e['Mxy_kNm_m']],[e['Mxy_kNm_m'],e['Myy_kNm_m']]])
                Q=np.array([e['Vx_kN_m'],e['Vy_kN_m']]);nt=np.array([-n[1],n[0]])
                f=np.r_[N@n,Q@n]*dl
                # Shell convention: Mxx negative under bottom tension.
                # Physical bending couple about tangent = Mnn; twist about -normal.
                mnn=float(n@M@n);mnt=float(nt@M@n);m=np.r_[nt*mnn-n*mnt,0.]*dl
                xy=c-(lo+hi)/2*t-origin
                w+=np.r_[f,m+np.cross([*xy,0.],f)]
                Mnn+=mnn*dl;Mnt+=mnt*dl;Nnn+=float(n@N@n)*dl;Nnt+=float(nt@N@n)*dl;Qn+=float(Q@n)*dl
                bot+=max(0.,-mnn+abs(mnt))*dl;top+=max(0.,mnn+abs(mnt))*dl
                # Independently integrate the bilinear field at three Gauss
                # stations along the actual boundary; no smoothing across Q4s.
                if trace_available:
                    try:
                        for gp,weight in ((-sqrt(3/5),5/9),(0.,8/9),(sqrt(3/5),5/9)):
                            point=c-((lo+hi)/2+gp*dl/2)*t
                            q=gauss_trace(e,point)
                            Nt=np.array([[q[0],q[2]],[q[2],q[1]]]);Mt=np.array([[q[3],q[5]],[q[5],q[4]]]);Qt=q[6:]
                            force=np.r_[Nt@n,Qt@n]*weight*dl/2
                            moment=np.r_[nt*float(n@Mt@n)-n*float(nt@Mt@n),0.]*weight*dl/2
                            trace_w+=np.r_[force,moment+np.cross([*(point-origin),0.],force)]
                    except (ValueError,TypeError,KeyError,ArithmeticError) as exc:
                        trace_available=False;trace_error=str(exc)

            ordered=sorted(local_ranges);end=-half
            for lo,hi in ordered:
                if abs(lo-end)>max(1e-6,1e-6*seg.length):raise ValueError('Traço Shell com lacuna ou sobreposição no contorno.')
                end=hi
            if abs(end-half)>max(1e-6,1e-6*seg.length):raise ValueError('Contorno sem cobertura Shell integral.')
        if not np.isfinite(w).all():raise ValueError('Fluxo Shell não finito.')
        if abs(coverage-interior.length)>max(1e-6,1e-6*L):raise ValueError('Cobertura da fronteira incompleta.')
        return dict(start=a.tolist(),end=b.tolist(),normal=n.tolist(),length_m=L,interior_length_m=coverage,free_length_m=max(0.,L-interior.length),wrench=w.tolist(),Mnn_kNm=Mnn,Mnt_kNm=Mnt,Nnn_kN=Nnn,Nnt_kN=Nnt,Qn_kN=Qn,wood_armer_bottom_kNm=bot,wood_armer_top_kNm=top,parts=parts,gauss_trace_wrench=trace_w.tolist() if trace_available else None,gauss_trace_error=trace_error)

    def audit(self,origin_global,normal_global,side,width_m,length_m,*,tolerance=.05):
        from .network_punching import _local
        o=np.asarray(origin_global,dtype=float);n=np.asarray(normal_global,dtype=float)
        if o.shape!=(2,) or n.shape!=(2,) or not np.isfinite(np.r_[o,n,width_m,length_m,tolerance]).all() or min(width_m,length_m,tolerance)<=0 or side not in (-1,1) or np.linalg.norm(n)<=EPS:raise ValueError('Geometria da faixa inválida.')
        n=n/np.linalg.norm(n)*side;t=np.array([-n[1],n[0]])
        corners=[o-width_m/2*t,o+width_m/2*t,o+length_m*n+width_m/2*t,o+length_m*n-width_m/2*t]
        local=Polygon([_local(self.p,*v) for v in corners]);region=local.intersection(self.field.base)
        if region.area<=EPS:return dict(status='SEM FAIXA INTERIOR',reason='Faixa fora da placa física.')
        if region.geom_type!='Polygon' or region.interiors:return dict(status='NÃO AVALIÁVEL',reason='Faixa desconexa ou com abertura; não agregar fronteiras.')
        # A boundary point cannot be counted arbitrarily; line on boundary likewise.
        conflicts=[label for point,label,_ in self.field.points if point.distance(region.boundary)<=EPS]
        conflicts.extend(s.source for line,s in self.field.lines if line.intersection(region.boundary).length>EPS)
        if conflicts:return dict(status='NÃO AVALIÁVEL',reason='Ação física coincidente com fronteira da faixa.',interferences=sorted(set(conflicts)))
        v=self.field.integrate(region);delta=o-np.array([self.p.x,self.p.y]);external=v['total'].copy();external[3:]-=np.cross([*delta,0.],external[:3])
        glob=orient(Polygon([_global(self.p,*v) for v in region.exterior.coords]),sign=1.)
        coords=list(glob.exterior.coords);edges=[self.edge(a,b,o) for a,b in zip(coords,coords[1:]) if hypot(b[0]-a[0],b[1]-a[1])>EPS]
        flows=np.array([e['wrench'] for e in edges]);residual=external+flows.sum(axis=0)
        scale=np.maximum(1.,np.abs(external)+np.abs(flows).sum(axis=0));relative=np.abs(residual)/scale
        indices=self.field.indices;known=lambda a:[float(x) if i in indices else None for i,x in enumerate(a)]
        # No missing tangential components are represented as zero.
        trace_complete=all(e['gauss_trace_wrench'] is not None for e in edges)
        trace_info={}
        if trace_complete:
            trace=np.array([e['gauss_trace_wrench'] for e in edges]);tr=external+trace.sum(axis=0);ts=np.maximum(1.,np.abs(external)+np.abs(trace).sum(axis=0))
            trace_info=dict(gauss_trace_shell_wrench=known(trace.sum(axis=0)),gauss_trace_residual=known(tr),gauss_trace_max_relative_residual=float(max(np.abs(tr/ts)[indices])))
        for e in edges:
            e['wrench']=known(e['wrench'])
            if e['gauss_trace_wrench'] is not None:e['gauss_trace_wrench']=known(e['gauss_trace_wrench'])
        head=[e for e in edges if abs(np.dot(np.array(e['start'])-o,n))<1e-7 and abs(np.dot(np.array(e['end'])-o,n))<1e-7]
        headwidth=sum(e['interior_length_m'] for e in head);ok=bool(np.all(relative[indices]<=tolerance))
        ans=dict(status='FECHO NUMÉRICO — POR VERIFICAR' if ok else 'RESIDUAL EXCEDIDO — POR VERIFICAR',scope=SCOPE,area_m2=region.area,width_requested_m=width_m,length_requested_m=length_m,head_width_m=headwidth,external_wrench=known(external),shell_wrench=known(flows.sum(axis=0)),residual=known(residual),relative_residual=known(relative),max_relative_residual=float(max(relative[indices])),tolerance=tolerance,components_available=[int(i) for i in indices],edges=edges,source_labels=v['included'])
        ans.update(gauss_trace_status='DIAGNÓSTICO — POR VERIFICAR' if trace_complete else 'NÃO AVALIÁVEL',**trace_info)
        if headwidth>EPS:
            if trace_complete:ans['gauss_trace_head_wrench']=known(np.nansum(np.array([[np.nan if v is None else v for v in e['gauss_trace_wrench']] for e in head]),axis=0))
            ans.update(head_Mnn_kNm=sum(e['Mnn_kNm'] for e in head),head_Qn_kN=sum(e['Qn_kN'] for e in head),head_Nnn_kN=sum(e['Nnn_kN'] for e in head),head_Mnt_kNm=sum(e['Mnt_kNm'] for e in head),head_bottom_moment_kNm=sum(e['wood_armer_bottom_kNm'] for e in head),head_top_moment_kNm=sum(e['wood_armer_top_kNm'] for e in head))
        return ans


def flexure_diagnostic(row,materials,d_m,aligned):
    """Pure bending comparison only; never credit local reinforcement automatically."""
    if row.get('status')!='FECHO NUMÉRICO — POR VERIFICAR' or not aligned or row.get('head_width_m',0)<=EPS or set(row.get('components_available',[]))!=set(range(6)):return None
    if not 0<d_m or not isfinite(d_m):return None
    if row.get('width_requested_m',row['head_width_m'])-row['head_width_m']>1e-6:return None
    cp=concrete_properties(materials);b=row['head_width_m']*1000;d=d_m*1000;out={}
    for face in ('bottom','top'):
        m=row['head_'+face+'_moment_kNm']*1e6;k=cp['eta']*cp['fcd']*b
        disc=d*d-2*m/k
        if disc<0:out[face]=None;continue
        a=d-sqrt(disc);x=a/cp['lambda']
        out[face]=m/(cp['fyd']*(d-a/2)) if x<=.45*d else None
    return dict(As_bottom_pure_bending_mm2=out['bottom'],As_top_pure_bending_mm2=out['top'],reference='EC2 §6.1 bloco retangular; Mnn±|Mnt| por troço, apenas eixos alinhados, sem interação N-M, mínimos, amarração, regiões D ou aprovação.')


def export_rows(result):
    for c in result.cases:
        for v in c.horizontal_audit.get('physical_plate_cuts',[]):
            yield dict(caso=c.case,tipo=c.kind,elemento=v['member'],placa_fisica=v['physical_element'],corte=v['id'],**{k:x for k,x in v.get('local_strip',{'status':'NÃO AVALIÁVEL','reason':v.get('reason')}).items() if k!='edges'})


def export_edges(result):
    for c in result.cases:
        for v in c.horizontal_audit.get('physical_plate_cuts',[]):
            for i,e in enumerate(v.get('local_strip',{}).get('edges',[])):
                yield dict(caso=c.case,tipo=c.kind,elemento=v['member'],placa_fisica=v['physical_element'],corte=v['id'],fronteira=i+1,**e)
