"""Diagnostic physical fluxes of linear, full-integration planar ASDShellT3.

Source: OpenSees ASDShellT3 documentation and SRC/element/shell/ASDShellT3.cpp
(XI/ETA, Stenberg stabilization). The native stress section output is at
mid-edges 23,31,12; local x is node 1 -> node 2 when -local not supplied.
Reconstruct each side independently. No nodal smoothing, no design approval.
Units kN, m, kNm; global z up, CCW triangle; outward normal n in plane.
"""
from math import isfinite
import numpy as np
from shapely.geometry import Polygon, LineString, Point
from shapely.strtree import STRtree
from .foundation_network import NetworkError
from .network_continuous_sections import shifted

_COMPONENTS=['p11','p22','p12','m11','m22','m12','q1','q2']
# Nodal interpolation from three mid-edge samples: value at node 1 is
# sample31+sample12-sample23, etc. Exact for affine reconstructed fields.
_EXTRAP=np.ones((3,3))-2*np.eye(3)
_GAUSS=np.ones((3,3))*.5-np.eye(3)*.5


def _array(a,shape,label):
    a=np.asarray(a,float)
    if a.shape!=shape or not np.isfinite(a).all():raise NetworkError('Cortes T3: '+label+' inválido.')
    return a


def _unit(a):
    a=_array(a,(2,),'normal');l=np.linalg.norm(a)
    if abs(l-1)>1e-8:raise NetworkError('Cortes T3: normal não unitária.')
    return a


def section_flux(row,n):
    """Global components (Nxx,Nyy,Nxy,Mxx,Myy,Mxy,Qx,Qy).
    Bending couple about spatial axes is ez cross (M @ n), not M @ n.
    """
    a=_array(row,(8,),'resultantes');n=_unit(n)
    f=np.array([[a[0],a[2]],[a[2],a[1]]])@n
    m=np.array([[a[3],a[5]],[a[5],a[4]]])@n
    return np.r_[f,a[6:]@n,-m[1],m[0],0.]


class TriangleSectionField:
    def __init__(self,xy,raw,thickness):
        self.xy=_array(xy,(3,2),'coordenadas');raw=_array(raw,(3,8),'quadratura')
        J=np.column_stack([self.xy[1]-self.xy[0],self.xy[2]-self.xy[0]])
        det=np.linalg.det(J)
        if det<=1e-12 or not isfinite(thickness) or thickness<=0:raise NetworkError('Cortes T3: triângulo não orientado/espessura inválida.')
        self.inv=np.linalg.inv(J);self.area=det/2;self.cell=Polygon(self.xy)
        ux=J[:,0]/np.linalg.norm(J[:,0]);R=np.column_stack([ux,[-ux[1],ux[0]]]);glob=[]
        for a in raw:
            N=R@np.array([[a[0],a[2]],[a[2],a[1]]])@R.T
            M=R@np.array([[a[3],a[5]],[a[5],a[4]]])@R.T
            glob.append([N[0,0],N[1,1],N[0,1],M[0,0],M[1,1],M[0,1],*(R@a[6:])])
        self.raw=np.array(glob);edge=max(np.linalg.norm(self.xy-np.roll(self.xy,1,axis=0),axis=1))
        self.shear_factor=thickness/np.sqrt(thickness**2+.1*edge**2)
        self.effective=self.raw.copy();self.effective[:,6:]*=self.shear_factor
        self.nodal_raw=_EXTRAP@self.raw;self.nodal_effective=_EXTRAP@self.effective

    def value(self,pt,*,effective=True):
        u,v=self.inv@(_array(pt,(2,),'ponto')-self.xy[0]);N=np.array([1-u-v,u,v])
        if N.min()<-1e-7:raise NetworkError('Cortes T3: extrapolação exterior ao elemento.')
        return N@(self.nodal_effective if effective else self.nodal_raw)

    def translation_diagnostic(self,nodal_forces):
        """Compare constant-gradient translational work only, not the drilling
        or MITC rotational contribution. Residual is measured, not suppressed."""
        f=_array(nodal_forces,(3,6),'forças nodais');grad=np.vstack([-self.inv.sum(axis=0),self.inv]);a=self.effective.mean(axis=0)
        pred=self.area*np.column_stack([grad@np.array([[a[0],a[2]],[a[2],a[1]]]),grad@a[6:]])
        delta=pred-f[:,:3]
        return float(np.max(abs(delta))),float(np.max(abs(delta[:,2])))

    def integrate(self,a,b,n,origin,*,effective=True):
        a=_array(a,(2,),'extremo');b=_array(b,(2,),'extremo');n=_unit(n);origin=_array(origin,(2,),'origem');L=np.linalg.norm(b-a)
        if L<=1e-12 or abs((b-a)@n)>1e-8*L:raise NetworkError('Cortes T3: secção não perpendicular à normal.')
        # Two Gauss points integrate affine traction and its quadratic moment.
        out=np.zeros(6)
        for t in ((1-1/np.sqrt(3))/2,(1+1/np.sqrt(3))/2):
            x=a+t*(b-a);w=section_flux(self.value(x,effective=effective),n)
            out+=L/2*np.r_[w[:3],w[3:]+np.cross(np.r_[x-origin,0.],w[:3])]
        return out


class PhysicalCutField:
    def __init__(self,field,thickness):
        if field.get('raw_section_components')!=_COMPONENTS:raise NetworkError('Cortes T3: convenção de quadratura desconhecida.')
        nodes=field['nodes'];nd={v['node']:v['xy'] for v in nodes};elements=field['elements']
        if len(nd)!=len(nodes) or len({e['element'] for e in elements})!=len(elements):raise NetworkError('Cortes T3: identificadores duplicados.')
        self.triangles=[];self.ids=[];self.trans_errors=[]
        for e in elements:
            if 'raw_local_section_resultants' not in e:raise NetworkError('Cortes T3: campos brutos ausentes.')
            try:t=TriangleSectionField([nd[k] for k in e['nodes']],e['raw_local_section_resultants'],thickness)
            except KeyError as exc:raise NetworkError('Cortes T3: nó inexistente.') from exc
            self.triangles.append(t);self.ids.append(e['element']);self.trans_errors.append(t.translation_diagnostic(e['global_nodal_forces']))
        if not self.triangles:raise NetworkError('Cortes T3: campo vazio.')
        self.cells=[t.cell for t in self.triangles];self.tree=STRtree(self.cells)

    def trace(self,a,b,n,origin):
        a=_array(a,(2,),'extremo');b=_array(b,(2,),'extremo');n=_unit(n);origin=_array(origin,(2,),'origem');L=np.linalg.norm(b-a)
        if L<=1e-10 or abs((b-a)@n)>1e-8*L:raise NetworkError('Cortes T3: secção inválida.')
        line=LineString([a,b]);intervals=[];cuts=[0.,1.]
        for i in self.tree.query(line,predicate='intersects'):
            g=self.cells[i].intersection(line);parts=list(g.geoms) if hasattr(g,'geoms') else [g]
            for seg in parts:
                if seg.geom_type!='LineString' or seg.length<=1e-11:continue
                x,y=sorted(line.project(Point(pt),normalized=True) for pt in (seg.coords[0],seg.coords[-1]));intervals.append((x,y,int(i)));cuts.extend((x,y))
        # Merge numerical duplicate stations, but never silently omit a gap.
        stations=[]
        for x in sorted(cuts):
            if not stations or x-stations[-1]>1e-10:stations.append(x)
            else:stations[-1]=(stations[-1]+x)/2
        tot=np.zeros((2,6));raw=np.zeros((2,6));edges=0;segments=[]
        for x,y in zip(stations,stations[1:]):
            if (y-x)*L<=1e-10:continue
            m=(x+y)/2;ii=sorted(set(i for lo,hi,i in intervals if lo-1e-11<=m<=hi+1e-11))
            if len(ii)==1: sides=ii*2
            elif len(ii)==2:
                # Interior coincident edge: preserve the two one-sided traces.
                sides=sorted(ii,key=lambda i:(self.triangles[i].xy.mean(axis=0)-a)@n)
                if not ((self.triangles[sides[0]].xy.mean(axis=0)-a)@n<0<(self.triangles[sides[1]].xy.mean(axis=0)-a)@n):raise NetworkError('Cortes T3: sobreposição de elementos na secção.')
                edges+=1
            else:raise NetworkError('Cortes T3: lacuna ou sobreposição na secção.')
            p=a+x*(b-a);q=a+y*(b-a)
            for j,i in enumerate(sides):
                tot[j]+=self.triangles[i].integrate(p,q,n,origin);raw[j]+=self.triangles[i].integrate(p,q,n,origin,effective=False)
            segments.append(dict(start_m=p.tolist(),end_m=q.tolist(),elements=[self.ids[i] for i in sides]))
        if not segments:raise NetworkError('Cortes T3: secção sem elementos.')
        return dict(length_m=L,origin_m=origin.tolist(),outward_normal=n.tolist(),segments=segments,coincident_edge_segments=edges,inside_wrench=tot[0].tolist(),outside_wrench=tot[1].tolist(),raw_inside_wrench=raw[0].tolist(),raw_outside_wrench=raw[1].tolist(),jump=(tot[1]-tot[0]).tolist(),scope='Fluxo afim descontínuo de casca, Q com estabilização de Stenberg; não é fluxo equilibrado qualificado nem resistência.',design_eligible=False)

    def region(self,ports,origin,physical_external):
        out=[];sumw=np.zeros(6)
        for name,p in ports.items():
            a,b=p['line'].coords;w=self.trace(a,b,p['axis'],p['center']);w['beam']=name;out.append(w);sumw+=shifted(w['inside_wrench'],p['center'],origin)
        ext=_array(physical_external,(6,),'ações exteriores')
        return dict(ports=out,origin_m=list(origin),physical_external=ext.tolist(),trace_wrench=sumw.tolist(),physical_residual=(ext+sumw).tolist(),design_eligible=False)
