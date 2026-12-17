"""Geometry and distributed transfers of the R03C reference (SI).
Common top; physical plates distinct from design partitions. A beam spans
between physical faces, with no soil springs below the clear span.
No automatic geometry resizing or structural qualification.
"""
from dataclasses import dataclass
from math import ceil
import numpy as np
import shapely as s
from shapely.geometry import Point, LineString, box, Polygon
from shapely.affinity import rotate, translate


@dataclass
class Mesh:
    xy: np.ndarray
    faces: np.ndarray
    area: np.ndarray
    thickness: np.ndarray
    origin: np.ndarray
    polygons: dict


def footprint(p):
    x,y,B,L,h,a = [float(p[k]) for k in ('x','y','B','L','h','angle_deg')]
    if not np.isfinite([x,y,B,L,h,a]).all() or min(B,L,h)<=0:
        raise ValueError('Invalid physical plate geometry')
    return rotate(box(x-B/2,y-L/2,x+B/2,y+L/2),a,origin=(x,y))


def group_plates(names, joins):
    names=list(names)
    if not names or len(set(names))!=len(names): raise ValueError('Invalid plate IDs')
    groups=[{n} for n in names]
    for join in joins:
        g=set(join)
        if not g or not g<=set(names): raise ValueError('Unknown plate in join')
        g.update(*[v for v in groups if v&g]);groups=[v for v in groups if not v&g]+[g]
    return [sorted(g,key=names.index) for g in groups]


def mesh_component(pads, plate_groups, names, *, step, refinement=None, single_divisions=12, grid_shift=(0.,0.)):
    """Generate the same clipped-cell, conforming T3 geometry as the reference.

    refinement: optional global plan polygon; intersected background cells are
    subdivided once in both directions. Single rectangular plates use a fixed
    structured grid by default (12x12). All plate groups must be explicit.
    """
    names=list(names);pnames=set(pads);flat=[n for g in plate_groups for n in g]
    if (not names or not set(names)<=pnames or len(set(names))!=len(names)
            or set(flat)!=pnames or len(flat)!=len(pnames) or any(not g for g in plate_groups)
            or not np.isfinite(step) or step<=0 or type(single_divisions)!=int or single_divisions<1
            or np.asarray(grid_shift).shape!=(2,) or not np.isfinite(grid_shift).all()):
        raise ValueError('Invalid mesh configuration')
    if refinement is not None and (refinement.is_empty or not refinement.is_valid or refinement.area<=0):
        raise ValueError('Invalid refinement region')
    shapes={n:footprint(pads[n]) for n in names}
    origin=np.mean([[pads[n]['x'],pads[n]['y']] for n in names],axis=0)
    coords=[];faces=[];areas=[];heights=[];polys={};offset=0
    for g in plate_groups:
        if not set(g)&set(names):continue
        if not set(g)<=set(names):raise ValueError('Partial monolithic group')
        local=np.mean([[pads[n]['x'],pads[n]['y']] for n in g],axis=0)
        pp={n:translate(shapes[n],xoff=-local[0],yoff=-local[1]) for n in g}
        used=s.union_all(list(pp.values()));remaining=used;regions=[]
        if used.geom_type!='Polygon':raise ValueError('Disconnected monolithic group')
        for h in sorted({pads[n]['h'] for n in g},reverse=True):
            layer=s.union_all([pp[n] for n in g if pads[n]['h']==h])
            regions.append((remaining.intersection(layer),h));remaining=remaining.difference(layer)
        if remaining.area>=1e-8:raise ValueError('Thickness partition incomplete')
        ix={};tris=[];hs=[]
        def add(t,h):
            a=np.round(np.asarray(t,float),8);v=a[1]-a[0];w=a[2]-a[0];z=v[0]*w[1]-v[1]*w[0]
            if abs(z)<1e-12:return
            if z<0:a=a[[0,2,1]]
            ids=[ix.setdefault(tuple(np.round(v,9)),len(ix)) for v in a]
            if len(set(ids))!=3:raise ValueError('Collapsed triangle')
            tris.append(ids);hs.append(h)
        if len(g)==1:
            p=pads[g[0]];t=np.deg2rad(p['angle_deg']);R=np.array([[np.cos(t),np.sin(t)],[-np.sin(t),np.cos(t)]])
            m=single_divisions+1;xy=np.array([(x,y) for x in np.linspace(-p['B']/2,p['B']/2,m) for y in np.linspace(-p['L']/2,p['L']/2,m)])@R
            for i in range(m-1):
                for j in range(m-1):
                    a=i*m+j;b=a+m;add(xy[[a,b,b+1]],p['h']);add(xy[[a,b+1,a+1]],p['h'])
        else:
            x,y,X,Y=used.bounds;xs=np.linspace(x,X,ceil((X-x)/step)+1);ys=np.linspace(y,Y,ceil((Y-y)/step)+1)
            xs[1:-1]-=grid_shift[0];ys[1:-1]-=grid_shift[1]
            if np.any(np.diff(xs)<=0) or np.any(np.diff(ys)<=0):raise ValueError('Grid shift inverts cells')
            target=None if refinement is None else translate(refinement,xoff=-local[0],yoff=-local[1]);pieces=[]
            for a,b in zip(xs,xs[1:]):
                for c,d in zip(ys,ys[1:]):
                    cell=box(a,c,b,d)
                    sub=[box(x0,y0,x1,y1) for x0,x1 in [(a,(a+b)/2),((a+b)/2,b)] for y0,y1 in [(c,(c+d)/2),((c+d)/2,d)]] if target is not None and cell.intersects(target) else [cell]
                    for subcell in sub:
                        clipped=used.intersection(subcell)
                        if clipped.area<1e-12:continue
                        for region,h in reversed(regions):
                            for poly in s.get_parts(clipped.intersection(region)):
                                if poly.geom_type=='Polygon' and poly.area>=1e-12:pieces.append(s.set_precision(poly,1e-8))
            lines=s.get_parts(s.union_all([v.boundary for v in pieces],grid_size=1e-8))
            for poly in s.get_parts(s.polygonize(lines)):
                if poly.area<1e-12 or not used.buffer(1e-8).covers(poly.representative_point()):continue
                h=next(h for region,h in regions if region.buffer(1e-8).covers(poly.representative_point()))
                for tr in s.get_parts(s.constrained_delaunay_triangles(poly)):add(np.asarray(tr.exterior.coords)[:3],h)
        xy=np.array(list(ix));fs=np.array(tris);ar=s.area(s.polygons(xy[fs]))
        if abs(ar.sum()-used.area)>=1e-6:raise ValueError('Mesh area not conserved')
        edges=np.sort(np.vstack([fs[:,[0,1]],fs[:,[1,2]],fs[:,[2,0]]]),axis=1);edges,cnt=np.unique(edges,axis=0,return_counts=True)
        bd=s.linestrings(xy[edges[cnt==1]])
        if cnt.max()!=2 or abs(s.length(bd).sum()-used.boundary.length)>=1e-5 or any(ed.difference(used.boundary.buffer(1e-6)).length>1e-6 for ed in bd):
            raise ValueError('Nonconforming plate mesh')
        delta=local-origin;coords.append(xy+delta);faces.append(fs+offset);areas.append(ar);heights.append(np.array(hs));offset+=len(xy)
        polys.update({n:translate(v,xoff=delta[0],yoff=delta[1]) for n,v in pp.items()})
    xy=np.vstack(coords);fs=np.vstack(faces);ar=np.concatenate(areas)
    if abs(ar.sum()-s.union_all(list(polys.values())).area)>=1e-6:raise ValueError('Overlapping separate plate groups')
    return Mesh(xy,fs,ar,np.concatenate(heights),origin,polys)


class Transfer:
    def __init__(self, mesh):
        self.mesh=mesh;self.xy=mesh.xy;self.fs=mesh.faces;self.N=len(self.xy)
        self.tri=self.xy[self.fs];self.cells=s.polygons(self.tri);self.tree=s.STRtree(self.cells)
        self.inv=np.linalg.inv(np.transpose(self.tri[:,1:]-self.tri[:,:1],(0,2,1)))
        self.used=s.union_all(list(mesh.polygons.values()))

    def basis(self,pt):
        pt=np.asarray(pt,float);q=Point(pt);cand=self.tree.query(q.buffer(2e-7),predicate='intersects')
        if not len(cand):raise ValueError('Action or interface outside mesh')
        k=min(cand,key=lambda j:self.cells[j].distance(q));r,t=self.inv[k]@(pt-self.tri[k,0]);w=np.array([1-r-t,r,t])
        if w.min()<=-1e-5:raise ValueError('Invalid interpolation weights')
        return self.fs[k],w

    def intervals(self,ln):
        ts=[0.,1.]
        for k in self.tree.query(ln,predicate='intersects'):
            for q in s.get_coordinates(self.cells[k].intersection(ln)):ts.append(ln.project(Point(q),normalized=True))
        ts=np.unique(np.round(ts,12))
        return [(l,r) for l,r in zip(ts,ts[1:]) if r-l>=1e-10]

    def weights(self,a,b=None):
        a=np.asarray(a,float)-self.mesh.origin
        if b is None:return self.basis(a)
        b=np.asarray(b,float)-self.mesh.origin;ln=LineString([a,b]);W=np.zeros(self.N)
        if ln.length<=1e-10 or ln.difference(self.used.buffer(1e-7)).length>1e-7:raise ValueError('Invalid line action')
        for l,r in self.intervals(ln):
            I,V=self.basis(a+(b-a)*((r+l)/2));W[I]+=V*(r-l)
        I=np.flatnonzero(abs(W)>1e-14);V=W[I]
        if abs(V.sum()-1)>=1e-8 or np.linalg.norm(V@self.xy[I]-(a+b)/2)>=1e-7:raise ValueError('Line action not conserved')
        return I,V

    def beam(self, start, end, axis_xy, *, b, h):
        """Return local clear-span endpoints and 6x6 interface blocks for assembly."""
        points=np.asarray(axis_xy,float)-self.mesh.origin
        if (start==end or start not in self.mesh.polygons or end not in self.mesh.polygons or points.shape!=(2,2)
                or not np.isfinite(np.r_[points.ravel(),b,h]).all() or min(b,h)<=0):raise ValueError('Invalid beam input')
        line=LineString(points);L0=line.length
        if L0<=1e-8:raise ValueError('Coincident beam axes')
        v=(points[1]-points[0])/L0;pp=self.mesh.polygons
        ts=[[line.project(Point(q)) for q in s.get_coordinates(line.intersection(pp[n]))] for n in (start,end)]
        if not all(ts):raise ValueError('Beam axis misses support')
        t0,t1=max(ts[0]),min(ts[1]);L=t1-t0;ends=np.array([points[0]+v*t0,points[0]+v*t1]);seg=LineString(ends)
        if L<=1e-6 or seg.intersection(self.used).length>=1e-6:raise ValueError('Clear beam span intersects plate')
        interface=[]
        for n,pt in zip((start,end),ends):
            vper=np.array([-v[1],v[0]]);ex=b*2;strip=Polygon([pt+u*v+t*vper for u,t in [(-ex,-b/2),(ex,-b/2),(ex,b/2),(-ex,b/2)]])
            geom=pp[n].boundary.intersection(strip);ls=[z for z in s.get_parts(geom) if z.geom_type=='LineString' and z.length>1e-10]
            active=[z for z in ls if z.distance(Point(pt))<1e-6]
            while True:
                more=[z for z in ls if not any(z.equals(k) for k in active) and any(z.distance(k)<1e-7 for k in active)]
                if not more:break
                active+=more
            edge_length=sum(z.length for z in active);blocks={};total=0.
            if edge_length<=.5*b:raise ValueError('Insufficient beam interface width')
            for ln in active:
                for l,r in self.intervals(ln):
                    for eta in (.5-.5/np.sqrt(3),.5+.5/np.sqrt(3)):
                        qp=np.array(ln.interpolate(l+(r-l)*eta,normalized=True).coords[0]);I,W=self.basis(qp);weight=ln.length*(r-l)/edge_length/2;rv=np.r_[pt-qp,-h/2];B=np.eye(6);B[:3,3:]=[[0,rv[2],-rv[1]],[-rv[2],0,rv[0]],[rv[1],-rv[0],0]]
                        for node,ww in zip(I,W):blocks[node]=blocks.get(node,np.zeros((6,6)))+weight*ww*B
                        total+=weight
            if abs(total-1)>=1e-8:raise ValueError('Incomplete interface quadrature')
            for j in range(6):
                uu=np.zeros((self.N,6));uu[:,j]=1.;target=np.eye(6)[:,j].copy()
                if j>=3:
                    th=np.eye(3)[j-3];uu[:,:3]=np.cross(th,np.c_[self.xy,np.zeros(self.N)]);target[:3]=np.cross(th,np.r_[pt,-h/2])
                if np.max(abs(sum(B@uu[node] for node,B in blocks.items())-target))>=1e-7:raise ValueError('Interface rigid mode not preserved')
            interface.append(dict(edge_length_m=edge_length,geometry_wkt=s.union_all(active).wkt,blocks=[dict(node=int(node),B=B.tolist()) for node,B in blocks.items()]))
        return dict(start=start,end=end,b=b,h=h,axis_length=L0,clear_length=L,face_xy=ends.tolist(),interface=interface)
