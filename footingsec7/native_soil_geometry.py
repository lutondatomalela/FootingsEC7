"""Physical soil quadrature independent of the structural native T3 mesh.
Clipped polygons are decomposed ONLY for numerical integration. No integration
vertex becomes a structural FE node, nor changes OpenSees connectivity.
"""
import numpy as np
from shapely import constrained_delaunay_triangles
from shapely.geometry import Polygon,Point
from shapely.ops import unary_union
from shapely.strtree import STRtree
from .foundation_network import NetworkError

POLICY='NATIVE_T3_PHYSICAL_SOIL_QUADRATURE_DEV41_1'

def _polygons(g):
    if g.geom_type=='Polygon':return [g] if g.area>0 else []
    if hasattr(g,'geoms'):return [p for a in g.geoms for p in _polygons(a)]
    return []

def physical_soil_quadrature(xy,faces,soil):
    xy=np.asarray(xy,float);faces=[tuple(f) for f in faces]
    if xy.ndim!=2 or xy.shape[1]!=2 or not np.isfinite(xy).all() or not faces or not soil or any(g.geom_type not in ('Polygon','MultiPolygon') or not g.is_valid or g.area<=0 for g in soil):raise NetworkError('Soil quadrature: invalid input.')
    if any(len(f)!=3 or len(set(f))!=3 or any(k<0 or k>=len(xy) for k in f) for f in faces):raise NetworkError('Soil quadrature: T3 connectivity required.')
    soil_union=unary_union(soil);tol=max(1e-8,soil_union.area*1e-8)
    if sum(g.area for g in soil)-soil_union.area>tol:raise NetworkError('Soil quadrature: overlapping soil regions.')
    tree=STRtree(soil);out=[];areas=np.zeros(len(soil));first=np.zeros((len(soil),2));second=np.zeros((len(soil),2,2));by_pad=np.zeros((len(soil),len(xy)));cut=0
    for i,f in enumerate(faces):
        x=xy[list(f)];J=np.column_stack([x[1]-x[0],x[2]-x[0]]);det=np.linalg.det(J)
        if det<=1e-10:raise NetworkError('Soil quadrature: inverted or degenerate T3.')
        inv=np.linalg.inv(J);cell=Polygon(x);support=0.
        for k in tree.query(cell,predicate='intersects'):
            clip=cell.intersection(soil[k]);support+=clip.area
            for piece in _polygons(clip):
                if piece.area<=1e-14:continue
                integ=[piece] if len(piece.exterior.coords)==4 and not piece.interiors else list(constrained_delaunay_triangles(piece).geoms)
                if abs(sum(v.area for v in integ)-piece.area)>max(1e-12,piece.area*1e-9):raise NetworkError('Soil quadrature: lost integration area.')
                for t in integ:
                    if t.area<=1e-14:continue
                    pts=np.asarray(t.exterior.coords[:-1],float)
                    if pts.shape!=(3,2):raise NetworkError('Soil quadrature: nontriangular integration piece.')
                    for v in pts:
                        q=(pts.sum(axis=0)+3*v)/6;weight=t.area/3;uv=inv@(q-x[0]);N=np.r_[1-uv.sum(),uv]
                        if not np.isfinite(N).all() or N.min()<-1e-8 or not soil[k].buffer(1e-9).covers(Point(q)) or np.linalg.norm(N@x-q)>1e-8:raise NetworkError('Soil quadrature: invalid physical point/shape.')
                        out.append((int(k),i,q.tolist(),float(weight),N.tolist()));areas[k]+=weight;first[k]+=q*weight;second[k]+=np.outer(q,q)*weight;by_pad[k,list(f)]+=N*weight
        if 1e-12<support<cell.area-1e-10:cut+=1
    for k,g in enumerate(soil):
        if abs(areas[k]-g.area)>tol or np.max(abs(first[k]-g.area*np.asarray(g.centroid.coords[0])))>max(1e-8,tol) or abs(by_pad[k].sum()-areas[k])>tol or np.max(abs(by_pad[k]@xy-first[k]))>max(1e-8,tol):raise NetworkError('Soil quadrature: physical support coverage/moments not conserved.')
    return out,by_pad,dict(policy=POLICY,areas_m2=areas.tolist(),first_moments_m3=first.tolist(),second_moments_m4=second.tolist(),contact_points=len(out),partially_supported_elements=cut,design_eligible=False)
