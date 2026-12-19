"""Connect live R03C component results to physical design regions and cages.
Explicit load footprints, region partitions and material/ELS assumptions.
Longitudinal screening is deliberately separate from local resistance approval.
"""
from dataclasses import dataclass
from itertools import product
import numpy as np
import shapely as s
from shapely.geometry import Point
from .r03c_quantities import pad_shape
from .r03c_sections import SectionField
from .r03c_region_design import Layer,depth
from .r03c_longitudinal_search import select_longitudinal


@dataclass(frozen=True)
class Region:
    name: str
    parent: str
    polygon: object
    origin: tuple
    angle_deg: float
    h_m: float


def regions_from_pads(pads,partitions=None,*,frames=None):
    """Partitions map physical parent -> {child ID: explicit pad geometry}.
    Partition boundaries affect design only, never the physical FE geometry.
    """
    partitions={} if partitions is None else partitions
    frames={} if frames is None else frames
    if not pads or not set(partitions)<=set(pads):raise ValueError('Unknown partition parent')
    out={}
    for parent,p in pads.items():
        physical=pad_shape(p);children=partitions.get(parent,{parent:p})
        if not children:raise ValueError('Empty design partition')
        polys=[]
        for name,c in children.items():
            if not isinstance(name,str) or not name or name in out or (name in pads and name!=parent):raise ValueError('Duplicate design region')
            g=pad_shape(c);h=float(c['h']);angle=float(c['angle_deg'])
            if not np.isfinite(h) or h<=0 or abs(h-float(p['h']))>1e-9:raise ValueError('Partition changes physical thickness')
            origin=(float(c['x']),float(c['y']))
            if name in frames:
                frame=frames[name];origin=tuple(map(float,frame['origin']));a=float(frame['angle_deg'])
                if len(origin)!=2 or not np.isfinite([*origin,a]).all() or abs((a-angle+180)%360-180)>1e-8 or not g.buffer(1e-6).covers(Point(origin)):raise ValueError('Invalid explicit physical design frame')
                angle=a
            polys.append(g);out[name]=Region(name,parent,g,origin,angle,h)
        union=s.union_all(polys)
        if abs(sum(x.area for x in polys)-union.area)>1e-6 or physical.symmetric_difference(union).area>1e-6:raise ValueError('Partition overlaps or does not cover physical parent')
    if not set(frames)<=set(out):raise ValueError('Unknown design frame')
    return out


def uniform_candidates(h_mm,cover_mm,diameters,spacings,*,max_candidates=500):
    """Finite symmetric, single-layer X/Y catalogue; orthogonal layers touch.
    Not a claim of full detailing compatibility or global reinforcement optimum.
    Explicit multi-layer candidates can be added by caller.
    """
    dia=tuple(sorted(set(diameters)));sp=tuple(sorted(set(spacings)))
    if (not dia or not sp or not np.isfinite([h_mm,cover_mm,*dia,*sp]).all() or min(h_mm,cover_mm,*dia)<=0
            or min(sp)<100 or type(max_candidates)!=int or max_candidates<=0):raise ValueError('Invalid cage catalogue')
    pairs=list(product(dia,sp))
    if len(pairs)**2>max_candidates:raise ValueError('Cage catalogue budget exceeded; restrict choices explicitly')
    out={}
    for (px,sx),(py,sy) in product(pairs,repeat=2):
        x=Layer(px,sx,cover_mm+px/2);y=Layer(py,sy,cover_mm+px+py/2)
        c={'X inf':(x,),'X sup':(x,),'Y inf':(y,),'Y sup':(y,)}
        try:depth(c,h_mm)
        except ValueError:continue
        out[f'X{px:g}/{sx:g}_Y{py:g}/{sy:g}']=c
    if not out:raise ValueError('No nominally admissible cage in catalogue')
    return out


def screen_design(analyses,regions,options,*,material,fck,fyk,limits,load_patches,progress=None):
    """All mesh levels share the exact variant catalogue. Each result must be
    an analyze_project record with recovered shell fields, not envelope inputs.
    options[region] supplies candidates, asw_by_direction and optional seed cuts.
    load_patches maps physical parent ID -> explicitly classified polygons.
    Missing cages or support patches remain visible, never become OK.
    """
    if not analyses or not regions or not set(options)<=set(regions):raise ValueError('Invalid design workflow inputs')
    maps={};reference=None
    for label,a in analyses.items():
        if a.get('design_eligible') is not False:raise ValueError('Unexpected analysis provenance')
        by_parent={};catalogue=None
        for component in a['components']:
            r=component['analysis'];names=tuple(component['names']);v=tuple((x['case'],x['kind'],x['tag'],x['factor']) for x in r['variants'])
            if not v or (catalogue is not None and v!=catalogue):raise ValueError('Inconsistent component variants')
            catalogue=v
            if 'stress' not in r:raise ValueError('Fresh shell recovery required for every component')
            for n in names:
                if n in by_parent:raise ValueError('Duplicate physical parent')
                by_parent[n]=(r,names)
        if reference is None:reference=catalogue
        if catalogue!=reference or not {r.parent for r in regions.values()}<=set(by_parent):raise ValueError('Mesh-level catalogue or region coverage differs')
        maps[label]=by_parent
    classes=[v[1] for v in reference];out={}
    for index,(name,region) in enumerate(regions.items()):
        if name not in options or not options[name].get('candidates'):
            out[name]=dict(status='not_assessed_missing_cage',parent=region.parent)
        else:
            o=options[name];fields={};component_names=None
            if o.get('seed') is not None:
                fr=o.get('seed_frame')
                if fr is None or np.asarray(fr['origin']).shape!=(2,) or not np.allclose(fr['origin'],region.origin,rtol=0,atol=1e-9) or abs(float(fr['angle_deg'])-region.angle_deg)>1e-9:raise ValueError('Explicit seed cut frame must match region frame')
            # Scope is one design region: axes, origin and nominal thickness are fixed.
            # Only the very same analysis object may share the field and its cut cache.
            by_analysis={}
            for label,mapping in maps.items():
                a,names=mapping[region.parent];mesh=a['mesh']
                if component_names is not None and set(names)!=set(component_names):raise ValueError('Physical component changes across meshes')
                component_names=names
                if region.polygon.difference(s.affinity.translate(mesh.polygons[region.parent],xoff=mesh.origin[0],yoff=mesh.origin[1]).buffer(1e-6)).area>1e-7:raise ValueError('Design region outside physical mesh parent')
                if id(a) not in by_analysis:
                    by_analysis[id(a)]=SectionField(mesh.xy+mesh.origin,mesh.faces,mesh.thickness,
                        a['stress'],origin=region.origin,angle_deg=region.angle_deg,nominal_h=region.h_m)
                fields[label]=by_analysis[id(a)]
            if any(n not in load_patches or not load_patches[n] for n in component_names):
                out[name]=dict(status='not_assessed_missing_physical_load_patches',parent=region.parent)
            else:
                loads=[g for n in component_names for g in load_patches[n]]
                if any(g.geom_type not in ('Polygon','MultiPolygon') or not g.is_valid or g.is_empty for g in loads):raise ValueError('Invalid physical load footprint')
                r=select_longitudinal(fields,classes,o['candidates'],material,polygon=region.polygon,origin=region.origin,angle_deg=region.angle_deg,load_geometries=loads,fck=fck,fyk=fyk,asw_by_direction=o['asw_by_direction'],limits=limits,base=o.get('seed'),seed_support_polygon=o.get('seed_support_polygon'),max_cuts=o.get('max_cuts',100000))
                out[name]=dict(status='screening_only' if r['selected'] is not None else 'not_demonstrated',parent=region.parent,result=r)
        if progress is not None:progress(index+1,len(regions))
    return dict(regions=out,variant_catalogue=reference,local_resistance_qualified=False,design_eligible=False)
