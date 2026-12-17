"""Geometric context of RAW demand footprints, never a singularity exemption."""
from shapely import wkt
from shapely.geometry import Point,Polygon,box
from shapely.ops import unary_union
from .individual_plate_design import member_polygon


def classify_zones(rows,config,entries,project):
    from .report_network_presentation import report_config
    cfg=report_config(config,project);supports=cfg.get('report_supports',{})
    members={m['name']:m for m in config['members']};sources=[]
    for p in supports.get('pillars',[]):
        x,y,b,l=p['x'],p['y'],p['b'],p['l']
        # report_supports coordinates are global, but rectangle orientation is
        # local nominal. Rotate declared support geometry about its own centre.
        from shapely.affinity import rotate
        g=Point(x,y).buffer(b/2,quad_segs=32) if p['shape']=='circular' else rotate(box(x-b/2,y-l/2,x+b/2,y+l/2),members[p['foundation']].get('angle_deg',0),origin=(x,y))
        sources.append((f"Pilar {p['node']}",g))
    for wall in supports.get('walls',[]):sources.append(('Parede '+str(wall.get('source','')),Polygon(wall['points'])))
    for b in config.get('beams',[]):
        for side in ('start','end'):
            name=b[side];node=b.get(side+'_node');m=members[name];p=project.node_coordinates.get(str(node)) if node else None
            if node and not p:continue
            point=Point(p['x'],p['y']) if p else Point(m['x'],m['y'])
            sources.append((f"Extremo {b['name']}:{side}",point))
    shapes={n:member_polygon(m) for n,m in members.items()}
    for r in rows:
        name=r.get('element')
        if name not in members or not r.get('face'):continue
        h=members[name]['h'];nominal=shapes[name]
        for z in r.get('local_zones',[]):
            g=wkt.loads(z['geometry_wkt_global']);near=[dict(source=n,distance_m=g.distance(s)) for n,s in sources if s.is_valid and g.distance(s)<=h+1e-9]
            near.sort(key=lambda t:(t['distance_m'],t['source']));boundary=g.distance(nominal.boundary)
            common=[n for n,s in shapes.items() if n!=name and nominal.intersection(s).area>1e-10 and g.distance(s)<=h+1e-9]
            z['geometry_context']=dict(nearby_sources=near,nominal_boundary_distance_m=boundary,near_nominal_edge=boundary<=h+1e-9,near_common_members=common,reference_h_m=h,source_warnings=supports.get('warnings',[]),scope='Proximidade geométrica de referência h; não prova singularidade, região D ou dispensa de RAW. Orientação e ancoragem reais por verificar.')
    return rows
