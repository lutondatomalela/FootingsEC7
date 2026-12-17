"""Local diagnostics from integrated R03C component output, no archived cuts.
All coordinates are global plan coordinates, common top z=0. Only explicit
control contours are evaluated. No support roles are inferred from node IDs.
"""
from dataclasses import dataclass
import numpy as np
import shapely as s
from shapely.geometry import Point,LineString
from shapely.affinity import translate
from .r03c_control_volume import Applied,ControlVolumes
from .r03c_local_checks import Interface,interface_screen,PunchingField


@dataclass(frozen=True)
class Contour:
    identifier: str
    region: object
    perimeter: object
    d_m: float
    h_m: float
    a_d: float
    resistance_MPa: float


def component_volumes(result,*,elu_only=True):
    m=result['mesh'];rows=result['variants'];indices=np.flatnonzero([not elu_only or v['kind']=='ELU' for v in rows]);cases={c:i for i,c in enumerate(result['cases'])}
    if not len(indices):raise ValueError('No selected variants')
    ix=[cases[rows[i]['case']] for i in indices];acts=[]
    for a in result['source_actions']:
        geom=Point(a.start) if a.end is None else LineString([a.start,a.end]);acts.append(Applied(geom,a.actions[ix]))
    for b in result['beam_geometry']:
        pts=np.asarray(b['face_xy'])+m.origin;v=(pts[1]-pts[0])/b['clear_length'];Q=np.array([[v[0],v[1],0],[-v[1],v[0],0],[0,0,1.]])
        if abs(np.linalg.norm(v)-1)>1e-8:raise ValueError('Invalid beam axis')
        ends=np.asarray([rows[i]['beams'][b['name']] for i in indices]).reshape(len(indices),2,2,3)
        for j,port in enumerate(b['interface']):
            ln=translate(s.from_wkt(port['geometry_wkt']),xoff=m.origin[0],yoff=m.origin[1]);w=(-ends[:,j]@Q).reshape(len(indices),6)
            if abs(ln.length-port['edge_length_m'])>1e-7:raise ValueError('Beam port geometry differs from assembly')
            acts.append(Applied(ln,w,-b['h']/2,tuple(pts[j])))
    u=np.asarray(result['u']).reshape(len(rows),len(m.xy),6)[indices]
    cv=ControlVolumes(m.xy+m.origin,m.faces,m.thickness,u,**result['contact_parameters'],dead_kpa=result['dead_kpa'],factors=[rows[i]['factor'] for i in indices],actions=acts)
    return cv,indices


def screen_contours(result,contours,*,fyd,point_on_cut='reject'):
    cv,ix=component_volumes(result);m=result['mesh'];field=PunchingField(m.xy+m.origin,m.faces,m.thickness,result['stress'][ix]);out={}
    for c in contours:
        if c.identifier in out:raise ValueError('Duplicate contour ID')
        ctr=c.perimeter.centroid;w=cv.integrate(c.region,[ctr.x,ctr.y,-c.h_m/2],point_on_cut=point_on_cut)
        a=field.evaluate(c.region,c.perimeter,d=c.d_m,nominal_h=c.h_m,Fz=w['F'][:,2],Mxy=w['M'][:,:2],resistance=c.resistance_MPa,a_d=c.a_d,fyd=fyd)
        a['variant_indices']=ix;out[c.identifier]=a
    return dict(contours=out,design_eligible=False)


def screen_interfaces(result,*,fyd,fcd,ctt,cover=.05,phi=.032,spacing=.1):
    """All concomitant ELU ends; report feasibility of specified relaxation."""
    out={};cache={}
    for b in result['beam_geometry']:
        cfg=Interface(b['b'],b['h'],fyd,fcd,ctt,cover,phi,spacing)
        for j in (0,1):
            rows=[]
            for i,v in enumerate(result['variants']):
                if v['kind']!='ELU':continue
                w=np.asarray(v['beams'][b['name']]).reshape(2,6)[j].copy()
                if j==0:w*=np.array([-1,1,-1,-1,1,-1])
                key=(cfg,*np.round(w,8))
                if key not in cache:cache[key]=interface_screen(cfg,w)
                rows.append(dict(variant_index=i,**cache[key]))
            if not rows:raise ValueError('Missing ELU interface cases')
            out[(b['name'],'ij'[j])]=dict(states=len(rows),CTT_infeasible=sum(not r['CTT']['feasible'] for r in rows),Fcd_infeasible=sum(not r['Fcd']['feasible'] for r in rows),rows=rows)
    return dict(interfaces=out,design_eligible=False)
