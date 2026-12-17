"""Mesh-independent geometric control regions; area-weighted means/P99/RAW.
The regions are methodological diagnostics, never design strips or proof of
singularity. Both meshes must cover precisely the same physical polygon.
"""
from math import fsum,radians
import numpy as np
from shapely.geometry import Polygon,box
from shapely.affinity import rotate,translate
from .individual_plate_design import FACES,FIELDS,local_resultants,wood_armer_shell,spatial_stats


def control_regions(zone,member,n=3):
    if type(n) is not int or n<1 or n>20:raise ValueError('Divisões inválidas.')
    if member['name'] not in zone['members']:raise ValueError('Zona sem membro.')
    a=member.get('angle_deg',0.);x,y=member['x'],member['y'];local=rotate(translate(zone['geometry'],-x,-y),-a,origin=(0,0));xmin,ymin,xmax,ymax=local.bounds
    regions=[]
    for i in range(n):
        for j in range(n):
            g=local.intersection(box(xmin+(xmax-xmin)*i/n,ymin+(ymax-ymin)*j/n,xmin+(xmax-xmin)*(i+1)/n,ymin+(ymax-ymin)*(j+1)/n))
            if g.area>1e-10:regions.append((f'{i+1}:{j+1}',translate(rotate(g,a,origin=(0,0)),x,y)))
    if abs(fsum(g.area for _,g in regions)-zone['geometry'].area)>max(1e-8,1e-8*zone['geometry'].area):raise ValueError('Sub-regiões não conservam área.')
    return regions


def region_statistics(rows,regions,member,physical):
    if len({r['element'] for r in rows})!=len(rows) or any(r['pad']!=physical for r in rows):raise ValueError('Propriedade/tag do campo inválida.')
    a=radians(member.get('angle_deg',0.));data=[]
    for e in rows:
        g=Polygon(e['corners']);v=local_resultants([e[k] for k in FIELDS],a);wa=wood_armer_shell(*v[3:6]);gp=e['global_gauss']
        weights=np.asarray(e['gauss_area_weights_m2'],float);gp=np.asarray(gp,float)
        if (not g.is_valid or g.area<=0 or not np.isclose(g.area,e['area_m2'],rtol=1e-8,atol=1e-9) or gp.shape!=(4,8) or weights.shape!=(4,) or not np.isfinite(gp).all() or not np.isfinite(weights).all() or np.any(weights<=0) or not np.isclose(weights.sum(),g.area,rtol=1e-8,atol=1e-9) or not np.allclose(np.average(gp,axis=0,weights=weights),[e[k] for k in FIELDS],rtol=1e-9,atol=1e-8)):raise ValueError('Campo geométrico ou Gauss inválido.')
        gpwa=[wood_armer_shell(*local_resultants(p,a)[3:6]) for p in gp.tolist()]
        data.append((e['element'],g,wa,[max(p[i] for p in gpwa) for i in range(4)],v))
    out=[]
    for rid,g in regions:
        clip=[(t,p.intersection(g).area,w,gp,v) for t,p,w,gp,v in data if p.intersects(g)];clip=[r for r in clip if r[1]>1e-10];area=fsum(r[1] for r in clip)
        if abs(area-g.area)>max(1e-8,1e-7*g.area):raise ValueError('Sub-região sem cobertura integral.')
        for i,face in enumerate(FACES):
            s=spatial_stats([(r[2][i],r[1],r[0]) for r in clip]);out.append(dict(region=rid,face=face,area_m2=area,mean=fsum(r[2][i]*r[1] for r in clip)/area,gauss_raw=max(r[3][i] for r in clip),direct_mean=fsum(r[4][3+i//2]*r[1] for r in clip)/area,**{k:v for k,v in s.items() if k!='area_m2'}))
    return out
