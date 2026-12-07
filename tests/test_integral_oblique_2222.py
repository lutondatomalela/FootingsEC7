from dataclasses import replace
import numpy as np
import pytest
from shapely.geometry import Polygon, LineString
from shapely.ops import unary_union
from footingsec7.foundation_network import NetworkPad, NetworkLoad
from footingsec7.network_opensees3d import solve_network_opensees, NetworkSpatialAction
from footingsec7.partition_audit import complementary_plans, review_partitions
from footingsec7.oblique_strip_mesh import plan_oblique


def plan(member='U', name='section', origin=(0.,0.), normal=(0.,1.)):
    return dict(member=member,id=name,origin_global=list(origin),normal_global=list(normal),side=1,strip_width_m=.4,strip_length_m=.4,location='face')


def u_pad():
    return NetworkPad('U',0.,0.,4.,4.,15000.,h=.5,footprint_local=((-2.,-2.),(2.,-2.),(2.,2.),(.75,2.),(.5,-.5),(-.5,-.5),(-.75,2.),(-2.,2.)))


def test_duplicate_integral_stations_only_one_mesh_attempt(monkeypatch):
    import footingsec7.oblique_strip_mesh as m
    real=m.constrained_quads; calls=[]
    def counted(base,boundaries,*args,**kwargs):
        calls.append(len(boundaries));return real(base,boundaries,*args,**kwargs)
    monkeypatch.setattr(m,'constrained_quads',counted)
    p=NetworkPad('U',0.,0.,4.,2.,15000.,footprint_local=((-2.,-1.),(2.,-1.),(2.,1.),(-2.,.8)))
    plans=complementary_plans([plan(name=f'alias{i}',normal=(1.,0.)) for i in range(20)],[p])
    mesh,rows=plan_oblique(p,8,8,[],plans)
    assert mesh is not None and calls==[1]
    assert len(rows)==40 and all(r['status']=='SEGMENTOS RECUPERADOS' for r in rows)
    assert all(r['unrecovered_length_m']<1e-8 for r in rows)


def test_real_disconnected_complementary_partition():
    pytest.importorskip('openseespy.opensees')
    p=u_pad();plans=complementary_plans([plan()],[p]);area=Polygon(p.footprint_local).area
    sources=[NetworkSpatialAction('U','101','ELU','WALL','line',600.,x1=-1.4,y1=-1.5,x2=-1.4,y2=1.5),NetworkSpatialAction('U','101','ELU','WEIGHT','area',area*25*.5)]
    r=solve_network_opensees('U',[p],[],[NetworkLoad('U','101','ELU',600.+area*25*.5,Mx_kNm=area*25*.5*Polygon(p.footprint_local).centroid.y,My_kNm=-840.)],spatial_actions=sources,self_weight_factor=0,nx=8,ny=8,recover_plate_sections=True,allow_independent=True,discrete_strip_plans=plans,conform_local_strips=True)
    c=r.cases[0];assert c.status=='VERIFICAR',c.reason
    rows=c.horizontal_audit['discrete_strip_patches'];assert len(rows)==2
    assert all(v.get('target_geometry_match') for v in rows),[(v['id'],v.get('reason')) for v in rows]
    assert sorted(len(v['patch_components_global_m']) for v in rows)==[1,2]
    reviewed=review_partitions(rows);assert reviewed[0]['status']=='EQUILÍBRIO COMPLEMENTAR — POR VERIFICAR',reviewed
    assert reviewed[0]['max_relative_residual']<1e-7


def test_truncated_partition_rejected():
    p=u_pad();s=plan();s.update(full_partition=True,strip_width_m=.2,strip_length_m=.3)
    mesh,rows=plan_oblique(p,8,8,[],[s]);assert mesh is None
    assert 'completas' in rows[0]['reason'] or 'área física' in rows[0]['reason']
