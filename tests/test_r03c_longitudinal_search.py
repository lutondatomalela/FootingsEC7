import numpy as np
import pytest
from shapely.geometry import box,Polygon
from footingsec7.r03c_region_design import Layer,Cut
from footingsec7.r03c_longitudinal_search import seed_cuts,select_longitudinal
from test_r03c_region_design import field,cage,MAT,LIMITS


def test_seed_mesh_independent_and_rectangle_scope():
    p=box(0,0,2,2)
    rows=seed_cuts(p,origin=[0,0],angle_deg=0,d_m=.5,load_geometries=[box(.8,.8,1.2,1.2)])
    assert len(rows)>20 and len({r.identifier for r in rows})==len(rows)
    assert all(0<r.x<2 and 0<=r.lo<r.hi<=2 and r.hi-r.lo<=1 for r in rows)
    with pytest.raises(ValueError):seed_cuts(Polygon([(0,0),(2,0),(0,2)]),origin=[0,0],angle_deg=0,d_m=.5,load_geometries=[])


def kwargs():
    return dict(polygon=box(0,0,2,2),origin=[0,0],angle_deg=0,load_geometries=[],fck=30,fyk=500,asw_by_direction={'X':0,'Y':0},limits=LIMITS,base=[Cut(1,'X',.8,.1,1.9),Cut(2,'Y',.9,.1,1.9)])


def test_search_min_area_common_cuts_and_reject_minimum():
    a=cage();b={k:(Layer(20,125,v[0].depth_mm),) for k,v in a.items()};bad={k:(Layer(8,200,v[0].depth_mm),) for k,v in a.items()}
    r=select_longitudinal({'coarse':field(),'fine':field()},['ELU','ELS_C','ELS_QP'],{'small':a,'big':b,'bad':bad},MAT,**kwargs())
    assert r['selected']=='small' and len(r['cuts'])==2 and not r['design_eligible']
    assert r['candidates']['bad']['status']=='rejected_input'
    assert r['candidates']['small']['max_utilization']<=1
    assert set(r['candidates']['small']['meshes'])=={'coarse','fine'}


def test_rejected_region_cut_and_budget():
    kw=kwargs();kw['base']=[Cut(1,'X',.5,-1,1),Cut(2,'Y',.9,.1,1.9)]
    with pytest.raises(ValueError,match='outside'):select_longitudinal({'m':field()},['ELU','ELS_C','ELS_QP'],{'c':cage()},MAT,**kw)
    with pytest.raises(ValueError,match='budget'):select_longitudinal({'m':field()},['ELU','ELS_C','ELS_QP'],{'c':cage()},MAT,max_cuts=1,**kwargs())


def test_no_selection_when_limits_exceeded():
    kw=kwargs();kw['limits']=dict(LIMITS,wk_QP=1e-9)
    r=select_longitudinal({'m':field()},['ELU','ELS_C','ELS_QP'],{'c':cage()},MAT,**kw)
    assert r['selected'] is None and r['candidates']['c']['status']=='longitudinal_screen_not_demonstrated'


def test_explicit_parent_domain_and_new_seed_generation():
    kw=kwargs();kw['polygon']=box(.2,.2,1.8,1.8)
    kw['base']=[Cut(1,'X',.8,.1,1.9),Cut(2,'Y',.9,.2,1.8)]
    r=select_longitudinal({'m':field()},['ELU','ELS_C','ELS_QP'],{'c':cage()},MAT,seed_support_polygon=box(0,0,2,2),**kw)
    assert r['seed_cuts_outside_region']==1 and r['selected']=='c'
    kw=kwargs();kw['base']=None
    r=select_longitudinal({'m':field()},['ELU','ELS_C','ELS_QP'],{'c':cage()},MAT,**kw)
    assert r['selected']=='c' and len(r['cuts'])>20 and r['seed_cuts_outside_region']==0
