from types import SimpleNamespace
import numpy as np
import pytest
from shapely.geometry import box
from footingsec7.r03c_design_workflow import regions_from_pads,uniform_candidates,screen_design
from test_r03c_region_design import cage,MAT,LIMITS


def pad(x,B=2,h=.6):return dict(x=x,y=1,B=B,L=2,h=h,angle_deg=0)


def test_partitions_only_change_design():
    p={'P':pad(1)};r=regions_from_pads(p,{'P':{'L':pad(.5,1),'R':pad(1.5,1)}})
    assert set(r)=={'L','R'} and all(v.parent=='P' for v in r.values())
    with pytest.raises(ValueError,match='overlaps'):regions_from_pads(p,{'P':{'L':pad(.5,1.1),'R':pad(1.5,1.1)}})
    with pytest.raises(ValueError,match='thickness'):regions_from_pads(p,{'P':{'L':pad(.5,1,.8),'R':pad(1.5,1)}})


def test_finite_cage_catalogue():
    r=uniform_candidates(600,50,[16,20],[100,150]);assert len(r)==16
    v=r['X16/100_Y20/150'];assert v['X inf'][0].depth_mm==58 and v['Y inf'][0].depth_mm==76
    with pytest.raises(ValueError,match='budget'):uniform_candidates(600,50,[16,20],[100,150],max_candidates=4)


def analysis():
    xy=np.array([[0,0],[2,0],[2,2],[0,2]],float);fs=np.array([[0,1,2],[0,2,3]])
    st=np.broadcast_to([40.,20,5,-100,30,10,20,30],(3,2,3,8)).copy();st[1]*=.6;st[2]*=.5
    mesh=SimpleNamespace(xy=xy,origin=np.zeros(2),faces=fs,thickness=np.array([.6,.6]),polygons={'P':box(0,0,2,2)})
    a=dict(mesh=mesh,stress=st,variants=[dict(case=str(i),kind=k,tag='a',factor=1) for i,k in enumerate(['ELU','ELS_C','ELS_QP'])])
    return dict(design_eligible=False,components=[dict(names=['P'],analysis=a)])


def test_live_design_adapter_and_missing_input():
    a=analysis();r=regions_from_pads({'P':pad(1)});o={'P':dict(candidates={'c':cage()},asw_by_direction={'X':0,'Y':0})}
    kw=dict(material=MAT,fck=30,fyk=500,limits=LIMITS,load_patches={'P':[box(.8,.8,1.2,1.2)]})
    out=screen_design({'m':a},r,o,**kw);assert out['regions']['P']['result']['selected']=='c' and not out['design_eligible']
    assert screen_design({'m':a},r,{},**kw)['regions']['P']['status']=='not_assessed_missing_cage'
    kw['load_patches']={};assert screen_design({'m':a},r,o,**kw)['regions']['P']['status']=='not_assessed_missing_physical_load_patches'
    del a['components'][0]['analysis']['stress']
    with pytest.raises(ValueError,match='recovery'):screen_design({'m':a},r,o,**kw)


def test_explicit_seed_frame_and_historical_offset():
    from footingsec7.r03c_region_design import Cut
    a=analysis();r=regions_from_pads({'P':pad(1)},frames={'P':dict(origin=[.8,1],angle_deg=0)})
    assert r['P'].origin==(.8,1.)
    o={'P':dict(candidates={'c':cage()},asw_by_direction={'X':0,'Y':0},seed=[Cut(1,'X',0,-.8,.8),Cut(2,'Y',0,-.6,1.)])}
    kw=dict(material=MAT,fck=30,fyk=500,limits=LIMITS,load_patches={'P':[box(.8,.8,1.2,1.2)]})
    with pytest.raises(ValueError,match='seed cut frame'):screen_design({'m':a},r,o,**kw)
    o['P']['seed_frame']=dict(origin=[1,1],angle_deg=0)
    with pytest.raises(ValueError,match='seed cut frame'):screen_design({'m':a},r,o,**kw)
    o['P']['seed_frame']=dict(origin=[.8,1],angle_deg=0)
    assert screen_design({'m':a},r,o,**kw)['regions']['P']['result']['selected']=='c'


def test_common_cut_cache_equivalence_across_meshes_and_depths(monkeypatch):
    from footingsec7 import r03c_region_design as design
    a,b=analysis(),analysis()
    b['components'][0]['analysis']['stress']*=1.25
    region=regions_from_pads({'P':pad(1)})
    candidates=uniform_candidates(600,50,[16,20],[100,150])
    options={'P':dict(candidates=candidates,asw_by_direction={'X':100,'Y':0})}
    kw=dict(material=MAT,fck=30,fyk=500,limits=LIMITS,load_patches={'P':[box(.8,.8,1.2,1.2)]})
    calls=[]
    checks=[]
    service=design.service
    def track(*args,**kwargs):
        checks.append(1)
        return service(*args,**kwargs)
    monkeypatch.setattr(design,'service',track)
    collect=design._collect
    def count(*args):
        calls.append(1)
        return collect(*args)
    monkeypatch.setattr(design,'_collect',count)
    def evaluate():
        return screen_design({'a':a,'b':b},region,options,**kw)
    cached=evaluate()
    hits=len(calls)
    cached_checks=len(checks)
    checks.clear()
    calls.clear()
    monkeypatch.setattr(design._CutCache,'add',lambda *args:None)
    baseline=evaluate()
    assert 0<hits<len(calls)
    assert 0<cached_checks<len(checks)
    assert cached==baseline
    assert len(baseline['regions']['P']['result']['candidates'])==16


def test_repeated_levels_reuse_only_identical_component_objects(monkeypatch):
    from copy import deepcopy
    from footingsec7 import r03c_design_workflow as workflow
    a=analysis()
    b=deepcopy(a)
    b['components'][0]['analysis']['stress']*=1.25
    original=workflow.SectionField
    builds=[]
    def record(*args,**kwargs):
        builds.append(1)
        return original(*args,**kwargs)
    monkeypatch.setattr(workflow,'SectionField',record)
    def evaluate(second):
        return screen_design({'m1':a,'m2':second,'m3':b},regions_from_pads({'P':pad(1)}),
            {'P':dict(candidates={'c':cage()},asw_by_direction={'X':0,'Y':0})},
            material=MAT,fck=30,fyk=500,limits=LIMITS,load_patches={'P':[box(.8,.8,1.2,1.2)]})
    shared=evaluate(a)
    assert len(builds)==2
    builds.clear()
    assert shared==evaluate(deepcopy(a))
    assert len(builds)==3
    meshes=shared['regions']['P']['result']['candidates']['c']['meshes']
    assert list(meshes)==['m1','m2','m3']
    assert meshes['m1']==meshes['m2'] and meshes['m1']!=meshes['m3']
