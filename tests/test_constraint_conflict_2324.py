from math import tan, radians
import pytest
from shapely.geometry import LineString
from footingsec7.oblique_strip_mesh import crossing_conflict,plan_oblique,MIN_TRIANGLE_ANGLE_DEG
from footingsec7.foundation_network import NetworkPad
from footingsec7.partition_audit import complementary_plans

@pytest.mark.parametrize('angle',[1.1,10.,16.])
def test_acute_crossing_detected(angle):
    a=LineString([(-2.,0.),(2.,0.)]);b=LineString([(-2.,-2*tan(radians(angle))),(2.,2*tan(radians(angle)))])
    result=crossing_conflict(a,b)
    assert result['angle_deg']==pytest.approx(angle)
    assert result['intersection_local_m']==pytest.approx([0.,0.])
    assert result['min_triangle_angle_deg']==pytest.approx(MIN_TRIANGLE_ANGLE_DEG)

@pytest.mark.parametrize('b',[[(0.,-2.),(0.,2.)],[(-2.,.01),(2.,.01)],[(-1.,0.),(1.,0.)],[(3.,-.1),(4.,.1)]])
def test_no_false_conflict(b):
    assert crossing_conflict(LineString([(-2.,0.),(2.,0.)]),LineString(b)) is None


def test_concurrent_conflict_not_refined(monkeypatch):
    import footingsec7.oblique_strip_mesh as m
    real=m.constrained_quads;attempts=[]
    def counted(base,boundaries,*args,**kw):
        attempts.append(len(boundaries));return real(base,boundaries,*args,**kw)
    monkeypatch.setattr(m,'constrained_quads',counted)
    p=NetworkPad('A',0.,0.,4.,4.,15000.,footprint_local=((-2.,-2.),(2.,-2.),(2.,2.),(-2.,1.9)))
    def spec(i,normal):return dict(member='A',id=i,origin_global=[0.,0.],normal_global=normal,side=1,strip_width_m=.4,strip_length_m=.4,location='face')
    plans=complementary_plans([spec('A',[0.,1.]),spec('B',[.03,1.])],[p])
    mesh,rows=plan_oblique(p,8,8,[],plans)
    assert mesh is not None and attempts==[1]
    assert sum(r['status']=='SEGMENTOS RECUPERADOS' for r in rows)==2
    blocked=[r for r in rows if r['status']=='NÃO CONFORMADA']
    assert len(blocked)==2 and all(r['constraint_conflict']['angle_deg']<2 for r in blocked)


def test_station_configs_preserve_reference_and_split_explicitly():
    from footingsec7.station_audit import station_configs
    from copy import deepcopy
    ref=dict(analysis_engine='opensees3d',spatial_load_mode='physical',contact_policy='Contact3D',members=[{'name':'A'},{'name':'B'}],beams=[{'start':'A','end':'B'}],merged_plate_groups=[],friction_contact={'mu':.5,'kt_kN_m3':10000},audit_cut_selection=[dict(member='A',id='face'),dict(member='B',id='d')])
    saved=deepcopy(ref);models=station_configs(ref)
    assert ref==saved and [i for i,c in models]==['E001','E002']
    for n,(i,c) in enumerate(models):
        assert c['audit_cut_selection']==[ref['audit_cut_selection'][n]]
        assert c['members']==ref['members'] and c['beams']==ref['beams'] and c['friction_contact']==ref['friction_contact']
        assert c['contact_policy']=='Contact3D' and c['full_partition_audit'] and not c['auto_mesh_recovery']
    models[0][1]['members'][0]['name']='changed';assert ref==saved

@pytest.mark.parametrize('bad',[{'contact_policy':'auto'},{'audit_cut_selection':[]},{'audit_cut_selection':[dict(member='Z',id='face')]},{'audit_cut_selection':[dict(member='A',id='face')]*2}])
def test_station_configs_invalid(bad):
    from footingsec7.station_audit import station_configs
    from footingsec7.foundation_network import NetworkError
    ref=dict(analysis_engine='opensees3d',spatial_load_mode='physical',contact_policy='Contact3D',members=[{'name':'A'}],audit_cut_selection=[dict(member='A',id='face')])
    with pytest.raises(NetworkError):station_configs({**ref,**bad})
