import pytest
import numpy as np
from shapely.geometry import Polygon, LineString, Point
from footingsec7.section_nm import nm_capacity
from footingsec7.data import Materials
from footingsec7.oblique_strip_mesh import constrained_quads

BASE=dict(b_mm=1000,h_mm=500,As_top_mm2=1000,As_bottom_mm2=1000,a_top_mm=75,a_bottom_mm=75,materials=Materials(fck=30))

def test_minimum_eccentricity_blocks_uniform_compression_at_capacity():
    p=nm_capacity(**BASE,N_tension_kN=0,M_bottom_kNm=0)
    q=nm_capacity(**BASE,N_tension_kN=p['N_min_kN'],M_bottom_kNm=0,apply_min_eccentricity=True)
    assert q['minimum_eccentricity_mm']==20
    assert q['design_moments_kNm']==pytest.approx([p['N_min_kN']*.02,-p['N_min_kN']*.02])
    assert q['status']=='CANDIDATO DESFAVORÁVEL'

def test_minimum_eccentricity_does_not_replace_larger_moment_or_tension():
    a=nm_capacity(**BASE,N_tension_kN=-200,M_bottom_kNm=-50,apply_min_eccentricity=True)
    assert a['design_moments_kNm']==[-50]
    b=nm_capacity(**BASE,N_tension_kN=100,M_bottom_kNm=0,apply_min_eccentricity=True)
    assert b['design_moments_kNm']==[0] and b['minimum_eccentricity_mm']==0

def test_local_trace_points_conserved_in_oblique_mesh():
    base=Polygon([(-2,-1),(2,-1),(2,1.1),(-2,.9)])
    line=LineString([(-2,-.4),(2,.4)])
    samples=[tuple(line.interpolate(t,normalized=True).coords[0]) for t in (.45,.475,.5,.525,.55)]
    pts,faces,weights,ids=constrained_quads(base,[line],[(0.,.6)],.35,trace_points=samples)
    assert sum(weights.values())==pytest.approx(base.area)
    assert all(any(np.linalg.norm(np.asarray(p)-s)<1e-8 for p in pts) for s in samples)
    assert len(ids)==1

def test_invalid_trace_point_outside_rejected():
    base=Polygon([(-1,-1),(1,-1),(1,1),(-1,1)])
    with pytest.raises(Exception):
        constrained_quads(base,[LineString([(-1,0),(1,0)])],[],.4,trace_points=[(2,0)])

def test_missing_stm_loaded_faces_never_present_as_favorable():
    from footingsec7.d_region_stm import verify_stm,verify_control_volume_stm
    from test_punching_closure217 import truss
    n,ms,loads,_=truss(100,.3,.4)
    r=verify_stm(n,ms,loads,Materials(fck=30))
    assert r['equilibrium_ok'] and r['status'].startswith('POR VERIFICAR')
    d=dict(volume_wrench_6d_local=[0,0,-100,0,0,0],required_boundary_wrench_6d_local=[0,0,100,0,0,0])
    r=verify_control_volume_stm(d,n,ms,{'C':loads['C']},{'A':loads['A'],'B':loads['B']},Materials(fck=30))
    assert r['status'].startswith('POR VERIFICAR')
