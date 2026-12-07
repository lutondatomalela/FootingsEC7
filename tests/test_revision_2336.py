from math import cos, radians, sin
import numpy as np
import pytest
from shapely.geometry import LineString, box
from footingsec7.beam_continuous_joint import bar_transfer_envelope
from footingsec7.oblique_strip_mesh import constrained_quads


def transfer(angle, a, b):
    paths = [dict(bar_A=1, bar_B=1, area_mm2=1000., turn_deg=angle)]
    states = [dict(case='U1', lo_A=[a], hi_A=[a], lo_B=[b], hi_B=[b])]
    return bar_transfer_envelope(paths, states, ['U1'])['bars'][0]


@pytest.mark.parametrize('angle', [-18., 0., 18.])
@pytest.mark.parametrize('forces', [(100., 100.), (20., -80.)])
def test_projection_matches_direct_vector_sum(angle, forces):
    a,b = forces
    theta = radians(angle)
    expected = np.array([b*cos(theta)-a, b*sin(theta)])
    half = theta/2
    axes = np.array([[cos(half),sin(half)],[-sin(half),cos(half)]])
    result = transfer(angle,a,b)
    for name,value in zip(('longitudinal','normal'), axes@expected):
        assert result[name]['min_kN'] == pytest.approx(value)
        assert result[name]['max_kN'] == pytest.approx(value)


def test_load_cases_are_not_mixed():
    paths = [dict(bar_A=1,bar_B=1,area_mm2=1000.,turn_deg=0.)]
    states = [dict(case=name,lo_A=[v],hi_A=[v+1],lo_B=[v],hi_B=[v+2])
              for name,v in [('U1',20),('U2',90)]]
    result = bar_transfer_envelope(paths,states,['U1','U2'])
    assert result['bars'][0]['longitudinal']['max_kN'] == 2.
    with pytest.raises(ValueError):
        bar_transfer_envelope(paths,states,['U1'])


def test_clustered_trace_recovers_cut_under_fixed_budget():
    base = box(0,0,8,2)
    cut = LineString([(0,.13),(8,.13)])
    trace = [(float(x),.13) for x in np.linspace(.6,.86,17)]
    nodes, faces, weights, _ = constrained_quads(base,[cut],[],.65,
                                                  trace_points=trace,max_points=500)
    assert sum(weights.values()) == pytest.approx(base.area)
    assert faces and all(any(np.linalg.norm(node-p)<1e-8 for node in nodes) for p in trace)


def test_equivalent_rectangular_section_at_inclined_beam():
    from footingsec7.joint_pad_wrench import rectangular_port_forces
    centre = [7.,-4.]
    actions = [13.,-23.,45.,67.,-78.,89.]
    port = rectangular_port_forces(centre,[3.,4.],.4,.65,actions)
    points = np.array(port['xyz_m'])-np.r_[centre,0.]
    forces = np.array(port['forces_kN'])
    assert points@np.array([.6,.8,0.]) == pytest.approx(np.zeros(4))
    assert forces.sum(axis=0) == pytest.approx(actions[:3])
    assert np.cross(points,forces).sum(axis=0) == pytest.approx(actions[3:])
    with pytest.raises(ValueError):
        rectangular_port_forces(centre,[0.,0.],.4,.65,actions)
