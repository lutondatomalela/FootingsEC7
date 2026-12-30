"""Independent geometrical checks of both beam ends, m to mm."""
import math
from types import SimpleNamespace
from numpy.testing import assert_allclose
from footingsec7.opensees_3d import Pad3D, build_mesh_3d
from footingsec7.joint_d_regions import _geometry, review_joint_d_regions
from footingsec7.data import Materials


def pair(angle, width=1.64, length=1.64):
    pads = tuple(Pad3D(name, x, width, length, .6, 16000, rotation_deg=angle)
                 for name, x in [('A', 0.), ('B', 5.)])
    return build_mesh_3d(pads, beam_line_xy=((0., 0.), (5., 0.)))


def test_cover_normal_to_edge():
    for angle in [0, 45, -45, 90, 135]:
        for end in [0, 1]:
            scale = math.sqrt(2) if angle % 90 else 1.
            assert_allclose(_geometry(pair(angle), end, .4, .4, .05),
                            (620*scale, 570*scale))


def test_inset_changes_governing_edge():
    # Direction cosines .8, .6. B controls before inset, L after.
    mesh = pair(math.degrees(math.atan2(3, 4)), 1.6, 1.21)
    assert_allclose(_geometry(mesh, 0, .4, .4, .05),
        (1000-280, 555/.6-280))


def test_short_diagonal_is_flagged_on_both_pads():
    joints = tuple(SimpleNamespace(pad_index=k, pad_joint_force_kN=(0.,)*3,
                                   pad_joint_moment_kNm=(0.,)*3) for k in range(2))
    audit = SimpleNamespace(status='DIAGNÓSTICO — VERIFICAR', joints=joints)
    reviews = review_joint_d_regions(pair(45), audit, combination='ELU',
        column_sizes_m=[(.4, .4)]*2, cover_m=.05,
        materials=Materials(fck=30, fyk=500), bar_diameter_mm=16.)
    for review in reviews:
        assert 570*math.sqrt(2) < review.lb_screen_mm < 620*math.sqrt(2)-50
        assert review.status.startswith('COMPRIMENTO RETO INSUFICIENTE')


def test_parallel_edge_with_too_little_clearance():
    mesh = pair(0)
    # A narrow pillar leaves the reference line 40 mm from the side.
    from dataclasses import replace
    mesh = replace(mesh, beam_line_xy=((0., .78), (5., .78)))
    for k in (0, 1):
        assert_allclose(_geometry(mesh, k, .4, .04, .05), (620, 0))
