"""Synthetic comparisons only. Run in a separate process owning the OpenSees domain."""
import numpy as np
import pytest
import scipy.sparse as sp

from footingsec7.r03c_contact import ContactSystem
from footingsec7.r03c_geometry import mesh_component

ops = pytest.importorskip("openseespy.opensees")


@pytest.fixture(autouse=True)
def reset():
    ops.wipe()
    yield
    ops.wipe()


def contact_steps(load, steps=1):
    # The parallel spring stabilizes all three DOFs, including open contact.
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for i in [1, 2]:
        ops.node(i, 0., 0., 0.)
    ops.fix(1, 1, 1, 1)
    ops.uniaxialMaterial("Elastic", 1, 20000.)
    ops.element("zeroLength", 2, 1, 2, "-mat", 1, 1, 1, "-dir", 1, 2, 3)
    ops.element("zeroLengthContact3D", 1, 2, 1, 16000., 10000., .5, 0., 3)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, *load)
    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system("BandGeneral")
    ops.test("NormUnbalance", 1e-8, 40)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1./steps)
    ops.analysis("Static")
    assert ops.analyze(steps) == 0
    u = np.array(ops.nodeDisp(2))
    force = np.array(ops.eleForce(1)[:3])
    ops.integrator("LoadControl", 0.)
    assert ops.analyze(1) == 0
    assert ops.getLoadFactor(1) == pytest.approx(1.)
    return u, force, np.array(ops.nodeDisp(2))


@pytest.mark.parametrize("load,expected", [
    ([90., 120., 200.], [.0045, .006, .01]),
    ([90., 120., -360.], [.003, .004, -.01]),
    ([648., 864., -360.], [.03, .04, -.01]),
])
def test_contact_reference(load, expected):
    system = ContactSystem(sp.eye(3)*20000., [1.], np.eye(3)[:, None, :],
                           [[0., 0., 0.]], kz=16000., kt=10000., mu=.5)
    u, force, repeated = contact_steps(load)
    np.testing.assert_allclose(u, expected, atol=1e-10, rtol=0.)
    np.testing.assert_allclose(system.residual(u, np.array(load)), 0., atol=1e-7)
    # Diagnostic observations, not acceptance thresholds for future releases.
    print("OpenSees", ops.version(), "load", load, "u", u,
          "post-commit force", force, "same load", repeated,
          "R03C residual at repeat", system.residual(repeated, np.array(load)))
    if load[0] == 90.:
        np.testing.assert_allclose(repeated, u, atol=1e-10, rtol=0.)


def test_sliding_repeat_parity():
    u, _, repeated = contact_steps([648., 864., -360.])
    if ops.version() == "3.8.0" and np.allclose(repeated, [.0316, .04213333333333, -.01], rtol=0., atol=1e-10):
        pytest.xfail("Known sliding drift on zero load increment in OpenSees 3.8.0")
    np.testing.assert_allclose(repeated, u, atol=1e-10, rtol=0.)


def shell_mesh_probe():
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    for i, p in enumerate(CORNERS, 1):
        ops.node(i, *p, 0.)
    ops.section("ElasticMembranePlateSection", 1, 32e6, .2, .5, 0.)
    for i in range(1, 5):
        ops.mesh("line", i, 2, i, i%4+1, 0, 6, .25)
    ops.mesh("tri", 5, 4, 1, 2, 3, 4, 0, 6, .25, "ASDShellT3", 1)
    return len(ops.getEleTags())


CORNERS = [(0., 0.), (2., 0.), (2., 1.), (0., 1.)]


@pytest.mark.parametrize("step", [.5, .25])
def test_native_plan_integrals(step):
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    for i, p in enumerate(CORNERS, 1):
        ops.node(i, *p)
    ops.nDMaterial("ElasticIsotropic", 1, 32e6, .2)
    for i in range(1, 5):
        ops.mesh("line", i, 2, i, i%4+1, 0, 2, step)
    ops.mesh("tri", 5, 4, 1, 2, 3, 4, 0, 2, step, "tri31", .5, "PlaneStress", 1)
    triangles = np.array([[ops.nodeCoord(n) for n in ops.eleNodes(e)]
                          for e in ops.getEleTags()])
    pad = dict(x=1., y=.5, B=2., L=1., h=.5, angle_deg=0.)
    mesh = mesh_component({"P": pad}, [["P"]], ["P"], step=step,
                          single_divisions=round(1/step))
    for t in (triangles, mesh.xy[mesh.faces]+mesh.origin):
        area = np.abs(np.linalg.det(t[:, 1:]-t[:, :1]))/2
        assert np.all(area > 0)
        assert area.sum() == pytest.approx(2.)
        np.testing.assert_allclose(area @ t.mean(axis=1), [2., 1.])
        print("step", step, "triangles", len(t), "area", area.sum())


@pytest.mark.parametrize("steps", [1, 2, 4, 8, 16, 32, 64])
def test_load_path(steps):
    for load in ([90., 120., -360.], [648., 864., -360.]):
        ops.wipe()
        u, _, repeated = contact_steps(load, steps)
        assert np.isfinite([u, repeated]).all()
        assert u[2] == pytest.approx(-.01, abs=1e-10)
        if load[0] == 90.:
            np.testing.assert_allclose(u, [.003, .004, -.01], atol=1e-10)
            np.testing.assert_allclose(repeated, u, atol=1e-10)
        else:
            print("sliding mm", steps, np.linalg.norm(u[:2])*1000,
                  np.linalg.norm(repeated[:2])*1000)


def two_panel_mesh(step):
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    for i, p in enumerate(CORNERS+[(1., 0.), (1., 1.)], 1):
        ops.node(i, *p)
    ops.nDMaterial("ElasticIsotropic", 1, 32e6, .2)
    edges = [(1, 5), (5, 6), (6, 4), (4, 1), (5, 2), (2, 3), (3, 6)]
    for i, edge in enumerate(edges, 1):
        ops.mesh("line", i, 2, *edge, 0, 2, step)
    for tag, lines in [(8, [1, 2, 3, 4]), (9, [5, 6, 7, 2])]:
        ops.mesh("tri", tag, 4, *lines, 0, 2, step, "tri31", .5, "PlaneStress", 1)
    ids = ops.getNodeTags()
    idx = {n: i for i, n in enumerate(ids)}
    xy = np.array([ops.nodeCoord(n) for n in ids])
    faces = np.array([[idx[n] for n in ops.eleNodes(e)] for e in ops.getEleTags()])
    return xy, faces


def cantilever(xy, faces):
    # A shared edge must consist of the same node IDs in both panels.
    tri = xy[faces]
    area = np.linalg.det(tri[:, 1:]-tri[:, :1])/2
    assert np.all(area > 0)
    left = tri[:, :, 0].mean(axis=1) < 1.
    assert tri[left, :, 0].max() <= 1.+1e-9
    assert tri[~left, :, 0].min() >= 1.-1e-9
    shared = set(faces[left].flat) & set(faces[~left].flat)
    assert shared == set(np.flatnonzero(np.isclose(xy[:, 0], 1.)))
    assert len(shared) >= 3
    for side in [left, ~left]:
        assert area[side].sum() == pytest.approx(1.)
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    for i, p in enumerate(xy, 1):
        ops.node(i, *p, 0.)
    ops.section("ElasticMembranePlateSection", 1, 32e6, .2, .5, 0.)
    for i, face in enumerate(faces, 1):
        ops.element("ASDShellT3", i, *(face+1).tolist(), 1)
    fixed = np.flatnonzero(np.isclose(xy[:, 0], 0.))
    for i in fixed:
        ops.fix(int(i)+1, *([1]*6))
    tip = np.flatnonzero(np.isclose(xy[:, 0], 2.))
    tip = tip[np.argsort(xy[tip, 1])]
    dy = np.diff(xy[tip, 1])
    weights = (np.r_[dy, 0.]+np.r_[0., dy])/2
    assert weights.sum() == pytest.approx(1.)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    for i, w in zip(tip, weights):
        ops.load(int(i)+1, 0., 0., -100.*float(w), 0., 0., 0.)
    ops.constraints("Plain")
    ops.numberer("RCM")
    ops.system("BandGeneral")
    ops.algorithm("Linear")
    ops.integrator("LoadControl", 1.)
    ops.analysis("Static")
    assert ops.analyze(1) == 0
    ops.reactions()
    reactions = np.array([ops.nodeReaction(int(i)+1) for i in fixed])
    np.testing.assert_allclose(reactions.sum(axis=0)[[2, 4]], [100., -200.],
                               rtol=1e-7, atol=1e-7)
    return -1000*weights @ [ops.nodeDisp(int(i)+1, 3) for i in tip]


@pytest.mark.parametrize("step", [.5, .25, .125, .0625])
def test_shared_interface_shells(step):
    xy, faces = two_panel_mesh(step)
    native = cantilever(xy, faces)
    pads = {k: dict(x=x, y=.5, B=1., L=1., h=.5, angle_deg=0.)
            for k, x in [("A", .5), ("B", 1.5)]}
    ref = mesh_component(pads, [list(pads)], list(pads), step=step)
    original = cantilever(ref.xy+ref.origin, ref.faces)
    assert native > 0 and original > 0
    print("tip mm", step, len(faces), len(ref.faces), native, original,
          "relative difference %", 100*(native/original-1))


if __name__ == "__main__":
    # Separate capability probe: unsupported elements must remain visible.
    ops.wipe()
    try:
        print("ASDShellT3 elements", shell_mesh_probe())
    finally:
        ops.wipe()
