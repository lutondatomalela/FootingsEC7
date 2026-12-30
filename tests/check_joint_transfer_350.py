"""Reproduce the two-end checks with the source directory on PYTHONPATH."""
from math import cos, sin, radians
from random import Random
import numpy as np
from shapely.geometry import box, LineString
from shapely.affinity import rotate
from footingsec7.opensees_3d import Pad3D, build_mesh_3d
from footingsec7.joint_transfer import audit_joint_transfer
from footingsec7.spatial_actions import PointWrench
from footingsec7.joint_d_regions import _geometry


def check():
    rng = Random(350)
    worst = 0.
    for i in range(500):
        angle = rng.uniform(-180, 180)
        b, l, cover = rng.uniform(1, 3), rng.uniform(1, 3), rng.uniform(.03, .08)
        az = (i * 137) % 360
        u = np.array([cos(radians(az)), sin(radians(az)), 0.])
        v = np.cross([0, 0, 1], u)
        rot = np.column_stack((u, v, [0, 0, 1]))
        pads = tuple(Pad3D(name, x, b, l, .6, 16000, rotation_deg=angle+az)
                     for name, x in [('A', 0.), ('B', 5.)])
        mesh = build_mesh_3d(pads, azimuth_deg=az,
                             beam_line_xy=((0., 0.), tuple(5*u[:2])))
        inset = rotate(box(-b/2, -l/2, b/2, l/2), angle).buffer(-cover, join_style=2)
        column = rotate(box(-.15, -.20, .15, .20), angle)
        # A self-equilibrated spatial end pair, expressed in the beam frame.
        f = np.array([37., -19., 41.])
        m = np.array([6., 12., -7.])
        local = np.array([f, m, -f, np.cross([5, 0, 0], f)-m])
        glob = local @ rot.T
        columns = [PointWrench(str(k), tuple(5*k*u+[0, 0, .3]),
                               (8., -3., -200.-100*k), (4., 9., -2.))
                   for k in (0, 1)]
        audit = audit_joint_transfer(mesh, columns, [(500001, local.flatten())],
                                     [(500001, glob.flatten())])
        if len(audit.joints) != 2:
            raise AssertionError(audit)
        for k in (0, 1):
            ray = LineString([(0, 0), ((2*k-1)*6, 0)])
            available = inset.intersection(ray).length - column.bounds[2]
            worst = max(worst, abs(_geometry(mesh, k, .3, .4, cover)[1]-available*1000))
            joint = audit.joints[k]
            np.testing.assert_allclose(joint.pad_joint_force_kN,
                columns[k].force_kN-glob[2*k], atol=1e-10, rtol=0)
            np.testing.assert_allclose(joint.pad_joint_moment_kNm,
                [4.9, 11.4, -2.]-glob[2*k+1], atol=1e-10, rtol=0)
        if i == 0:
            for a in (0, 1):
                bad = glob.copy()
                bad[a, 0] += 1
                try:
                    audit_joint_transfer(mesh, columns, [(500001, local.flatten())],
                                         [(500001, bad.flatten())])
                except ArithmeticError:
                    continue
                raise AssertionError('Inconsistent end action accepted')
    if worst > 1e-8:
        raise AssertionError(worst)
    print('1000 ends, 2 negative controls, max length error (mm):', worst)


if __name__ == '__main__':
    check()
