"""Audit-only registered network to common-top native campaign. SI (m, kN)."""

from collections import defaultdict
import numpy as np
from shapely.geometry import Polygon
from shapely.ops import unary_union
from .network_interfaces import boundary
from .native_perforated_partition import partition_perforated, canonical_shared_regions
from .native_monolithic_regions import mesh_regions
from .native_soil_geometry import physical_soil_quadrature, _polygons as polygons
from .network_continuous_solver import prepare_load_transfer, wrench
from .opensees_runtime import load_opensees
from .native_campaign import run_native_review_batch
from .foundation_network import NetworkError, _validate


def footprints(m):
    by = {p.name: p for p in m["pads"]}
    g = {p.name: Polygon(boundary(p)) for p in m["pads"]}
    hs = {p.name: p.h for p in m["pads"]}
    for b in m["beams"]:
        a = np.array(
            [b.start_x, b.start_y] if b.start_node else [by[b.start].x, by[b.start].y]
        )
        z = np.array([b.end_x, b.end_y] if b.end_node else [by[b.end].x, by[b.end].y])
        d = z - a
        v = np.array([-d[1], d[0]]) / np.linalg.norm(d) * b.b / 2
        g[b.name] = Polygon([a - v, z - v, z + v, a + v])
        hs[b.name] = b.h
    return g, hs


def material_regions(m, strategy="hole_first"):
    g, hs = footprints(m)
    heights = sorted(set(hs.values()), reverse=True)
    covered = None
    regions = []
    he = []
    history = []
    for h in heights:
        group = unary_union([p for k, p in g.items() if hs[k] == h])
        remain = group if covered is None else group.difference(covered)
        for p in polygons(remain):
            parts, hist = partition_perforated(p, strategy=strategy)
            regions += parts
            he.extend([h] * len(parts))
            history.extend(hist)
        covered = group if covered is None else covered.union(group)
    regions, audit = canonical_shared_regions(regions, covered)
    history.append(dict(canonicalization=audit))
    return covered, regions, he, history


def expected_loads(loads):
    groups = defaultdict(dict)
    for r in loads:
        groups[(r.case, r.kind)][r.pad] = [
            r.N_kN,
            r.Mx_kNm,
            r.My_kNm,
            r.Hx_kN,
            r.Hy_kN,
            r.Mz_kNm,
        ]
    return groups


def conditional_extra_weight(xy, faces, thick, pads, weights):
    """Nodal integration of the extra material above the pad volume included
    in the frozen area sources, with constant density and vertical nesting.
    No arbitrary material priority except the explicit nesting hypothesis.
    """
    gamma = {p.gamma_kN_m3 for p in pads}
    if len(gamma) != 1:
        raise ValueError("Different densities not supported")
    cell_weights = np.zeros(len(xy))
    cell_volume = 0.0
    for f, h in zip(faces, thick):
        q = xy[list(f)]
        d = q[1] - q[0]
        e = q[2] - q[0]
        ar = (d[0] * e[1] - d[1] * e[0]) / 2
        if ar <= 0 or h <= 0:
            raise ValueError("Invalid cell")
        cell_volume += ar * h
        cell_weights[list(f)] += ar * h / 3
    pad_volume = sum(float(w.sum()) * p.h for w, p in zip(weights, pads))
    pad_weights = np.asarray([p.h for p in pads]) @ weights
    net = cell_weights - pad_weights
    if min(net) < -1e-8:
        raise ValueError("Conditional volume omits pad material")
    return net * next(iter(gamma)), dict(
        total_volume_m3=cell_volume,
        pad_volume_m3=pad_volume,
        extra_volume_m3=float(net.sum()),
        extra_weight_kN=float(net.sum() * next(iter(gamma))),
        extra_weight_centroid_m=(
            (net @ xy / net.sum()).tolist() if net.sum() > 1e-10 else None
        ),
        scope="Conditional nested vertical volumes; frozen area sources unchanged.",
    )


def top_loads(xy, A, audit, sources, pads):
    heights = {p.name: p.h for p in pads}
    B = A.copy()
    by_source = defaultdict(list)
    for r in audit["source_audit"]:
        h = heights[r["pad"]]
        i = int(r["node"]) - 1
        B[i, 3] += h * r["Hy_kN"]
        B[i, 4] -= h * r["Hx_kN"]
        by_source[r["source_index"]].append(r)
    expected = np.zeros(6)
    rows = []
    pad_map = {p.name: p for p in pads}
    for j, s in enumerate(sources):
        p = pad_map[s.pad]
        h = p.h
        F = np.array([s.Hx_kN, s.Hy_kN, -s.N_kN])
        M = np.array([-s.Mx_kNm + h * s.Hy_kN, s.My_kNm - h * s.Hx_kN, s.Mz_kNm])
        q = (
            np.array([s.x1, s.y1])
            if s.shape == "point"
            else (
                np.array([s.x1 + s.x2, s.y1 + s.y2]) / 2
                if s.shape == "line"
                else np.array(Polygon(boundary(p)).centroid.coords[0])
            )
        )
        w = np.r_[F, M + np.cross(np.r_[q, 0.0], F)]
        expected += w
        observed = np.zeros(6)
        for r in by_source[j]:
            # The same cross product about z=0, without per-node array allocations.
            x, y = r["x_m"], r["y_m"]
            fx, fy, fz = r["Hx_kN"], r["Hy_kN"], -r["N_kN"]
            observed[0] += fx
            observed[1] += fy
            observed[2] += fz
            observed[3] += -r["Mx_kNm"] + (y*fz + h*fy)
            observed[4] += r["My_kNm"] + (-h*fx - x*fz)
            observed[5] += r["Mz_kNm"] + (x*fy - y*fx)
        err = float(max(abs(w - observed)))
        if err > max(1e-6, 1e-8 * max(abs(w))):
            raise ValueError(f"Source top-datum wrench failed {s.source}: {err}")
        rows.append(
            dict(
                source=s.source,
                pad=s.pad,
                base_z_m=-h,
                wrench_top=w.tolist(),
                max_error=err,
            )
        )
    if max(abs(wrench(xy, B) - expected)) > max(1e-6, 1e-8 * max(abs(expected))):
        raise ValueError("Total top wrench not conserved")
    return B, rows


def registered_campaign(
    config, pads, beams, loads, sources, factors, friction, reference, archive, *, case_workers=1, resume_from=None
):
    items = [*pads, *beams]
    if (
        not pads
        or len({p.name for p in items}) != len(items)
        or any(not p.name.strip() for p in items)
    ):
        raise NetworkError("Nomes em falta ou repetidos na união.")
    if friction is None:
        raise NetworkError("Contacto com atrito obrigatório.")
    friction.validate()
    policy = config.get("contact_policy", "auto")
    if policy not in ("auto", "ASDimplex", "Contact3D"):
        raise NetworkError("Política de contacto incompatível com a campanha T3.")
    method = "ASDimplex" if policy == "auto" else policy
    rows = reference["rows"]
    heights = {p.name: p.h for p in pads}
    if (
        not reference["reference_defined"]
        or any(
            not r["source_level_consistent"] or r["h_m"] != heights[r["member"]]
            for r in rows
        )
        or max(r["source_z_max_m"] for r in rows)
        - min(r["source_z_min_m"] for r in rows)
        > 1e-6
    ):
        raise NetworkError("Topo comum incompatível com o cadastro ou cotas em falta.")
    # Check datum on original members before replacing them by physical domains.
    # Area loads already include the factored dead load and hydrostatic uplift.
    groups_to_merge = config.get("merged_plate_groups", [])
    unions = []
    nested = config.get("native_nested_union", False)
    if nested and (not groups_to_merge or friction.by_pad):
        raise NetworkError("União T3 exige grupos e contacto uniforme.")
    if groups_to_merge and not nested:
        from .network_plate_union import merge_physical_pads

        if friction.by_pad:
            raise NetworkError("União de áreas: contacto por sapata exige subdomínios.")
        pads, beams, loads, sources, unions = merge_physical_pads(
            pads,
            beams,
            loads,
            sources,
            groups_to_merge,
            self_weight_factor=0.0,
            continuity_pairs=config.get("continuity_pairs", ()),
            embedded_beam_names=config.get("embedded_beam_names", ()),
        )
        items = [*pads, *beams]
        if len({item.name for item in items}) != len(items):
            raise NetworkError("Nome da união em conflito com outro elemento.")
    _validate(pads, beams, loads, grid=4, allow_single_merged=len(pads) == 1,
              native_nested_groups=groups_to_merge if nested else ())
    first = pads[0]
    if len({(p.Ecm_MPa, p.nu, p.gamma_kN_m3) for p in items}) != 1:
        raise NetworkError("Material ou dimensões incompatíveis.")
    step = config.get("native_triangle_step_m", 0.4)
    limit = config.get("native_max_nodes", 15000)
    steps = config.get("native_steps", 5)
    if (
        type(step) not in (int, float)
        or not np.isfinite(step)
        or step <= 0
        or type(limit) != int
        or not 3 <= limit <= 60000
        or type(steps) != int
        or not 1 <= steps <= 100
    ):
        raise NetworkError("Parâmetros de malha ou incrementos inválidos.")
    groups = expected_loads(loads)
    src = defaultdict(list)
    for s in sources:
        src[s.case, s.kind].append(s)
    if (
        not groups
        or set(groups) != set(factors)
        or set(groups) != set(src)
        or len(loads) != len(groups) * len(pads)
        or any(set(g) != {pad.name for pad in pads} for g in groups.values())
    ):
        raise NetworkError("Combinações incompletas no cadastro.")
    m = dict(pads=pads, beams=beams)
    g, _ = footprints(m)
    soil = [g[p.name] for p in pads]
    if (
        any(not p.is_valid or p.area <= 0 for p in g.values())
        or unary_union(list(g.values())).geom_type != "Polygon"
    ):
        raise NetworkError("União desconexa ou inválida.")
    patches = soil
    if nested:
        from .native_nested import split_soil, original_weights, remove_overlap
        patches, unions = split_soil(pads, soil, groups_to_merge)
    domain, regions, hs, _ = material_regions(m, "angle_first")
    xy, faces, owners, _ = mesh_regions(
        load_opensees(),
        regions,
        step,
        E_MPa=first.Ecm_MPa,
        nu=first.nu,
        height=first.h,
        max_nodes=limit,
        feature_factor=0.25,
    )
    th = np.array(hs)[owners]
    contacts, weights, _ = physical_soil_quadrature(xy, faces, patches)
    W, volume = conditional_extra_weight(xy, faces, th, pads, weights)
    if (
        abs(volume["total_volume_m3"] - sum(h * p.area for h, p in zip(hs, regions)))
        > 1e-7
    ):
        raise NetworkError("Volume da malha incompatível.")
    mesh = dict(
        xy=xy,
        faces=faces,
        cells=[Polygon(xy[list(f)]) for f in faces],
        plates=soil,
        pad_weights=original_weights(xy,faces,soil,patches,weights) if nested else weights,
        free_weights=np.zeros(len(xy)),
    )
    cases = []
    audit = []
    transfer = prepare_load_transfer(mesh, pads)
    for key in sorted(groups):
        A, a = transfer(src[key], groups[key], 0.0)
        B, records = top_loads(xy, A, a, src[key], pads)
        correction = {}
        if nested:
            removed, delta = remove_overlap(pads,soil,patches,mesh['pad_weights'],weights,src[key],xy)
            B[:, 2] += removed - W * factors[key]
            correction['overlap_correction_Fz_Mx_My'] = delta
        else:
            B[:, 2] -= W * factors[key]
        cases.append((*key, B, steps))
        audit.append(
            dict(case=key[0], kind=key[1], sources=records, extra_factor=factors[key], **correction)
        )
    zones = [(p.name, g[p.name], float(np.deg2rad(p.angle_deg))) for p in pads]
    if nested:
        zones = [(p.name,patch,float(np.deg2rad(p.angle_deg))) for p,patch in zip(pads,patches)]
    for b in beams:
        d = np.diff(np.asarray(g[b.name].exterior.coords)[:2], axis=0)[0]
        zones.append((b.name, g[b.name], float(np.arctan2(d[1], d[0]))))
    return run_native_review_batch(
        config.get("name", "Conjunto"),
        xy,
        faces,
        th,
        contacts,
        pads,
        cases,
        friction,
        zones,
        archive,
        contact_method=method, case_workers=case_workers, resume_from=resume_from,
        preparation=dict(
            volume=volume,
            physical_unions=unions,
            reference=reference,
            actions=audit,
            step_m=step,
            design_eligible=False,
        ),
    )
