"""Private archive screening. Only homogeneous zones, never execution approval."""

from dataclasses import asdict
from pathlib import Path
import numpy as np
import shapely
from .native_campaign import replay_native_review, _read
from .native_postprocess import zone_plan, rotate_resultants
from .native_review import NativeReviewCampaign
from .native_section_screen import individual_layout
from .response_checkpoint import code_digest


def _point(values, within, raw, ids):
    values = np.asarray(values)
    finite = np.isfinite(values)
    j = int(np.argmax(np.where(finite, values, np.inf)))
    return dict(
        points=len(values),
        outside=int(np.count_nonzero(~within | ~finite)),
        unresolved=int(np.count_nonzero(~finite)),
        maximum=float(values[j]) if finite[j] else None,
        element=int(ids[j // 3]) + 1,
        gauss=j % 3 + 1,
        concomitant=raw[j].tolist(),
    )


def screen_candidates(
    archive_dir, zone, thickness_m, candidates, materials, *, cover_mm
):
    """Compare explicit bar layouts on all RAW points of intersecting elements.
    Include whole boundary elements conservatively. Do not mix thicknesses or
    use P99. First feasible equilibrium witness is not a capacity estimate.
    """
    props = [
        materials.fck,
        materials.fyk,
        materials.gamma_c,
        materials.gamma_s,
        materials.alpha_cc,
        materials.crack_width_limit_mm,
    ]
    geom = [
        materials.max_aggregate_mm,
        materials.c_min_dur_mm,
        materials.delta_c_dev_mm,
        cover_mm,
    ]
    if (
        not np.isfinite(props + geom).all()
        or min(props) <= 0
        or min(geom) < 0
        or cover_mm < materials.c_min_dur_mm + materials.delta_c_dev_mm
    ):
        raise ValueError("Material ou recobrimento nominal incompatível.")
    root = Path(archive_dir)
    replay = replay_native_review(root)
    m = _read(root / "model.json")["model"]
    with np.load(root / "mesh.npz", allow_pickle=False) as z:
        xy, fs, th = z["xy"], z["faces"], z["thickness"]
    zs = [z for z in m["zones"] if z["name"] == zone]
    if len(zs) != 1:
        raise ValueError("Zona ausente ou ambígua.")
    z = zs[0]
    plan = zone_plan(
        xy, fs, th, shapely.from_wkb(bytes.fromhex(z["wkb"])), theta=z["theta_rad"]
    )
    mask = th[plan.ids] == thickness_m
    if not mask.any():
        raise ValueError("Espessura não encontrada na zona.")
    cases = [(v["case"], v["kind"]) for v in m["cases"]]
    campaign = NativeReviewCampaign(xy, fs, th, cases)
    h = float(thickness_m) * 1000
    inventory = []
    for name, (rows, pitches) in candidates.items():
        rr, _ = individual_layout(h, rows, pitches, materials, cover_mm=cover_mm)
        # Opposite mats need space for concrete even if neither crosses mid-depth.
        for bottom in (rr[0], rr[2]):
            for top in (rr[1], rr[3]):
                for a in bottom:
                    for b in top:
                        gap = h - a[2] - b[2] - (a[0] + b[0]) / 2
                        if (
                            gap
                            < max(20.0, materials.max_aggregate_mm + 5, a[0], b[0])
                            - 1e-8
                        ):
                            raise ValueError(
                                "Afastamento insuficiente entre faces opostas."
                            )
        inventory.append(
            dict(
                name=name,
                rows=[r.tolist() for r in rr],
                pitches=list(pitches),
                steel_mm2_per_m=float(sum(r[:, 3].sum() for r in rr)),
                series=int(sum(r[:, 1].sum() for r in rr)),
                checks=[],
                design_eligible=False,
            )
        )
    if not inventory:
        raise ValueError("Sem candidatos.")
    excluded = []
    for i, (case, kind) in enumerate(cases):
        if kind not in ("ELU", "ELS_QP"):
            excluded.append([case, kind])
            continue
        a = np.load(root / f"raw_{i:04d}.npy", allow_pickle=False, mmap_mode="r")
        campaign.fields[i] = a
        ids = plan.ids[mask]
        raw = rotate_resultants(
            a[ids], (plan.theta - plan.angles[mask])[:, None]
        ).reshape(-1, 8)
        for option in inventory:
            q = campaign.verify_layout(
                plan,
                i,
                option["rows"],
                option["pitches"],
                materials,
                cover_mm=cover_mm,
                mask=mask,
            )["result"]
            if kind == "ELU":
                checks = {"NM_witness": _point(q["utilization"], q["within"], raw, ids)}
            else:
                checks = {
                    face: _point(q[j]["wk"], q[j]["within"], raw, ids)
                    for j, face in enumerate(("Xinf", "Xsup", "Yinf", "Ysup"))
                }
            option["checks"].append(dict(case=case, kind=kind, results=checks))
        del campaign.fields[i]
    missing = sorted({"ELU", "ELS_QP"} - {kind for _, kind in cases})
    for opt in inventory:
        opt["screen_pass"] = not missing and all(
            r["outside"] == 0
            for check in opt["checks"]
            for r in check["results"].values()
        )
    ranked = sorted(
        (o for o in inventory if o["screen_pass"]),
        key=lambda o: (o["steel_mm2_per_m"], o["series"]),
    )
    return dict(
        identity=replay.mesh_audit["native_campaign"]["identity"],
        code=code_digest(),
        zone=zone,
        theta_rad=plan.theta,
        thickness_m=thickness_m,
        area_m2=float(plan.area[mask].sum()),
        cover_mm=cover_mm,
        materials=asdict(materials),
        candidates=inventory,
        missing=missing,
        excluded=excluded,
        shortlist=[o["name"] for o in ranked],
        adopted=None,
        detailed=None,
        design_eligible=False,
        scope="Triagem N–M e fendas QP em elementos completos. V, transições, restantes ELS e pormenorização por verificar.",
    )
