"""Replay frozen DDO 154 contrasts on native Iorio rings without reselecting pairs."""
import hashlib
import json
from pathlib import Path

import numpy as np

from rar_shared_ring_box import minimize_residual


def profile(table):
    if (table.shape != (26, 12) or not np.isfinite(table).all()
            or not np.array_equal(table[:, 0], np.arange(15, 391, 15))):
        raise ValueError("Invalid native Iorio angles or columns")
    rows = table[np.isin(table[:, 0], np.arange(120, 301, 30))]
    vr, er, va, vc, ec = rows[:, [2, 3, 4, 6, 7]].T
    if (not np.all((vc > ec) & (ec > 0) & (vr > er) & (er > 0) & (vr > ec))
            or np.max(abs(np.hypot(vr, va) - vc)) > .008):
        raise ValueError("Invalid speeds, uncertainties or pressure correction")
    return rows[:, 0] * 4040 * np.pi / 648000, vr, er, vc, ec


def measure(w, r, v, e, models):
    obs = w @ (2*np.log10(v) - np.log10(r))
    lo, hi = 2*np.log1p(np.array([[-1.], [1.]])*e/v)/np.log(10)
    fits = [minimize_residual(w, model-obs, lo, hi) for model in models]
    return dict(observed_dex=obs.tolist(), qumond=fits[0], nfw=fits[1:])


def evaluate(pairs, r, vr, er, vc, ec):
    w = np.zeros((2, 7))
    rings = {}
    for j, pair in enumerate(pairs):
        obs = pair["observation"]
        np.testing.assert_allclose(obs["radii_kpc"], r[j:j+6], rtol=0, atol=1.e-12)
        w[j, j:j+6] = obs["weights"]
        for i, values in enumerate(zip(obs["v_km_s"], obs["errors_km_s"], strict=True), j):
            if rings.setdefault(i, values) != values:
                raise ValueError("Inconsistent shared CB1989 ring")
    np.testing.assert_allclose(w @ np.ones(7), 0., atol=1.e-12)
    if len(rings) != 7 or np.linalg.matrix_rank(w) != 2:
        raise ValueError("Incomplete shared design")
    v, e = np.array([rings[i] for i in range(7)]).T
    models = np.array([[p["qumond_dex"], *p["nfw_dex"]] for p in pairs]).T
    if models.shape != (19, 2) or not np.isfinite(models).all():
        raise ValueError("Expected one QUMOND prediction and 18 halo predictions")
    cases = {"cb1989": (v, e), "iorio_circular": (vc, ec), "iorio_rotation": (vr, er),
             "rotation_circular_errors": (vr, ec), "circular_cb_errors": (vc, e)}
    return dict(pressure_shift_dex=(2*w @ np.log10(vc/vr)).tolist(),
                cases={key: measure(w, r, speed, err, models) for key, (speed, err) in cases.items()})


def main():
    files = {"bends.json": "64088b50a6b739eaea9c9004e60943e29552d7b4271e64981f8e4ad276cf7912",
             "iorio.txt": "203c7398ea8b0eee70d5d8d2855595e543512d5cf14d751f290b1376c73b5853"}
    for name, digest in files.items():
        if hashlib.sha256(Path(name).read_bytes()).hexdigest() != digest:
            raise ValueError(name)
    data = json.loads(Path("bends.json").read_text())
    inputs = profile(np.loadtxt("iorio.txt"))
    tight, loose = data["common"]
    if tight["union_count"] or loose["tolerance_dex"] != .05 or len(loose["common_pairs"]) != 2:
        raise ValueError("Unexpected archived selection")
    results = []
    for setting, baseline in zip(data["settings"], loose["shared_box_by_setting"], strict=True):
        key = {k: setting[k] for k in ("height_kpc", "box_kpc", "mesh")}
        if any(baseline[k] != value for k, value in key.items()):
            raise ValueError("Setting mismatch")
        scan, = [s for s in setting["bends"]["scan"] if s["tolerance_dex"] == .05]
        pairs = sorted(scan["pairs"], key=lambda p: p["inner_kpc"][0])
        if len(pairs) != 2:
            raise ValueError("Unexpected pair count")
        result = evaluate(pairs, *inputs)
        for group in (result["cases"]["cb1989"], baseline["shared_box"]):
            if any(x["upper_dex"] > 1.e-9 for x in group["nfw"]):
                raise ValueError("Failed NFW replay")
        np.testing.assert_allclose(result["cases"]["cb1989"]["qumond"]["upper_dex"],
                                   baseline["shared_box"]["qumond"]["upper_dex"], atol=1.e-12, rtol=0)
        results.append(dict(**key, **result))
    if len(results) != 8:
        raise ValueError("Incomplete settings")
    with open("pressure.json", "x") as stream:
        json.dump(dict(inputs=files, halo_order=data["halo_order"], radii_kpc=inputs[0].tolist(),
                       settings=results), stream, indent=2, allow_nan=False)


if __name__ == "__main__":
    main()
