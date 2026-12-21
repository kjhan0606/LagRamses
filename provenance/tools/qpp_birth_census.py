"""Measure density and refinement at two native, equal-epoch zoom checkpoints."""
import json
import math
import re
import sys
from pathlib import Path

import h5py
import numpy as np


def read(root, name):
    return json.loads((root / (name + ".json")).read_text())


def measure(root, model, number):
    cfg = (root / "effective.nml").read_text()
    def scalar(key):
        value, = re.findall(r"^\s*" + key + r"\s*=\s*([\d.+eEdD-]+)\s*$", cfg, re.M | re.I)
        return float(value.lower().replace("d", "e"))
    cap = int(scalar("rar_birth_level"))
    cut = scalar("rar_birth_cut")
    slot = 19 if model == "q" else 18
    marker = rf"RAR_BIRTH_MASK slot={slot} min_level=\s*{cap}\s+cut=\s*([0-9.]+)"
    logged = re.findall(marker, (root / "rank_0.log").read_text())
    assert logged and all(float(value) == cut for value in logged)
    ref = read(root, "checkpoint_units")
    assert ref["model"] == model
    tag = f"{number:05}"
    info = (root / f"output_{tag}/info_{tag}.txt").read_text()
    unit_d = float(re.search(r"^unit_d\s*=\s*(\S+)", info, re.M)[1])
    nh_unit = unit_d * .76 / 1.66e-24
    with h5py.File(root / f"output_{tag}/data_{tag}.h5") as f:
        attrs = f["header"].attrs
        def attr(key):
            return np.asarray(attrs[key]).item()
        a = attr("aexp")
        assert math.isclose(a, ref["epoch"], rel_tol=1e-11)
        mean_nh = 1.88e-29 * (attr("h0") / 100)**2 * attr("omega_b") / a**3 * .76 / 1.66e-24
        threshold = max(scalar("n_star"), scalar("del_star") * mean_nh)
        rows = []
        for key in sorted((k for k in f["hydro"] if k.startswith("level_")), key=lambda k: int(k.split("_")[1])):
            level = int(key.split("_")[1])
            gas = f["hydro"][key]
            flags = f["amr"][key]["son_flag"]
            leaves = inside = dense = joint = 0
            peak = masked_peak = 0.
            for start in range(0, flags.size, 524288):
                sl = slice(start, start + 524288)
                leaf = flags[sl] == 0
                if not leaf.any():
                    continue
                rho = gas["uold_1"][sl][leaf]
                tracer = gas[f"uold_{slot}"][sl][leaf]
                assert np.isfinite(rho).all() and (rho > 0).all() and np.isfinite(tracer).all()
                region = tracer > cut * rho
                nh = rho * nh_unit
                above = nh > threshold
                leaves += len(nh)
                inside += int(region.sum())
                dense += int(above.sum())
                if level >= cap:
                    joint += int((region & above).sum())
                peak = max(peak, float(nh.max()))
                if region.any():
                    masked_peak = max(masked_peak, float(nh[region].max()))
            if leaves:
                rows.append(dict(level=level, leaves=leaves, masked=inside, dense=dense,
                                 joint=joint, peak_nH=peak, masked_peak_nH=masked_peak if inside else None))
    assert rows and sum(r["leaves"] for r in rows) == ref["leaves"]
    assert math.isclose(max(r["peak_nH"] for r in rows), ref["nH_cm3"][1], rel_tol=1e-10)
    masked = [r for r in rows if r["masked"]]
    assert masked
    peak = max(r["masked_peak_nH"] for r in masked)
    return dict(model=model, a=a, mean_nH=mean_nh, threshold_nH=threshold, masked_peak_nH=peak,
                masked_peak_to_threshold=peak/threshold, deepest_masked_level=max(r["level"] for r in masked),
                required_level=cap, joint_cells=sum(r["joint"] for r in rows), levels=rows)


if __name__ == "__main__":
    q, l = map(Path, sys.argv[1:3])
    assert read(q, "site") == read(l, "site") and read(q, "site")["site"] == "q_PP"
    rows = [measure(path, model, int(sys.argv[3])) for path, model in ((q,"q"),(l,"l"))]
    assert math.isclose(rows[0]["a"], rows[1]["a"], rel_tol=1e-11)
    print(json.dumps(rows, indent=2, allow_nan=False))
