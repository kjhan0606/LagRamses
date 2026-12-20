"""Project evolved gas contrast differences on the initial QUMOND source."""
import csv
import json
import os
from pathlib import Path
import sys

import numpy as np
from scipy.fft import rfftn, set_workers

sys.path.insert(0, ".")
import mix as m
from g434_matched_density import snapshot_density, grafic_density


def rows(name, **filters):
    with open(name + ".csv") as f:
        return [r for r in csv.DictReader(f) if all(r[k] == v for k, v in filters.items())]


def check(a, target):
    np.testing.assert_allclose(a, float(target), atol=1.e-13, rtol=1.e-8)


def main():
    info, sources, evolved, out = {}, {}, {}, []
    ref = {r["seed"]: [float(r["n"]), float(r["q"])] for r in rows("reference")}
    for tag in ("full", "cut"):
        path = Path(tag, "ic_deltab")
        field, h = m.read(path)
        xyz, raw = grafic_density(path)
        np.testing.assert_array_equal(xyz.T, field)
        del xyz
        sources[tag] = m.evaluate(tag, field, h, info, np.asarray(ref[tag]))
        if tag == "full":
            long = m.sample(np.where(m.long, rfftn(field, norm="forward")[m.index], 0), 256)
            sources["long"] = m.evaluate("long", long, h, info)
            del long
        del field
        modes = {}
        for model in ("q", "n"):
            data, meta = snapshot_density(Path(tag+"_"+model, "output_00001/data_00001.h5"))
            np.testing.assert_allclose(meta["aexp"], .02000715729523397, atol=0, rtol=1.e-10)
            for key in ("omega_m", "omega_b", "h0"):
                np.testing.assert_allclose(meta[key], raw[key], rtol=2.e-6, atol=0)
            info[tag+"_"+model] = meta
            # The HDF5 reader returns xyz, the force solver works in GRAFIC zyx.
            modes[model] = rfftn(data.T, norm="forward")[m.index]
            del data
        evolved[tag] = modes["q"] - modes["n"]
    sources["full_sub_long"] = sources["full"] - sources["long"]
    sources["full_sub_cut"] = sources["full"] - sources["cut"]
    evolved["full_sub_cut"] = evolved["full"] - evolved["cut"]
    for lo, hi in m.bands:
        mask = (m.k2 >= lo**2) & (m.k2 < hi**2)
        r, = rows("response", case="native", start=str(lo), stop=str(hi))
        check(m.norm(sources["full"], mask), r["full"])
        check(m.norm(sources["long"], mask), r["long_only"])
        # The cut run uses rounded density, unlike the exact S in response.csv.
        np.testing.assert_allclose(m.norm(sources["cut"], mask), float(r["short_only"]), rtol=1.e-6, atol=0)
        args = dict(field="delta", n_min=str(lo), n_stop=str(hi))
        i, = rows("interaction", **args)
        check(m.corr(evolved["full"], evolved["cut"], mask), i["correlation"])
        check(m.norm(evolved["full_sub_cut"], mask), i["difference"])
        for key in ("full", "cut"):
            g, = rows("gravity", seed=key, **args)
            check(m.norm(evolved[key], mask), g["q_n"])
        for label, y in evolved.items():
            for src, x in sources.items():
                nx, ny = m.norm(x, mask), m.norm(y, mask)
                slope = m.inner(x, y, mask) / nx**2
                corr = m.corr(x, y, mask)
                resid = m.norm(y - slope*x, mask) / ny
                check(resid**2 + corr**2, 1.)
                out.append(dict(start=lo, stop=hi, density=label, source=src,
                                density_rms=ny, source_rms=nx, correlation=corr,
                                coefficient=slope, residual_over_density=resid))
    m.write("projection.csv", out)
    Path("checks.json").write_text(json.dumps(info, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    with set_workers(int(os.environ["SLURM_CPUS_PER_TASK"])):
        main()
