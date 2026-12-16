"""Compare a projected fine uniform FDM reference to archived controls."""
import argparse
import json
from pathlib import Path

import numpy as np

from check_fdm_clock import audit
from fdm_amr_interface import compare_regions, fields, lowpass_force, regions
from fdm_timestep_convergence import poisson_force


def projection(path, index, expected_level):
    stem = path / f"fdm_density_{index:05d}"
    tokens = stem.with_suffix(".txt").read_text().split()
    if len(tokens) != 10:
        raise ValueError("Invalid FDM density projection metadata")
    n, step, native_level = map(int, tokens[:3])
    header = dict(zip(("aexp", "time", "omega_m", "omega_b", "boxlen"), map(float, tokens[3:8]), strict=True))
    if n != 128 or native_level != expected_level or header["boxlen"] != 1.0:
        raise ValueError("Unexpected FDM projection geometry")
    raw = np.fromfile(stem.with_suffix(".bin"), dtype="<f8")
    if raw.size != 2*n**3:
        raise ValueError("Truncated or oversized FDM density projection")
    density = raw.reshape((n,n,n,2), order="F").transpose(3,0,1,2)
    if not np.isfinite(density).all() or np.min(density[0]) <= 0 or np.min(density[1]) < 0:
        raise ValueError("Invalid density projection")
    np.testing.assert_allclose(density.mean(axis=(1,2,3)), list(map(float,tokens[8:])), rtol=1.e-12, atol=0)
    return header, density, step


def compare(root, uniform, composite, wave, endpoint):
    dt = json.loads((wave / "controls.json").read_text())["histories"]["wave64"]["parent_intervals"]
    data = {}
    masses = {}
    for n, level in ((128,7),(256,8)):
        run = root / f"mesh{n}"
        h0, d0, start = projection(run, 1, level)
        h1, d1, steps = projection(run, 2, level)
        if start != 0 or steps != len(dt):
            raise ValueError("Incorrect projected uniform run extent")
        np.testing.assert_allclose([h0["aexp"],h1["aexp"]], [float(np.float32(.01)),endpoint],
                                   atol=0, rtol=1.e-11)
        trace = (run / "run.log").read_text().splitlines()
        result = audit(trace, level, steps)
        if not result["matched"] or set(result["levels"]) != {level}:
            raise ValueError("The uniform gas and wave intervals differ")
        rows = [r.split("RAR_FDM_CLOCK_V1",1)[1].split() for r in trace if "RAR_FDM_CLOCK_V1" in r]
        np.testing.assert_allclose([float(row[9]) for row in rows], dt, rtol=1.e-10, atol=1.e-13)
        delta_mass = d1.mean(axis=(1,2,3))-d0.mean(axis=(1,2,3))
        np.testing.assert_allclose(delta_mass, 0, atol=1.e-11, rtol=0)
        masses[f"uniform{n}"] = delta_mass.tolist()
        data[f"uniform{n}"] = ((h0, d0), (h1, d1))

    for i in (1,2):
        header, rho, mask, step = fields(uniform / "uniform" / f"output_{i:05d}/data_{i:05d}.h5", "uniform")
        other_header, other_rho = data["uniform128"][i-1]
        np.testing.assert_allclose(list(header.values()), list(other_header.values()), atol=0, rtol=1.e-11)
        np.testing.assert_allclose(rho, other_rho, atol=3.e-12, rtol=0)

    first, last = data["uniform256"]
    mask = None
    for name, run in (("composite128", composite / "mesh128"), ("native128", wave / "wave128")):
        h0, d0, m0, s0 = fields(run / "output_00001/data_00001.h5", "wave128", fine_level=8)
        h1, d1, m1, s1 = fields(run / "output_00002/data_00002.h5", "wave128", fine_level=8)
        if s0 != 0 or s1 != len(dt):
            raise ValueError("Incorrect archived AMR extent")
        np.testing.assert_allclose(list(h0.values()), list(first[0].values()), atol=0, rtol=1.e-11)
        np.testing.assert_allclose(list(h1.values()), list(last[0].values()), atol=0, rtol=1.e-11)
        np.testing.assert_array_equal(m0,m1)
        if mask is None:
            mask = m0
        np.testing.assert_array_equal(mask,m0)
        data[name] = ((h0,d0),(h1,d1))

    final, change = {}, {}
    for name, ((h0,d0),(h1,d1)) in data.items():
        final[name] = poisson_force(d1.sum(axis=0),h1)
        change[name] = final[name]-poisson_force(d0.sum(axis=0),h0)
    masks = regions(mask)
    result = {}
    pairs = (("uniform128","uniform256"), ("native128","uniform256"),
             ("composite128","uniform256"), ("composite128","uniform128"))
    for band, limit in (("full", None), ("modes_le_8", 8), ("modes_le_16",16)):
        last_force, delta = final, change
        if limit is not None:
            last_force = {name: lowpass_force(field,limit) for name,field in final.items()}
            delta = {name: lowpass_force(field,limit) for name,field in change.items()}
        result[band] = {
            f"{a}_minus_{b}": dict(
                final=compare_regions(last_force[a],last_force[b],masks,normalization=last_force["uniform256"]),
                force_change=compare_regions(delta[a],delta[b],masks,normalization=last_force["uniform256"]),
            )
            for a,b in pairs
        }
    return dict(endpoint=endpoint, physical_steps=len(dt), projected_cells_per_side=128,
                mass_changes=masses, comparisons=result)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("uniform", type=Path)
    parser.add_argument("composite", type=Path)
    parser.add_argument("wave", type=Path)
    parser.add_argument("endpoint", type=float)
    args = parser.parse_args()
    print(json.dumps(compare(args.root,args.uniform,args.composite,args.wave,args.endpoint),
                     indent=2, allow_nan=False))
