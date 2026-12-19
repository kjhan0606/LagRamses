"""Exchange distant gas while preserving the full local 3-D gas distribution."""
import csv
import json
from pathlib import Path

import numpy as np

from peak_parent_exchange import N, CUT, SAMPLES, kernels, rows, snapshot_density, forces


def blend(inner, outer, centre, radius):
    # Compensate the total mass change with a spherical shell in the taper.
    axes = [(np.arange(N)-c+N//2) % N - N//2 for c in centre]
    x, y, z = axes
    d = np.sqrt(x[:,None,None]**2+y[None,:,None]**2+z[None,None,:]**2)
    w = .5+.5*np.cos(np.pi*np.clip((d-radius)/8, 0, 1))
    shell = w*(1-w)
    change = w*(inner-outer)
    coefficient = change.sum()/shell.sum()
    change -= coefficient*shell
    assert abs(change.sum()) < 1.e-12*np.abs(change).sum()
    output = outer+change
    np.testing.assert_allclose(output[d <= radius], inner[d <= radius], atol=1e-15, rtol=0)
    assert output.min() > -1 and abs(output.mean()) < 1.e-13
    return output, coefficient


def evaluate(delta, meta, window, sites):
    offsets, d2, weights = window
    unit = meta["acceleration_unit"]
    rhs = (delta-delta.mean())*(1.5*meta["omega_m"]*meta["aexp"]*meta["gas_mass_code"])
    gn, gq, en, eq, extra = forces(rhs, 1.2e-10/unit, return_extra=True)
    area = 4*np.pi*np.array([r/N for s, r in SAMPLES])**2
    result = {}
    for site, centre in sites.items():
        idx = tuple((centre[:,None]+offsets) % N)
        mass = np.stack([np.bincount(d2, weights=x[idx]) for x in (rhs, extra)], axis=1)/N**3
        gas, phantom = (weights@mass).T*unit/area
        acceleration = gn[(slice(None),)+tuple(centre)]*unit
        result[site] = gas, phantom, acceleration
    return result, {"newton": en, "qumond": eq}


def main():
    meta = json.loads(Path("summary.json").read_text())
    sites = {r["sample_signs"]: np.array([int(r["i"+k]) for k in "xyz"])
             for r in rows("pilot.tsv") if r["sample_signs"] in ("q_PP", "l_PP")}
    assert len(sites) == 2
    with open("exchange.csv") as stream:
        ref = {(r["site"], float(r["sigma_cells"]), int(r["radius_cells"])): r
               for r in csv.DictReader(stream)}
    grids, native, tests = {}, {}, {}
    window = kernels()
    for model in ("q", "l"):
        delta, data = snapshot_density(Path(model, "output_00001/data_00001.h5"))
        assert all(v == meta[model][k] for k,v in data.items())
        grids[model] = delta
        native[model], tests[model] = evaluate(delta, meta[model], window, sites)
        for site, (gas, phantom, _) in native[model].items():
            for key, value in (("gas_"+model,gas), ("q"+model,gas+phantom)):
                np.testing.assert_allclose(value, [float(ref[site,s,r][key]) for s,r in SAMPLES],
                                           rtol=1.e-11, atol=1.e-26)
    output = []
    for site, centre in sites.items():
        for radius in (CUT, CUT+16):
            for inner, outer in (("q","l"), ("l","q")):
                delta, shell = blend(grids[inner], grids[outer], centre, radius)
                trial, residuals = evaluate(delta, meta[inner], window, {site:centre})
                gas, phantom, centre_n = trial[site]
                g0, p0, n0 = native[inner][site]
                np.testing.assert_allclose(gas, g0, atol=1e-25, rtol=1.e-11)
                key = f"{site}_{inner}_{radius}"
                tests[key] = dict(residuals, max_gas_change=float(np.max(abs(gas-g0))),
                                  shell_peak_coefficient=shell/4, minimum_density=1+delta.min(),
                                  original_gn=n0.tolist(), exchanged_gn=centre_n.tolist())
                for j, (s, r) in enumerate(SAMPLES):
                    dm = float(ref[site,s,r]["cdm"])
                    output.append(dict(site=site, inner=inner, outer=outer, cut_cells=radius,
                        sigma_cells=s, radius_cells=r, gas=gas[j], cdm=dm,
                        original_q=g0[j]+p0[j], exchanged_q=gas[j]+phantom[j],
                        original_gap=p0[j]-dm, exchanged_gap=phantom[j]-dm,
                        change=phantom[j]-p0[j]))
    assert len(output) == 96
    with open("exterior.csv", "x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(output[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(output)
    Path("diagnostics.json").write_text(json.dumps(tests, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
