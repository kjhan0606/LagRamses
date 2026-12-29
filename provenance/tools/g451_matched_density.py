"""Compare gas fluctuations on identical subcells of the original G451 region."""
import hashlib
import json
from pathlib import Path
import sys

import h5py
import numpy as np

import g451_birth_conditions as birth
from lcdm_g205_spatial_refinement_z49 import CHILD_BITS, grid_parent_coordinates
from lcdm_g434_trace_density import grid, traced


def original(seed, m, xyz):
    folder = seed / m / "ics/level_012"
    om = .315 if m == "l" else .0493017
    mask, start = grid(folder/"ic_refmap", 99, omega_m=om)
    delta, origin = grid(folder/"ic_deltab", 99, omega_m=om)
    np.testing.assert_array_equal(origin, start)
    return 1. + traced(mask, delta, origin, xyz)  # GRAFIC storage order z,y,x


def read(path, m, lookup, ref, expected):
    run = path.parents[1]
    cfg = birth.fields(run/"effective.nml")
    assert cfg["rar_early_gas_refine"] == ".true." and int(cfg["rar_birth_level"]) == 20
    assert float(cfg["rar_birth_cut"]) == .5
    assert cfg["m_refine"] == ("100*8.0d0" if m == "l" else "32768.,4096.,512.,64.,9*8.")
    assert hashlib.sha256((run/"ramses_final3d").read_bytes()).hexdigest() == birth.BINARY[m]
    count = len(expected)
    values = np.full((count, 16**3), np.nan)
    volumes = np.zeros(count)
    masses = np.zeros(count)
    levels = {}
    peak = 0.
    with h5py.File(path, "r") as f:
        h = f["header"].attrs
        assert h["nstep_coarse"].item() == ref["step"] and ref["model"] == m
        om, ob, sph, a = (float(h[k].item()) for k in ("omega_m","omega_b","mass_sph","aexp"))
        np.testing.assert_allclose(1/a-1, ref["redshift"], rtol=1.e-12)
        np.testing.assert_allclose(sph, ob/om/8**12, rtol=1.e-7, atol=0)
        for key in f["hydro"]:
            level = int(key.split("_")[-1])
            mesh, gas = f["amr"][key], f["hydro"][key]
            for i in range(0, len(mesh["xg_1"]), 32768):
                sl = slice(i*8,(i+32768)*8)
                leaf = np.flatnonzero(mesh["son_flag"][sl] == 0)
                xyz = np.column_stack([mesh[f"xg_{j}"][i:i+32768] for j in (1,2,3)])
                pos = 2*grid_parent_coordinates(xyz,level)[leaf//8]+CHILD_BITS[leaf%8]
                parent = lookup[tuple((pos >> (level-8)).T)]
                ids = np.flatnonzero(parent >= 0)
                if not len(ids):
                    continue
                assert 8 <= level <= 12, "Revisit the common mesh after the first finer cell"
                p = parent[ids]
                rho = gas["uold_1"][sl][leaf[ids]]
                tracer = gas["uold_18" if m == "l" else "uold_19"][sl][leaf[ids]]
                assert np.all(np.isfinite(rho) & (rho > 0) & (tracer > .5*rho))
                d = rho * (om/ob)
                peak = max(peak,float(d.max()))
                levels[level] = levels.get(level,0)+len(ids)
                volumes += np.bincount(p, minlength=count) / 8.**(level-8)
                masses += np.bincount(p, weights=d, minlength=count) / 8.**(level-8)
                if level == 12:
                    x,y,z = (pos[ids] % 16).T
                    index = (z*16+y)*16+x
                    assert np.isnan(values[p,index]).all()
                    values[p,index] = d
    np.testing.assert_array_equal(volumes, np.ones(count))
    np.testing.assert_allclose(masses, expected, rtol=1.e-11, atol=0)
    full = np.isfinite(values).all(axis=1)
    assert np.isfinite(values).sum() == levels[12]
    np.testing.assert_allclose(values[full].mean(axis=1), expected[full], rtol=1.e-11, atol=0)
    zone = ref["zones"]["inside_tagged"]
    assert sum(levels.values()) == zone["leaves"]
    np.testing.assert_allclose(peak*ref["nbar_cm3"], zone["peak"]["nh_cm3"], rtol=1.e-11)
    # Gas mass criterion alone. Particle flags and mesh buffering are separate.
    threshold = 8*sph*8**12*(om/ob)
    return values, dict(leaf_counts=levels, full_parents=int(full.sum()),
                        peak_over_mean=peak, peak_over_birth_cut=peak*ref["nbar_cm3"]/ref["nism_cm3"],
                        level12_gas_cut_over_mean=threshold, level12_hits=int((values>=threshold).sum()),
                        level12_peak_to_gas_cut=float(np.nanmax(values)/threshold))


def coarsen(fine):
    n = fine.shape[-1]//2
    return fine.reshape(-1,n,2,n,2,n,2).mean(axis=(2,4,6))


def subtract_gradient(residual):
    """Project out each parent cube's three orthogonal linear coordinate modes."""
    n = residual.shape[-1]
    x = np.arange(n) - (n-1)/2
    trend = np.zeros_like(residual)
    for axis in (1, 2, 3):
        shape = [1]*4
        shape[axis] = n
        v = x.reshape(shape)
        slope = (residual*v).mean(axis=(1,2,3),keepdims=True) / np.mean(x*x)
        trend += slope*v
    flat = residual-trend
    np.testing.assert_allclose(np.mean(flat**2)+np.mean(trend**2),
                               np.mean(residual**2), rtol=2.e-12, atol=0)
    return flat


def check_gradient():
    z,y,x = np.indices((16,)*3)-7.5
    tilt = x + 3*y - 2*z
    curves = np.stack([tilt, 10*tilt+x*y, -tilt+y*z])
    expected = np.stack([np.zeros_like(x), x*y, y*z])
    np.testing.assert_allclose(subtract_gradient(curves),expected,rtol=0,atol=1.e-12)


def statistics(fields):
    data = {m:x.reshape(-1,16,16,16) for m,x in fields.items()}
    result = {}
    for level in range(12,7,-1):
        row, residual = {}, {}
        for m, d in data.items():
            avg = d.mean(axis=(1,2,3),keepdims=True)
            residual[m] = d-avg
            total = float(d.var())
            within = float(np.mean(residual[m]**2))
            np.testing.assert_allclose(total, within+avg.var(), rtol=2.e-10, atol=1.e-25)
            row[m] = dict(mean=float(d.mean()), max=float(d.max()), rms=total**.5,
                          within_parent_rms=within**.5, within_variance_fraction=within/total,
                          overdense_volume=float((d>1).mean()))
            if level == 12:
                residual2 = float(np.mean(subtract_gradient(residual[m])**2))
                row[m]["after_gradient_rms"] = residual2**.5
                row[m]["after_gradient_fraction_of_within"] = residual2/within
        if "l" in data:
            x,y = data["l"],data["q"]
            row["correlation"] = float(((x-x.mean())*(y-y.mean())).mean())/(row["l"]["rms"]*row["q"]["rms"])
            if level>8:
                row["within_correlation"] = float((residual["l"]*residual["q"]).mean())/(
                    row["l"]["within_parent_rms"]*row["q"]["within_parent_rms"])
        result[level] = row
        if level > 8:
            data = {m:coarsen(d) for m,d in data.items()}
    return result


def main(seed):
    check_gradient()
    parent = np.genfromtxt("parent_cells.csv.gz",delimiter=",",names=True)
    late = np.genfromtxt("sample.csv.gz",delimiter=",",names=True)
    np.testing.assert_array_equal(parent["parent_id"], late["parent_id"])
    xyz = np.column_stack([parent[k] for k in ("ix","iy","iz")]).astype(int)
    lookup = np.full((256,)*3, -1, dtype=np.int32)
    lookup[tuple(xyz.T)] = np.arange(len(parent))
    assert np.count_nonzero(lookup>=0) == len(parent) == 2015
    coverage = json.loads(Path("coverage.json").read_text())
    report = json.loads(Path("report.json").read_text())
    raw = {"initial":{}}
    for m, side in (("l","left"),("q","right")):
        f = raw["initial"][m] = original(seed,m,xyz)
        np.testing.assert_allclose(f.mean(axis=1),parent[m+"_initial"],rtol=1.e-10,atol=0)
        np.testing.assert_allclose(f.std(),report["level_12"]["density_contrast"]["about_trace_mean"]["rms_"+side],rtol=1.e-10)
    details, epochs = {}, {"initial":99.}
    for line in Path("snapshots.txt").read_text().splitlines():
        stage,l,q = line.split()
        raw[stage], details[stage] = {}, {}
        epochs[stage] = coverage[stage]["q"]["redshift"]
        for m,src in (("q",q),("l",l)):
            if src == "q_only":
                assert stage == "step621" and m == "l"
                continue
            ref = coverage[stage][m]
            np.testing.assert_allclose(ref["redshift"],epochs[stage],rtol=1.e-10)
            exp = (late if stage == "step621" else parent)[m+"_"+stage]
            raw[stage][m], details[stage][m] = read(Path(src),m,lookup,ref,exp)
            print(stage,m,details[stage][m],flush=True)
    common = np.ones(len(parent),dtype=bool)
    for fields in raw.values():
        for f in fields.values():
            common &= np.isfinite(f).all(axis=1)
    assert common.any()
    # Compare the complete trace at the initial epoch against the independent IC calculation.
    np.testing.assert_allclose(np.corrcoef(*(raw["initial"][m].ravel() for m in ("l","q")))[0,1],
        report["level_12"]["density_contrast"]["about_trace_mean"]["correlation"], atol=1.e-11, rtol=0)
    values = {stage:statistics({m:f[common] for m,f in fields.items()}) for stage,fields in raw.items()}
    result = dict(common_parents=int(common.sum()), excluded=parent["parent_id"][~common].astype(int).tolist(),
                  redshift=epochs, all_parents=details, common=values)
    # Changing the decomposition must leave the previous matched measurements intact.
    previous = json.loads(Path("baseline.json").read_text())
    same = json.loads(json.dumps(result))
    for stage in epochs:
        for m in raw[stage]:
            row = same["common"][stage]["12"][m]
            del row["after_gradient_rms"], row["after_gradient_fraction_of_within"]
    assert same == previous
    Path("matched.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")


if __name__ == "__main__":
    main(Path(sys.argv[1]))
