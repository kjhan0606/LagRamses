"""Check the same G451 fields after changing only the restart partition."""
import sys
import h5py
import json
from pathlib import Path
import re

import numpy as np

from check_qumond_cosmo_step import records


def read_arm(name):
    root = Path(name)
    log = (root/"rank_0.log").read_text()
    fields = records(log, "RAR_QUMOND_PUBLICATION_V1", 10)
    steps = records(log, "RAR_QUMOND_EVOLVE_END_V1", 5)
    mesh = records(log, "RAR_QUMOND_MPI_REGRID_V1", 4)
    guesses = records(log, "RAR_QUMOND_REGRID_GUESS_V1", 2)
    saved = records(log, "RAR_QUMOND_REGRID_GAS_HISTORY_V1", 2)
    reused = records(log, "RAR_QUMOND_REGRID_SECANT_V1", 4)
    inventories = re.sub(r"RAR_GLOBAL_INVENTORY_V1\s*", "RAR_GLOBAL_INVENTORY_V1", log)
    gas = records(inventories, "RAR_GLOBAL_INVENTORY_V1after_native_birth", 34)
    np.testing.assert_array_equal(steps[:,0], np.arange(480,484))
    np.testing.assert_allclose(steps[:,3], .0425, rtol=0, atol=1.e-12)
    np.testing.assert_array_equal(gas[:,0], steps[:,0])
    assert (gas[:,2] == 19).all() and (gas[:,3]>0).all() and (gas[:,7]>0).all()
    assert not gas[:,23:].any()
    assert len(mesh) and len(fields) == 1+2*len(steps)+len(mesh)
    assert fields[0,2] == 48_499_508 and fields[-1,0] == steps[-1,0]
    assert np.max(np.abs(fields[:,5:7])) <= 1.e-9
    assert np.max(np.abs(fields[:,7])) <= 1.e-12
    trial = int(name == "balanced")
    np.testing.assert_array_equal(records(log, "RAR_G451_TRIAL_V1", 1), [[trial]])
    assert ("HDF5: grid-balanced Hilbert bound_key rebuilt" in log) == bool(trial)
    ratio, = re.findall(r"VARCPU balance: ndomain=16 total_grids=6928501 .*imbalance=\s+(\S+)", log)
    np.testing.assert_allclose(float(ratio), 1.03833 if trial else 2.654566, atol=1.e-5)
    np.testing.assert_allclose(guesses, mesh[:,:2], rtol=0, atol=1.e-11)
    np.testing.assert_array_equal(reused[:,0], np.arange(481,484))
    for step, time, last, fraction in reused:
        assert 0 < fraction <= 2 and time > last
        assert np.any((saved[:,0]==step-1) & (np.abs(saved[:,1]-last)<1.e-11))
    samples = []
    for rank in range(16):
        text = (root/f"rank_{rank}.log").read_text()
        rows = records(text, "RAR_G451_SPATIAL_V1", 14)
        assert np.all(rows[:,8]>0)
        assert np.all((rows[:,5:8] >= 0) & (rows[:,5:8] < 1))
        samples.append(rows)
    points = np.concatenate(samples)
    points = points[np.lexsort(points[:,[7,6,5,4,0]].T)]
    assert len(np.unique(points[:,[0,4,5,6,7]], axis=0)) == len(points)
    np.testing.assert_array_equal(np.unique(points[:,0]), np.arange(1,len(fields)+1))
    for p, field in enumerate(fields, start=1):
        subset = points[points[:,0]==p]
        assert len(subset) > 1000 and np.all(subset[:,1]==field[0])
        np.testing.assert_allclose(subset[:,3],field[1],rtol=0,atol=1.e-11)
    seconds = float((root/"timing.txt").read_text().splitlines()[-1])
    assert np.isfinite(seconds) and seconds > 0
    timings = [float(x) for x in re.findall(r"Time elapsed since last coarse step:\s+([0-9.]+) s",log)]
    assert len(timings) == len(steps)
    result = dict(peak_to_mean=float(ratio), samples=len(points), seconds=seconds, coarse_seconds=timings,
                  iterations=int(fields[:,3:5].sum()), steps=steps.tolist(),
                  publications=fields.tolist(), regrids=mesh.tolist(),
                  remaps=len(guesses), histories_saved=len(saved), histories_used=len(reused),
                  peak_relative_residual=float(np.max(np.abs(fields[:,5:7]))),
                  peak_fractional_phantom_imbalance=float(np.max(np.abs(fields[:,7]))))
    return result, fields, gas, points


def compare_samples(a, b):
    if not len(a):
        raise ValueError("No corresponding force samples")
    force = a[:,10:]
    error = np.linalg.norm(b[:,10:]-force, axis=1)
    scale = np.sqrt(np.mean(np.sum(force**2,axis=1)))
    assert scale > 0
    return dict(samples=len(a), relative_rms_force=float(np.sqrt(np.mean(error**2))/scale),
                max_force_difference_over_rms=float(np.max(error)/scale),
                relative_rms_density=float(np.linalg.norm(a[:,7]-b[:,7])/np.linalg.norm(a[:,7])))


def main():
    old, ref, gas, a = read_arm("reference")
    new, test, candidate, b = read_arm("balanced")
    # The solver can change the numerical trajectory. Never compare unrelated cells.
    np.testing.assert_array_equal(old["regrids"], new["regrids"])
    np.testing.assert_array_equal(ref[:,:3], test[:,:3])
    np.testing.assert_array_equal(a[:,:8], b[:,:8])
    np.testing.assert_array_equal(gas[:,[0,1,2,22]],candidate[:,[0,1,2,22]])
    np.testing.assert_allclose(gas[:,[3,7,21]],candidate[:,[3,7,21]],rtol=1.e-7,atol=0.)
    census = np.genfromtxt("parent_cells.csv.gz", names=True, delimiter=",")
    coords = np.column_stack([census[k] for k in ("ix","iy","iz")]).astype(int)
    lookup = np.zeros((256,)*3, dtype=bool)
    lookup[tuple(coords.T)] = True
    assert lookup.sum() == 2015
    inside = lookup[tuple(np.floor(a[:,5:8]*256).astype(int).T)]
    checks = []
    for p, field in enumerate(ref, start=1):
        select = a[:,0]==p
        check = dict(publication=p, step=int(field[0]), time=float(field[1]))
        for key, mask in (("box",select), ("traced",select & inside)):
            value = compare_samples(a[mask,1:], b[mask,1:])
            assert value["samples"] >= 100
            assert value["relative_rms_force"] <= 1.e-6
            assert value["max_force_difference_over_rms"] <= 1.e-5
            assert value["relative_rms_density"] <= 1.e-7
            check[key] = value
        checks.append(check)
    np.testing.assert_allclose(test[:,9], ref[:,9], rtol=1.e-7, atol=0)
    result = dict(reference=old,balanced=new, samples=checks,
                  relative_iteration_change=new["iterations"]/old["iterations"]-1,
                  relative_elapsed_change=new["seconds"]/old["seconds"]-1,
                  maximum_relative_mass_change=float(np.max(np.abs(candidate[:,3]/gas[:,3]-1))),
                  maximum_relative_energy_change=float(np.max(np.abs(candidate[:,7]/gas[:,7]-1))),
                  maximum_relative_tracer_change=float(np.max(np.abs(candidate[:,21]/gas[:,21]-1))),
                  maximum_relative_rms_amplitude_change=float(np.max(np.abs(test[:,9]/ref[:,9]-1))))
    print(json.dumps(result,allow_nan=False,indent=2))


if __name__=="__main__":
    if len(sys.argv)==1:
        main()
    elif sys.argv[1]=="check":
        with h5py.File(sys.argv[2], "r") as f:
            assert f["header"].attrs["nstep_coarse"].item()==480
            assert f["particles"].attrs["npart_total"].item()==0
            assert f["sinks"].attrs["nsink"].item()==0
    elif sys.argv[1]=="arm":
        print(json.dumps(read_arm(sys.argv[2])[0], allow_nan=False, indent=2))
    else:
        raise ValueError(sys.argv)
