"""Compare four G451 gas updates with the production and remapped potential guesses."""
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
    if name in ("reference", "sparse"):
        assert not (len(guesses) or len(saved) or len(reused))
    else:
        np.testing.assert_allclose(guesses, mesh[:,:2], rtol=0, atol=1.e-11)
        for step, time, last, ratio in reused:
            assert 0 < ratio <= 2 and time > last
            assert np.any((saved[:,0]==step-1) & (np.abs(saved[:,1]-last)<1.e-11))
    samples = []
    for rank in range(16):
        text = (root/f"rank_{rank}.log").read_text()
        rows = records(text, "RAR_QUMOND_GUESS_SAMPLE_V1", 13)
        assert 0 < len(rows) <= 256*len(fields) and np.all(rows[:,7]>0)
        assert np.all((rows[:,4:7] >= 0) & (rows[:,4:7] < 1))
        samples.append(rows)
    seconds = float((root/"timing.txt").read_text().splitlines()[-1])
    assert np.isfinite(seconds) and seconds > 0
    timings = [float(x) for x in re.findall(r"Time elapsed since last coarse step:\s+([0-9.]+) s",log)]
    assert len(timings) == len(steps)
    result = dict(seconds=seconds, coarse_seconds=timings,
                  iterations=int(fields[:,3:5].sum()), steps=steps.tolist(),
                  publications=fields.tolist(), regrids=mesh.tolist(),
                  remaps=len(guesses), histories_saved=len(saved), histories_used=len(reused),
                  peak_relative_residual=float(np.max(np.abs(fields[:,5:7]))),
                  peak_fractional_phantom_imbalance=float(np.max(np.abs(fields[:,7]))))
    return result, fields, gas, np.concatenate(samples)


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
    new, test, candidate, b = read_arm("remap")
    # The solver can change the numerical trajectory. Never compare unrelated cells.
    np.testing.assert_array_equal(old["regrids"], new["regrids"])
    np.testing.assert_array_equal(ref[:,:3], test[:,:3])
    np.testing.assert_array_equal(a[:,:7], b[:,:7])
    np.testing.assert_array_equal(gas[:,[0,1,2,22]],candidate[:,[0,1,2,22]])
    np.testing.assert_allclose(gas[:,[3,7,21]],candidate[:,[3,7,21]],rtol=1.e-7,atol=0.)
    census = np.genfromtxt("parent_cells.csv.gz", names=True, delimiter=",")
    coords = np.column_stack([census[k] for k in ("ix","iy","iz")]).astype(int)
    lookup = np.zeros((256,)*3, dtype=bool)
    lookup[tuple(coords.T)] = True
    assert lookup.sum() == 2015
    inside = lookup[tuple(np.floor(a[:,4:7]*256).astype(int).T)]
    # Pre- and post-refinement samples can have the same time and generation.
    # Their sequence is identical between arms. Compare all samples in each group.
    keys = np.unique(a[:,:3], axis=0)
    checks = []
    for key in keys:
        select = np.all(a[:,:3]==key,axis=1)
        checks.append(dict(step=int(key[0]), generation=int(key[1]), time=float(key[2]),
                           box=compare_samples(a[select],b[select]),
                           traced=compare_samples(a[select & inside],b[select & inside])))
    for step,time in ref[:,:2]:
        assert np.any((keys[:,0]==step) & (np.abs(keys[:,2]-time)<1.e-11))
    result = dict(reference=old,remap=new, samples=checks,
                  relative_iteration_change=new["iterations"]/old["iterations"]-1,
                  relative_elapsed_change=new["seconds"]/old["seconds"]-1,
                  maximum_relative_mass_change=float(np.max(np.abs(candidate[:,3]/gas[:,3]-1))),
                  maximum_relative_energy_change=float(np.max(np.abs(candidate[:,7]/gas[:,7]-1))),
                  maximum_relative_tracer_change=float(np.max(np.abs(candidate[:,21]/gas[:,21]-1))),
                  maximum_relative_rms_amplitude_change=float(np.max(np.abs(test[:,9]/ref[:,9]-1))))
    print(json.dumps(result,allow_nan=False,indent=2))


if __name__=="__main__":
    main()
