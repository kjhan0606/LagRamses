"""Verify the common q_PP stellar tables and the two distinct restart policies."""
import hashlib
import json
import sys
from pathlib import Path

import h5py
import numpy as np


def read(name):
    return json.loads(Path(name + ".json").read_text())


def digest(values):
    return hashlib.sha256(values.astype("<f8", copy=False).tobytes()).hexdigest()


def source(values, branch, ref):
    # phase0_source_identity appends restart metadata after the full Pop III table.
    common = ref["l"]["length"]
    start = ref["q"]["length"]
    assert common - start == 1593
    assert values.ndim == 1 and np.isfinite(values).all()
    assert digest(values[:start]) == ref["q"]["digest"]
    np.testing.assert_array_equal(values[start:start+7], [14, 2, 120, 7, 7, 120, 12])
    assert digest(values[:common]) == ref["l"]["digest"]
    policy = [15, 1] if branch == "q" else [
        16, 1, 8, 8, 22, 1, 18, 22, .5, .5, 3.83573328362753845e-13, 1, .15, 1, 0, 1, 1, 1, 1, 1
    ]
    np.testing.assert_array_equal(values[common:], policy)
    return dict(shared_count=common, shared_digest=digest(values[:common]),
                primordial_count=common-start, primordial_digest=digest(values[start:common]),
                restart_policy=values[common:].tolist())


def particle_inventory(snapshot):
    """Count active star particles independently of the cumulative birth counter."""
    p = snapshot["particles"]
    n = int(np.asarray(p.attrs["npart_total"]).item())
    for name in ("ptypep", "identity", "birth_epoch", "mass", "mp0"):
        if p[name].shape != (n,):
            raise ValueError(f"particle field {name} has the wrong length")
    stars = nonzero_epochs = 0
    current_mass = initial_mass = 0.
    for first in range(0, n, 500000):
        sl = slice(first, first + 500000)
        epoch = p["birth_epoch"][sl]
        if not np.isfinite(epoch).all():
            raise ValueError("nonfinite particle birth epoch")
        nonzero_epochs += int(np.count_nonzero(epoch))
        selected = p["ptypep"][sl] == 1
        if not selected.any():
            continue
        mass = p["mass"][sl][selected]
        initial = p["mp0"][sl][selected]
        if not (np.isfinite(mass).all() and np.isfinite(initial).all()
                and (mass >= 0).all() and (initial > 0).all()
                and (p["identity"][sl][selected] > 0).all()):
            raise ValueError("invalid active stellar particle")
        stars += int(selected.sum())
        current_mass += float(mass.sum(dtype=np.float64))
        initial_mass += float(initial.sum(dtype=np.float64))
    return dict(particles=n, active_stars=stars,
                cumulative_births=int(np.asarray(p.attrs["nstar_tot"]).item()),
                sinks=int(np.asarray(snapshot["sinks"].attrs["nsink"]).item()),
                nonzero_particle_epochs=nonzero_epochs,
                active_stellar_mass_code=current_mass, active_initial_stellar_mass_code=initial_mass)


def check_prestellar(snapshot, expected_particles):
    inventory = particle_inventory(snapshot)
    if (inventory["particles"] != expected_particles or any(inventory[k] for k in
            ("active_stars", "cumulative_births", "sinks", "nonzero_particle_epochs"))):
        raise ValueError("checkpoint differs from the pre-stellar reference")
    return inventory["particles"]


def check(branch, segment=False, later=False):
    assert branch in ("q", "l")
    summary = read("summary")
    ref = read("reference")
    num = "00003" if later else "00002" if segment else "00001"
    target = .01387312356273937 if later else .011699877790578905 if segment else ref[branch]["epoch"]
    with h5py.File(f"output_{num}/data_{num}.h5") as f:
        h = f["header"].attrs
        assert h["nlevelmax"].item() == h["rar_early_gas_level"].item() == 22
        assert h["rar_early_gas_cut"].item() == .5
        assert f["sinks"].attrs["nsink"].item() == 0
        p = f["particles"]
        assert p.attrs["stellar_source_model_enabled"].item() == 1
        record = source(p["stellar_source_model_values"][:], branch, ref)
        epoch = h["aexp"].item()
        np.testing.assert_allclose(epoch, target, rtol=1e-11, atol=0)
        step = h["nstep_coarse"].item()
        n = check_prestellar(f, ref[branch]["particles"])
        if branch == "q":
            assert step == summary["checkpoint_step"] == (320 if later else 160 if segment else 8)
            assert h["qumond_source_mode"].item() == 127
            for kind in ("particle", "sink"):
                assert h[f"qumond_{kind}_cloud_width"].item() == 2.**-21
        else:
            assert step == summary["steps"] and n == summary["total_cdm"]
        if branch=="l" and not segment:
            partner = read("partner")
            assert partner["model"] == "q"
            np.testing.assert_allclose(epoch, partner["epoch"], rtol=1e-11, atol=0)
            for key in ("shared_count", "shared_digest", "primordial_count", "primordial_digest"):
                assert record[key] == partner[key]
            record["paired_epoch_difference"] = epoch - partner["epoch"]
        record.update(epoch=epoch, model=branch, step=step, particles=n, sinks=0,
                      early_gas_level=22, early_gas_cut=.5)
        return record


if __name__ == "__main__":
    if sys.argv[1:2] == ["--particles"] and len(sys.argv) == 3:
        with h5py.File(sys.argv[2], "r") as snapshot:
            result = particle_inventory(snapshot)
    else:
        assert sys.argv[2:] in ([], ["160"], ["320"])
        result = check(sys.argv[1], len(sys.argv)==3, sys.argv[2:]==["320"])
    print(json.dumps(result, indent=2, allow_nan=False))
