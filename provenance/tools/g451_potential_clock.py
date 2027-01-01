"""Check the refreshed native potential on the same G451 cells and time slice."""

import json
from pathlib import Path
import sys

import numpy as np

from g451_force_clock_check import collect, verify


def compare(root, ranks):
    meta = json.loads((root / "geometry.json").read_text())
    before, after, dt, keys, potential = collect(root, meta, ranks, potential=True)
    audit = verify(np.load(root / "checkpoint_sample.npy"), before, after, dt)
    reference = np.load(root / "checkpoint_phi.npy")
    if reference.shape != potential[0].shape or not np.isfinite(reference).all():
        raise ValueError("Invalid checkpoint potential")
    restore_difference = potential[0] - reference
    difference = potential[1] - reference
    levels = {}
    for level in np.unique(keys[:, 0]):
        inside = keys[:, 0] == level
        change = difference[inside]
        centred = change - change.mean()
        original = reference[inside] - reference[inside].mean()
        rms = np.sqrt(np.mean(original**2))
        difference_rms = np.sqrt(np.mean(centred**2))
        levels[str(level)] = dict(
            samples=int(inside.sum()), offset_code=float(change.mean()),
            max_abs_restored_minus_checkpoint_code=float(np.abs(restore_difference[inside]).max()),
            potential_difference_rms_code=float(difference_rms),
            potential_difference_rms_km2_s2=float(difference_rms * meta["vel_kms"]**2),
            relative_potential_difference_rms=float(difference_rms / rms) if rms else None)
    return dict(a=meta["a"], redshift=1 / meta["a"] - 1, step=meta["step"], audit=audit, levels=levels)


if __name__ == "__main__":
    print(json.dumps(compare(Path.cwd(), int(sys.argv[1])), indent=2, allow_nan=False))
