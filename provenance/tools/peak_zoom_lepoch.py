"""Audit the compact LCDM zoom at the uniform QUMOND endpoint."""
import json
import math
from pathlib import Path
import re
import sys

import h5py
import numpy as np

from lcdm_g434_metal_pair import initial_particles
from peak_eint_gate import reject_negative_internal_energy

target = float(sys.argv[1])
prior = json.loads(Path("first_step.json").read_text())
count = prior["total_cdm"]
nlevels=len(prior["particles_by_initial_level"])
assert nlevels in (6,7) and set(map(int,prior["particles_by_initial_level"]))==set(range(8,8+nlevels))
logs = [Path(f"rank_{i}.log").read_text() for i in range(8)]
reject_negative_internal_energy(logs)
ranks = initial_particles("".join(s.split("Initial mesh structure")[0] for s in logs), count)
log = logs[0]
for marker in ("Run completed", "FFTW3 CPU direct Poisson solver enabled", "FFT direct solve DONE",
               "RAR_SINK_TREE_APPEND_REBUILD_V1", "RAR_FRW_CLOCK", "[RAR_COOLING_LEVEL]"):
    if marker not in log:
        raise ValueError(marker)
if log.count("IC/namelist omega_b consistent:") < nlevels or "RAR_QUMOND_PUBLICATION_V1" in log:
    raise ValueError("IC or gravity mismatch")
parts = re.split(r"RAR_GLOBAL_INVENTORY_V1\s*(\w+)\s+", log)
phases = ["before_agn", "after_agn", "before_stellar_transport", "after_stellar_transport",
          "before_cooling", "after_cooling"]
steps = len(parts[1::2]) // 6
if steps < 2 or parts[1::2] != phases * steps + phases[:2]:
    raise ValueError("Unexpected source calls")
epochs = []
gas_errors = []
for i, block in enumerate(parts[2::2]):
    r = list(map(float, block.split()[:33]))
    if len(r) != 33 or not all(map(math.isfinite, r)) or r[0] != i // 6 or r[2] != 18:
        raise ValueError(f"Invalid inventory {i}")
    if r[22] != count or any(r[24:29]+r[30:]) or not math.isclose(r[23], prior["cdm_mass"], rel_tol=1e-8):
        raise ValueError(f"Unexpected particle inventory {i}: {r[22:]}")
    gas_errors.append(abs(r[3] / prior["gas_mass"] - 1))
    if gas_errors[-1] > 1e-5 or r[7] <= 0 or r[8] != 0 or not 0 < r[20] < r[3]:
        raise ValueError(f"Unexpected gas mass, energy, metals or tracer {i}")
    np.testing.assert_allclose(np.array(r[9:11])/r[3], [.76,.24], rtol=1e-5)
    if i % 6 == 0:
        epochs.append(r[1])
if min(np.diff(epochs)) <= 0 or not math.isclose(epochs[-1], target, rel_tol=1e-10):
    raise ValueError("Epoch mismatch")
calls = re.findall(r"\[RAR_COOLING_LEVEL\] level=\s*(\d+) step=\s*(\d+).*?nonfinite_cells=\s*(\d+)", log)
if {int(s) for l,s,n in calls if l == "8"} != set(range(steps)) or any(int(n) for l,s,n in calls):
    raise ValueError("Cooling coverage or nonfinite state")
with h5py.File("output_00001/data_00001.h5") as f:
    np.testing.assert_allclose(f["header"].attrs["aexp"], target, rtol=1e-10)
    masses = f["particles/mass"]
    if masses.shape != (count,):
        raise ValueError("Particle count changed")
    total = 0.
    for start in range(0, count, 500000):
        m = masses[start:start+500000]
        if not np.all(np.isfinite(m) & (m > 0)):
            raise ValueError("Invalid particle mass")
        total += m.sum(dtype=np.float64)
    np.testing.assert_allclose(total, prior["cdm_mass"], rtol=1e-7)
print(json.dumps(dict(steps=steps, epochs=epochs, initial_ranks=ranks, total_cdm=count,
                      cdm_mass=total, gas_mass=r[3], max_gas_mass_drift=max(gas_errors),
                      leaves=int(r[21]), tag_mass=r[20], cooling_calls=len(calls)), indent=2))
