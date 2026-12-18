"""Compare the compiled AMR operator with independent sparse and FFT solutions."""
import json
from pathlib import Path
import subprocess

import numpy as np

import ddo52_amr_extent as disc

n = disc.N
prior = json.loads(Path(f"extent{n}.json").read_text())
results = []
maps = ("natural", "robust")
sources = [disc.density(key) for key in maps]
for radius, height in ((6, 1), (8, 1), (6, 2), (8, 2)):
    rows = disc.mesh(radius, height)
    ids = disc.owner(rows, n)
    print("MESH", n, radius, height, len(rows), flush=True)
    with open("leaves.bin", "wb") as stream:
        np.array([len(rows), disc.LEVEL], dtype=np.int32).tofile(stream)
        np.array([disc.A0, disc.COEFF]).tofile(stream)
        rows[:, 1].astype(np.int32).tofile(stream)
        rows[:, 2:5].tofile(stream)
        for rho in sources:
            avg = np.bincount(ids.ravel(), weights=rho.ravel()) / (n * rows[:, 5])**3
            np.testing.assert_allclose(avg @ rows[:, 5]**3, rho.mean(), rtol=1e-12)
            avg.tofile(stream)
    subprocess.run(["srun", "--mpi=pmi2", "-n1", "./native"], check=True)
    fields = np.fromfile("forces.bin").reshape(2, 2, len(rows), 3)
    for key, pair in zip(maps, fields, strict=True):
        ref = prior["cases"][len(results)//2]
        if (radius, height, key, len(rows)) != tuple(ref[k] for k in ("radius", "height", "map", "leaves")):
            raise ValueError("Reference mesh mismatch")
        for k, field in enumerate(pair):
            sample = disc.rings(lambda j: field[ids, j])
            g = np.array(sample["g_over_a0"])
            # a0 = 1.2e-8 cm/s^2. Radii in kpc at D = 10.3 Mpc.
            r = np.array([36, 72, 108]) * 10300 * np.pi / 648000
            speed = np.sqrt(g * 1.2e-8 * r * 3.0856775814913673e21) / 1e5
            record = dict(map=key, radius=radius, height=height, field=("Newton", "QUMOND")[k],
                          speed_kms=speed.tolist(), contrast_dex=sample["bend"])
            for name, control in (("sparse", ref["amr"]), ("matched", ref["matched"]),
                                  ("uniform", prior["uniform"][key])):
                record[name] = dict(speed_ratio_minus_one=(np.sqrt(g / control[k]["g_over_a0"]) - 1).tolist(),
                                    contrast_difference_dex=sample["bend"] - control[k]["bend"])
            results.append(record)
            print(key, k, record["sparse"], flush=True)
    del ids
Path(f"native{n}.json").write_text(json.dumps(results, indent=2, allow_nan=False))
