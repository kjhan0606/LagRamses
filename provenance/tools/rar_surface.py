"""NGC 2403 restoring fields at fixed physical radii, independent of height.

Use only stellar light and gas density. No velocity or dispersion inputs.
Sample both laws from the same periodic reference solve for each disc.
All distances in kpc and accelerations in 1e-11 m/s^2.
"""
import json
import os
from itertools import product
from pathlib import Path

import numpy as np
from scipy.ndimage import map_coordinates

from ngc2403_fr02_periodic_boxes import KPC_CM, solve_disc

GRIDS = ((64, .125), (128, .125), (64, .0625))
MODELS = tuple(product((.10, .20, .40, .80), (.50, .70)))
Z = np.arange(2, 15) * .25
PHI = np.arange(64) * (np.pi / 32)


def sample(potential, radius, dx, length, time):
    # The source is symmetric under x, y, z reflections. Use even ghost
    # values on x and y. All vertical derivative stencils remain at z > 0.
    x, y = np.abs(np.cos(PHI)), np.abs(np.sin(PHI))
    xyz = np.stack(np.broadcast_arrays(
        radius[None, :, None]*x, radius[None, :, None]*y, Z[:, None, None]))
    index = xyz / dx - .5
    assert index[2].min() > 2 and index.max() < len(potential)-3

    def evaluate(step):
        pos = index.copy()
        pos[2] += step
        return map_coordinates(potential, pos, order=1, mode="reflect", prefilter=False)

    gradient = (8*(evaluate(1)-evaluate(-1)) - (evaluate(2)-evaluate(-2))) / (12*dx/64.)
    return gradient*length/(100*time**2)*1.e11


def main():
    if not __debug__ or "SLURM_JOB_ID" not in os.environ:
        raise RuntimeError("Use a Slurm compute job with assertions enabled")
    root = Path(__file__).resolve().parents[1]/"results"
    d = root/"rar_ngc2403_fr02_recovery_20261108/gate512"
    rays = root/"rar_direction_1760527/rays"
    meta = json.loads((rays/"snapshots.json").read_text())
    old = json.loads((root/"rar_vorder_1761004/heights/profiles.json").read_text())
    c = json.loads((d/"source_contract.json").read_text())
    stars, gas = (np.loadtxt(d/p, skiprows=1) for p in ("star_profile_code.dat", "hi_profile_code.dat"))
    length, time = c["unit_length_cm"], meta["newtonian05"]["unit_time_s"]
    assert all(v["unit_time_s"] == time for v in meta.values())
    assert abs(length/KPC_CM-64) < 1.e-12
    assert c["gas_scaleheight_kpc"] == .2 and .241 < c["star_exp_scaleheight_code"]*64 < .242
    control = np.sqrt(np.square([9.94, 8.94])-np.square([.5, 1.]))
    with np.load(rays/"sampled.npz") as data:
        # Reuse the tabulated *numbers* as cylindrical radii throughout.
        r = data["s"]
        np.testing.assert_allclose(PHI, data["phi"], rtol=0., atol=1.e-14)
    assert r.shape == (64,) and r[0] > 1 and np.all(np.diff(r) > 0.)
    radii = np.r_[r, control]
    grav, checked = {}, []
    output = np.empty((len(GRIDS), len(MODELS), 2, len(Z), len(radii), len(PHI)))
    for ig, (box, dx) in enumerate(GRIDS):
        for im, (h, ml) in enumerate(MODELS):
            contract = dict(c, gas_scaleheight_kpc=h, gas_exp_scaleheight_code=h/64)
            fields = []

            def capture(potential, vb):
                fields.append(sample(potential, radii, dx, length, time))

            masses, _, _ = solve_disc(stars, gas, contract, ml, round(box/(2*dx)), radii, time,
                                      int(os.environ["SLURM_CPUS_PER_TASK"]),
                                      dx=dx/64., sample_field=capture)
            np.testing.assert_allclose(masses, grav.setdefault((dx, ml), masses), rtol=3.e-12, atol=0.)
            a = np.stack(fields)
            assert a.shape == output[ig, im].shape and np.all(np.isfinite(a)) and a.min() > 0.
            # Check the same 2 positions in all 24 archived fields on 64 rays.
            prior, = [p for p in old if (p["box"],p["cell_kpc"],p["h"],p["ml"]) == (box,dx,h,ml)]
            np.testing.assert_allclose(masses, prior["masses"], rtol=3.e-12, atol=0.)
            test = np.stack([a[:,0,-2], a[:,2,-1]], axis=1)
            ref = np.array([prior["newtonian"], prior["qumond"]])
            checked.append(float(np.max(np.abs(test-ref))))
            assert checked[-1] < 1.e-10
            for j in (16, 32):
                np.testing.assert_allclose(np.roll(a,j,axis=-1), a, rtol=0.,atol=2.e-10)
            output[ig,im] = a
            print("grid, gas height, stellar M/L, old pair error", box,dx,h,ml,checked[-1],flush=True)

    assert len(checked) == len(old) == 24
    print("Restoring field shape, maximum previous-pair discrepancy", output.shape, max(checked))
    with Path("fields.npz").open("xb") as f:
        np.savez_compressed(f, radius=radii, control=control, z=Z, phi=PHI,
                            grids=GRIDS, models=MODELS, newtonian=output[:,:,0], qumond=output[:,:,1])


if __name__ == "__main__":
    main()
