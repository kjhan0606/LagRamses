"""Exercise the submitted postprocessor with two synthetic tracer leaves."""
from pathlib import Path
from unittest.mock import patch

import numpy as np

import g451_torque as t


def fake_field(path, model, prior, native, observer):
    # r = +/- 10 kpc along x and u = +/- 0.5 km/s along y, after bulk subtraction.
    # The two selected leaves have different densities and equal tracer mass.
    # The ignored slots contain NaNs to expose an indexing error.
    x = np.array([[-.01, 0., 0.], [.01, 0., 0.]])
    density = np.array([2., 8.])
    u = np.array([[.0, -4.e-6, .0], [.0, 4.e-6, .0]])
    g = np.array([[2.e-6, -6.e-6, .0], [-2.e-6, 6.e-6, .0]])
    def insert(values):
        f = np.full(8, np.nan)
        f[[2, 5]] = values
        return f
    gas = {f"uold_{d+2}": insert(density*u[:, d]) for d in range(3)}
    force = {f"f_{d+1}": insert(g[:, d]+.002) for d in range(3)}
    f = {"hydro":{"level_12":gas}}
    if model == "q":
        f["gravity"] = {"level_12":force}
    observer.leaves(f, "level_12", slice(2, 7), np.array([0, 3]), x, np.ones(2), density)
    for n in (128, 256):
        observer.field(n, "total", .5*x, g)
        observer.field(n, "gas_newton", .5*x, g/4)
        if model == "l":
            observer.field(n, "cdm", .5*x, .75*g)
    return dict(a=.02, z=49., step=2, H_code=.08, r2=.0001, native=.03125)


if __name__ == "__main__":
    gas = dict(mass=2., cells=2, negative_mass_fraction=0., outside_fraction=0.,
               centre_kpc=[0., 0., 0.], bulk_kms=[0., 0., 0.], j_xyz=[0., 0., 5.])
    with patch.object(t.gravity, "sample", fake_field), patch.object(t.gravity, "read_info", return_value={"H0":50.}):
        for m in "lq":
            fit = dict(epoch="toy", model=m, status="gas", aexp=.02, H_kms_kpc=10., all_tag=gas)
            row = t.sample(Path("data_00002.h5"), fit, None, None)
            t.close(row["j"], [0., 0., 5.])
            rates = row["dj_dln_a_gravity"]
            t.close(rates["256_total"], [0., 0., 93.75])
            t.close(rates["128_cdm" if m == "l" else "128_extra"], [0., 0., 70.3125])
            if m == "q":
                t.close(rates["native_q"], rates["256_total"], atol=1.e-11)
    print("PASS noncontiguous tracer leaves, density conversion, native acceleration, source split and dln(a) time unit")
