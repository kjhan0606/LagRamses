"""Recompute periodic accelerations at one epoch from the Group 434 mass fields."""
import json
from pathlib import Path
import sys

import h5py
import numpy as np

from g434_matched_thermal import N, refmap
from qumond_remap_fft import uniform
from ramses_snapshot_units import M_PER_KPC, physical_units
from rar_zoom_source import deposit, leaf_grid

A0 = 1.2e-10  # m s^-2
EPOCH = 0.015019007540725183
ZERO = np.zeros(3, dtype=int)
check = np.testing.assert_allclose


def source(path, mask, stats, mond):
    with h5py.File(path) as h:
        a = h["header"].attrs
        epoch, om, ob, h0, box = (a[k].item() for k in
                                  ("aexp", "omega_m", "omega_b", "h0", "boxlen_ini"))
        assert a["levelmin"].item() == 8 and a["boxlen"].item() == 1
        assert a["nboundary"].item() == 0 and a["nlevelmax"].item() <= 13
        check(epoch, EPOCH, rtol=1e-12, atol=0)
        check([om, ob], [.0493017 if mond else .315, .0493017], rtol=1e-7, atol=0)
        if mond:
            for k, v in dict(qumond_force_enabled=1, qumond_mond_type=1, qumond_mu_type=1,
                             qumond_source_generation=195, nstep_coarse=195).items():
                assert a[k].item() == v
            check(np.ravel(a["qumond_accelerations"]), [100*A0, 0, 0, 0], rtol=1e-13, atol=0)
        units = physical_units(path, epoch, box, h0, om)
        assert path.with_name(path.name.replace("data_", "info_").replace(".h5", ".txt")).is_file()
        check([epoch, om, ob, h0, units.box_kpc],
              [stats[k] for k in ("aexp", "omega_m", "omega_b", "h0", "physical_box_kpc")],
              rtol=1e-11, atol=0)
        gas = leaf_grid(h, ZERO, 8, N)
        check(gas[mask].sum(), stats["regions"]["initial_zoom_mask"]["gas_mass_code"],
              rtol=1e-9, atol=0)
        check(gas.sum(), ob/om, rtol=3e-6, atol=0)
        count = h["particles"].attrs["npart_total"].item() if "particles" in h else 0
        assert count == (0 if mond else 75559226)
        dark = None
        if count:
            dark = np.zeros_like(gas)
            p = h["particles"]
            assert all(p[k].shape == (count,) for k in ("mass", "ptypep", "x_1", "x_2", "x_3"))
            deposited = 0.
            for start in range(0, count, 262144):
                sl = slice(start, start+262144)
                m = p["mass"][sl]
                assert np.all(m > 0) and np.all(p["ptypep"][sl] == 0)
                xyz = np.column_stack([p[f"x_{d}"][sl] for d in (1, 2, 3)])
                deposited += deposit(dark, xyz, m, ZERO, 8)
            check(dark.sum(), deposited, rtol=2e-12, atol=0)
            check(deposited, 1-ob/om, rtol=3e-6, atol=0)
            dark *= N**3
        # Code density is in units of the cosmic mean matter density.
        # Convert the acceleration, including the Poisson factor, before applying nu.
        coeff = 1.5*om*epoch*units.box_kpc*M_PER_KPC/units.time_seconds**2
        meta = dict(aexp=epoch, omega_m=om, omega_b=ob, box_kpc=units.box_kpc, h0=h0,
                    gas_mass_code=float(gas.sum()), particles=int(count),
                    poisson_scale_m_s2=coeff, step=int(a["nstep_coarse"].item()))
    return gas*N**3, dark, meta


def restrict(x):
    n = x.shape[-1]//2
    return x.reshape(*x.shape[:-3], n, 2, n, 2, n, 2).mean(axis=(-1, -3, -5))


def solve(gas, dark, coeff, mask):
    # The FFT routine returns gradients. Peculiar acceleration is minus the gradient.
    newton, mond = uniform(gas, coeff, A0)
    fields = {"gas_newton": newton, "gas_qumond": mond}
    if dark is not None:
        fields["gas_plus_cdm_newton"] = uniform(gas+dark, coeff, 0.)[0]
    result = {}
    for key, grad in fields.items():
        vec = np.stack([restrict(x)[mask] if len(x) == N else x[mask] for x in grad])
        assert np.isfinite(vec).all()
        result[key] = -vec
    return result


def rms(v):
    return float(np.sqrt(np.mean(np.sum(v*v, axis=0))))


def summary(v):
    return dict(rms=rms(v), mean=v.mean(axis=1).tolist(),
                centered_rms=rms(v-v.mean(axis=1, keepdims=True)))


def measure(q, lcdm=None):
    fields = {f"Q_{k}": v for k, v in q.items()}
    fields["Q_excess"] = q["gas_qumond"]-q["gas_newton"]
    if lcdm is not None:
        fields.update({f"L_{k}": v for k, v in lcdm.items()})
        standard = lcdm["gas_plus_cdm_newton"]
        fixed = lcdm["gas_qumond"]-standard
        redistribution = q["gas_qumond"]-lcdm["gas_qumond"]
        total = q["gas_qumond"]-standard
        check(total, fixed+redistribution, rtol=1e-12, atol=1e-24)
        fields.update(L_cdm=standard-lcdm["gas_newton"], fixed_gas=fixed,
                      changed_gas=redistribution, endpoint_difference=total)
    return fields

def test():
    n = 16
    grid = np.zeros((n,)*3)
    deposit(grid, np.array([[0., 0., 0.]]), np.array([1.]), ZERO, 4)
    assert grid.sum() == 1 and grid[-1, -1, -1] == grid[0, 0, 0] == .125
    assert np.count_nonzero(grid) == 8 and restrict(grid).sum() == .125
    # A single periodic plane wave has an analytic discrete solution on faces.
    angle = 2*np.pi/n
    wave = np.arange(n)*angle
    grid[:] = (1+.25*np.cos(wave))[:, None, None]
    gn, gq = uniform(grid, A0, A0)
    face = A0*.25*np.sin(wave+angle/2)/(2*n*np.sin(angle/2))
    boosted = face*(.5+np.sqrt(.25+A0/abs(face)))
    for g, f in ((gn, face), (gq, boosted)):
        check(g[0][:, 0, 0], (f+np.roll(f, 1))/2, rtol=1e-11, atol=1e-24)
        check(g[1:], 0, atol=1e-24)
    flat = uniform(np.ones_like(grid), A0, A0)
    check(flat, 0, atol=0)
    check(uniform(grid, A0, 0.)[1], gn, atol=1e-24)
    # Equal sources cancel the change in distribution, even with nonzero CDM.
    q = dict(gas_newton=np.array(gn).reshape(3, -1), gas_qumond=np.array(gq).reshape(3, -1))
    f = measure(q, dict(q, gas_plus_cdm_newton=2*q["gas_newton"]))
    check(f["changed_gas"], 0, atol=0)
    check(f["endpoint_difference"], f["fixed_gas"], atol=0)


def main(m1, m2, thermal, qpath, *paths):
    test()
    mask, reg = refmap(m1)
    other, reg2 = refmap(m2)
    np.testing.assert_array_equal(reg, reg2)
    np.testing.assert_array_equal(mask, other)
    mask = mask.astype(bool)
    common = restrict(mask) == 1
    ref = json.loads(thermal.read_text())
    assert int(mask.sum()) == ref["mask_cells"] == 15116 and common.any()
    assert len(paths) <= 1
    sources = [source(qpath, mask, ref["QUMOND"], True)]
    if paths:
        sources.append(source(paths[0], mask, ref["LCDM"], False))
        for key in ("aexp", "box_kpc", "h0"):
            check(sources[0][2][key], sources[1][2][key], rtol=1e-11, atol=0)
    results = {}
    for n in (128, 256):
        inputs = []
        for gas, dark, header in sources:
            if n == 128:
                gas = restrict(gas)
                dark = None if dark is None else restrict(dark)
            inputs.append(solve(gas, dark, header["poisson_scale_m_s2"], common))
        results[n] = measure(*inputs)
    diffs = {}
    for k, fine in results[256].items():
        shift = results[128][k]-fine
        diffs[k] = dict(fine=summary(fine), coarse=summary(results[128][k]),
                        coarse_minus_fine=summary(shift), fractional_rms_shift=rms(shift)/rms(fine))
    return dict(units="m s^-2", a0=A0, parent_cells=int(mask.sum()), complete_octets=int(common.sum()),
                common_cell_kpc=sources[0][2]["box_kpc"]/128,
                sources=dict(zip(("Q", "L")[:len(sources)], [s[2] for s in sources], strict=True)),
                fields=diffs, tests="periodic CIC, plane wave, uniform mass, Newtonian limit, identical gas",
                scope="Periodic fixed snapshots. Both solves compared on complete level-7 cells. "
                      "Mesh sensitivity only. Different expansion, ICs and hydro settings.")


if __name__ == "__main__":
    print(json.dumps(main(*map(Path, sys.argv[1:])), indent=2, allow_nan=False))
