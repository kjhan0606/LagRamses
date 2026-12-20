"""Relate early gravity and mass flux to the change in enclosed gas mass."""
import json
from pathlib import Path
import sys

import h5py
import numpy as np

from g434_matched_density import snapshot_density
from g434_matched_thermal import N, refmap
from g434_matched_velocity import snapshot_gas_moments
from g434_resolve import A0, EPOCH, check, restrict, test
from qumond_remap_fft import uniform
from ramses_snapshot_units import M_PER_KPC, physical_units

FIRST = .011511148041794756
MYR = 31557600.e6


def compression(vec, dx):
    # Minus the divergence. A uniform acceleration gives zero compression.
    return sum((np.roll(x, 1, i)-np.roll(x, -1, i))/(2*dx) for i, x in enumerate(vec))


def remove_box_waves(x):
    """Subtract the DC and the six fundamental Fourier coefficients."""
    n = len(x)
    y = x-x.mean()
    for i in range(3):
        axes = tuple(j for j in range(3) if i != j)
        line = y.mean(axis=axes)
        phase = np.exp(2j*np.pi*np.arange(n)/n)
        fundamental = 2*np.real(phase*np.vdot(phase, line)/n)
        y -= np.expand_dims(fundamental, axis=axes)
    return y


def sample(x, coords, offsets):
    # Repeated level-7 indices weight partially covered cells by the
    # number of their level-8 children included in the original mask.
    ratio = N//len(x)
    assert ratio in (1, 2) and not (offsets % ratio).any()
    ix = (coords//ratio).T
    return np.array([x[tuple((ix+shift[:, None]) % len(x))].mean()
                     for shift in offsets//ratio])


def summarize(x, y, selected):
    u, v = x[selected], y[selected]
    assert np.isfinite([u, v]).all() and u.std() > 0 and v.std() > 0
    return dict(target=float(x[0]), sign_agreement=int(np.sum(u*v > 0)),
                pearson=float(np.corrcoef(u, v)[0, 1]), count=len(u))


def tests():
    test()
    n = 16
    k = 2*np.pi/n
    x, y, z = np.indices((n,)*3)
    check(remove_box_waves(2+np.cos(k*x)+np.sin(k*y)+np.cos(k*z)+np.sin(2*k*x)),
          np.sin(2*k*x), atol=1e-13)
    check(compression([np.sin(k*x), y*0+1., z*0-4.], 1.), -np.cos(k*x)*np.sin(k), atol=1e-14)


def read(early, late, mond):
    for snap, step, epoch in ((early, 72, FIRST), (late, 195, EPOCH)):
        with h5py.File(snap) as f:
            a = f["header"].attrs
            assert a["qumond_force_enabled"].item() == int(mond)
            assert a["nstep_coarse"].item() == a["qumond_source_generation"].item() == step
            assert a["qumond_previous_step"].item() == step-1
            assert a["qumond_sync_schema"].item() == 2
            check(a["aexp"].item(), epoch, rtol=1e-12, atol=0)
            if mond:
                check(np.ravel(a["qumond_accelerations"]), [100*A0, 0, 0, 0], rtol=1e-13, atol=0)
            if "particles" in f:
                assert f["particles"].attrs["npart_total"].item() == 0
    moments, head = snapshot_gas_moments(early)
    units = physical_units(early, head["aexp"], head["box_mpc_h"], head["h0"], head["omega_m"])
    assert early.with_name("info_"+early.stem.split("_")[1]+".txt").is_file()
    final, meta = snapshot_density(late)
    for name in ("omega_m", "omega_b", "h0"):
        check(meta[name], head[name], atol=0, rtol=1e-12)
    check(head["omega_m"], head["omega_b"], rtol=1e-7, atol=0)
    check(head["box_mpc_h"], meta["boxlen_ini"], rtol=1e-12, atol=0)
    initial_mass = moments[0].sum()
    check(meta["gas_mass_code"], initial_mass, rtol=1e-11, atol=0)
    moments *= N**3
    delta = moments[0]/initial_mass-1
    gain = (1+final)*(meta["gas_mass_code"]/initial_mass)-1-delta
    length = units.box_kpc*M_PER_KPC
    coeff = 1.5*head["omega_m"]*head["aexp"]*length/units.time_seconds**2
    return moments, delta, gain, dict(length_m=length, coeff=coeff, **head)


def forces(moments, meta, n):
    if n == 128:
        moments = restrict(moments)
    box = meta["length_m"]
    coeff = meta["coeff"]
    rho = moments[0]
    # -div(rho v)/mean(rho) is the instantaneous rate of change of
    # density contrast at fixed comoving coordinates in proper time.
    flux = compression(moments[1:4], box/n)*(1000*MYR/rho.mean())
    # uniform returns positive potential gradients. Reverse the sign
    # before computing -div(g), which is positive for convergence.
    gn, gq = uniform(rho, coeff, A0)
    return dict(flux=flux, newton=-compression(gn, box/n)*MYR**2,
                qumond=-compression(gq, box/n)*MYR**2)


def main(q1, q2, n1, n2):
    tests()
    mask, _ = refmap(Path("mask"))
    coords = np.argwhere(mask)
    assert len(coords) == 15116
    ref = np.loadtxt("positions.tsv")
    shifts = np.indices((8,)*3).reshape(3, -1).T*32
    np.testing.assert_array_equal(shifts, ref[:, :3])
    overlap = np.array([mask[tuple(((coords+s) % N).T)].sum() for s in shifts])
    np.testing.assert_array_equal(overlap, ref[:, 3])
    selected = overlap == 0
    assert not selected[0] and selected.any()
    results = dict(disjoint=int(selected.sum()), units="flux in Myr^-1, compression in Myr^-2",
                   scope="Translated windows in one periodic box. No independent galaxy count.")
    data = {}
    for key, x in (("Q", read(q1, q2, True)), ("N", read(n1, n2, False))):
        data[key] = x
        results[key] = x[-1]
        for name in x[-1]:
            check(x[-1][name], data["Q"][-1][name], rtol=1e-11, atol=0)
    for n in (128, 256):
        fields = {}
        def store(name, x):
            fields[name] = sample(x, coords, shifts)
            fields[name+"_short"] = sample(remove_box_waves(x), coords, shifts)
        for key, (mom, delta, growth, meta) in data.items():
            # Keep the same measured 256^3 mass changes at both force resolutions.
            store(key+"_delta", delta)
            store(key+"_gain", growth)
            fractional = fields[key+"_gain"]/(1+fields[key+"_delta"])
            check(fractional, ref[:, 4 if key == "Q" else 5], atol=2e-13, rtol=1e-8)
            for field, value in forces(mom, meta, n).items():
                store(key+"_"+field, value)
        out = {}
        for suffix in ("", "_short"):
            def get(k):
                return fields[k+suffix]
            y = get("Q_gain")-get("N_gain")
            direct = get("N_qumond")-get("N_newton")
            changed = get("Q_qumond")-get("N_qumond")
            total = get("Q_qumond")-get("N_newton")
            check(direct+changed, total, rtol=1e-10, atol=1e-18)
            probes = dict(initial_contrast_Q=get("Q_delta"), initial_contrast_N=get("N_delta"),
                          flux_difference=get("Q_flux")-get("N_flux"),
                          compression_difference=total, fixed_N=direct, density_under_Q=changed,
                          fixed_Q=get("Q_qumond")-get("Q_newton"),
                          density_under_N=get("Q_newton")-get("N_newton"))
            row = {k:summarize(v, y, selected) for k, v in probes.items()}
            row.update(target_Q_gain=get("Q_gain")[0], target_N_gain=get("N_gain")[0],
                       target_difference=y[0], target_Q_compression=get("Q_qumond")[0],
                       target_N_compression=get("N_newton")[0],
                       target_Q_flux=get("Q_flux")[0], target_N_flux=get("N_flux")[0])
            out["shorter" if suffix else "all"] = row
        results[n] = out
        np.savetxt(f"windows_{n}.tsv", np.column_stack([ref[:, :4], *fields.values()]),
                   delimiter="\t", header="dx dy dz overlap "+" ".join(fields))
    print(json.dumps(results, indent=2, allow_nan=False))


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))
