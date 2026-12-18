"""Decompose the change in enclosed gas mass at fixed comoving coordinates."""
import json
import sys
from pathlib import Path

import numpy as np
from scipy.fft import irfftn, rfftn, set_workers

from g434_matched_density import snapshot_density
from g434_matched_thermal import N, refmap

interval = sys.argv[1]
assert interval in ("early", "late")
early = interval == "early"
reference = np.loadtxt("direct.tsv")
idx = tuple(reference[:, :3].astype(int).T)
assert reference.shape == (512, 11) and not reference[0, :3].any()
mask, _ = refmap(Path("mask"))
assert mask.sum() == 15116 and N == 256
window = np.conj(rfftn(mask.astype(float))) / mask.sum()
k = np.rint(N*np.fft.fftfreq(N)).astype(int)
low = k[:, None, None]**2 + k[None, :, None]**2 + np.arange(N//2+1)**2 <= 1


def enclosed(path):
    delta, h = snapshot_density(path)
    modes = rfftn(delta) * window
    field = irfftn(modes)
    np.testing.assert_allclose(field[0, 0, 0], delta[mask.astype(bool)].mean(), atol=1e-14, rtol=0)
    assert field.min() > -1 and np.isfinite(field).all()
    sums = []
    coords = np.argwhere(mask)
    for j, shift in enumerate(reference[:, :3].astype(int)):
        pos = tuple(((coords+shift)%N).T)
        assert mask[pos].sum() == reference[j, 3]
        sums.append(delta[pos].mean())
    np.testing.assert_allclose(field[idx], sums, atol=1e-14, rtol=0)
    return field, h


def describe(x):
    target = x[0, 0, 0]
    assert np.isfinite(x).all()
    return dict(target=target, lower=int((x < target).sum()), negative=int((x < 0).sum()),
                rms=np.sqrt(np.mean(x*x)))


def split(x):
    # The numerator is linear in the gas density, unlike the fractional growth.
    modes = rfftn(x)
    modes[~low] = 0
    fundamental = irfftn(modes)
    short = x - fundamental
    np.testing.assert_allclose(np.mean(x*x), np.mean(fundamental**2)+np.mean(short**2), rtol=1e-11, atol=0)
    return dict(all_modes=describe(x), mean_and_fundamental=describe(fundamental),
                shorter=describe(short), sign_change=int((x*short < 0).sum()))


report = dict(interval=interval, translations=N**3)
epochs = (.01046884562391525, .01151114804179476, .01501900754072518)
change, growth = {}, {}
with set_workers(2):
    for i, model in enumerate(("Q", "N")):
        start, a = enclosed(sys.argv[2+2*i])
        end, b = enclosed(sys.argv[3+2*i])
        np.testing.assert_allclose([a["aexp"], b["aexp"]], epochs[:2] if early else epochs[1:],
                                   rtol=1e-11, atol=0)
        for key in ("omega_m", "omega_b", "h0", "boxlen_ini", "gas_mass_code"):
            np.testing.assert_allclose(a[key], b[key], rtol=1e-10, atol=0)
        np.testing.assert_allclose(a["omega_m"], a["omega_b"], rtol=1e-6)
        if i:
            for key in a:
                np.testing.assert_allclose(a[key], report["Q"]["start"][key], rtol=1e-10, atol=0)
        mass_ratio = b["gas_mass_code"]/a["gas_mass_code"]
        change[model] = end*mass_ratio - start + (mass_ratio-1)
        growth[model] = change[model]/(1+start)
        if early:
            np.testing.assert_allclose(growth[model][idx], reference[:, 6+i], atol=2e-14, rtol=1e-9)
        elif model == "Q":
            history = np.loadtxt("later.tsv")
            np.testing.assert_array_equal(history[:, :4], reference[:, :4])
            np.testing.assert_allclose(growth[model][idx], history[:, 4], atol=2e-14, rtol=1e-9)
        report[model] = dict(start=a, end=b, fractional=describe(growth[model]),
                             change_per_mean_mass=split(change[model]))
    report["difference_per_mean_mass"] = split(change["Q"]-change["N"])
    q, n = growth["Q"], growth["N"]
    report["fractional_difference"] = describe(q-n)
    report["same_sign_larger_amplitude_Q"] = int(((q*n > 0) & (abs(q)>abs(n))).sum())
    report["opposite"] = int((q*n < 0).sum())
    report["target_ratio"] = q[0,0,0]/n[0,0,0]
    np.savetxt("positions.tsv", np.column_stack((reference[:,:4], q[idx], n[idx])),
               delimiter="\t", header="dx dy dz overlap Q N")
print(json.dumps(report, indent=2, allow_nan=False))
