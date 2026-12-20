"""Joint velocity predictions at fixed sky offsets, without measured velocities."""
import json
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, ".")
import task as beam
from fixed import ARCSEC, G, KPC, PRIORS, halo_inputs, nfw, quantiles, read, write


def errors(q, h):
    """Maximum fractional error with and without a single velocity factor."""
    assert np.isfinite([q, h]).all() and min(q.min(), h.min()) > 0
    ratio = h/q
    high, low = ratio.max(1), ratio.min(1)
    scale = 2/(high+low)
    fixed = abs(ratio-1).max(1)
    shape = (high-low)/(high+low)
    np.testing.assert_allclose(abs(scale[:, None]*ratio-1).max(1), shape, atol=2e-15)
    assert np.all(shape <= fixed+2e-15)
    return fixed, shape, scale


def kernel(x, gas, geo, meta, width):
    # Under a change of beam units both offsets and the radial grid rescale.
    old = beam.R
    try:
        beam.R = old/width
        return beam.kernels(x/width, gas, geo, meta, 256)
    finally:
        beam.R = old


def main():
    q = np.array([[2., 4., 8.], [2., 4., 8.]])
    h = np.array([[1., 2., 4.], [1., 4., 12.]])
    np.testing.assert_allclose(errors(q, h), [[.5, .5], [0, .5], [2, 1]])
    meta = beam.one("DR1_maps")
    beam.beam = float(meta["beam_major_arcsec"])
    profiles, old = read("profile"), read("beam")
    donors = halo_inputs()
    assert set(donors) == {"m11i", "m11e", "m11h", "m11d", "m11b"}
    draws = np.load("draws.npz", allow_pickle=False)
    order = json.loads(Path("contract.json").read_text())["candidate_order"]
    rows, comparison = [], []
    for prior in PRIORS:
        tag = "candidate"+str(order.index(beam.NAME))+"_"+prior+"_"
        distance = draws[tag+"distance_mpc"]
        radius = draws[tag+"radius_kpc"]
        np.testing.assert_allclose(radius, distance[:, None]*beam.R*beam.beam*1e3/ARCSEC, rtol=1e-10)
        assert radius.shape == (4096, 3) and np.all((radius > 0) & (radius <= 20))
        stellar = beam.one("stellar", prior=prior, template_lines="1")
        mass = distance**2*float(stellar["enclosed_stellar_mass_per_DA_Mpc2"])
        for case in ("fine", "baseline", "half_beam", "half_finer", "within_stars", "g_outer", "z_outer"):
            mesh = "baseline" if case == "baseline" else "fine"
            selected = [p for p in profiles if p["prior"] == prior and p["mesh"] == mesh]
            x, gas, b, q = np.array([[float(p[k]) for k in ("r_beam","sigma_hi","gbar","gQ")]
                                    for p in selected]).T
            np.testing.assert_array_equal(x, np.arange(1, 321)/64)
            idx = beam.CENTRES
            np.testing.assert_array_equal(x[idx], beam.R)
            if case == "within_stars":
                gas[x > 3] = 0  # Emission mask only, no change to the gravity source.
            step = 1 if case == "half_finer" else 2
            # step=1 has a sample at the right edge instead of the midpoint.
            sl = slice(0, None, step)
            geo = beam.one("DR1_geo", variant=case if case.endswith("_outer") else "r_outer")
            kernels = kernel(x[sl], gas[sl], geo, meta, .5 if case.startswith("half_") else 1.)
            sini = kernels[-1]
            for halo in (*donors, "NFW"):
                vq, vh, coverage = beam.measure(x[sl], b[sl], q[sl], np.zeros_like(x[sl]),
                                               tag, draws, donors, halo, kernels, 0)
                valid = coverage.min(1) >= .99
                subsets = {"aperture": valid}
                if halo == "NFW":
                    dark = nfw(draws[tag+"halo_mass_msun"], draws[tag+"concentration"], radius)
                else:
                    host, data = donors[halo]
                    assert radius.max() < data["radius"][-1]
                    dark = G*np.interp(radius, data["radius"], data["dm_mass"])/radius
                    subsets["mass_window"] = valid & (abs(np.log10(host["Mstar90"]/mass)) <= .3)
                raw_q = sini*np.sqrt(radius*q[idx]*(KPC/1e6))
                raw_h = sini*np.sqrt(radius*b[idx]*(KPC/1e6)+dark)
                if halo in ("m11i", "m11e", "NFW") and case in ("fine","baseline","g_outer","z_outer"):
                    for j in range(3):
                        rec, = [t for t in old if t["prior"] == prior and t["case"] == case and
                                t["halo"] == halo and t["selection"] == "aperture" and int(t["ring"]) == j+1]
                        assert valid.sum() == int(rec["used"])
                        for k, val in (("q",vq), ("halo_los",vh), ("diff",vq-vh), ("projected",raw_q-raw_h)):
                            np.testing.assert_allclose(np.quantile(val[valid,j], [.16,.5,.84]),
                                [float(rec[k+s]) for s in ("16","50","84")], rtol=0, atol=1e-8)
                for subset, mask in subsets.items():
                    if not mask.any():
                        continue
                    base = dict(prior=prior, case=case, halo=halo, selection=subset, n=int(mask.sum()))
                    for first in (0, 1):
                        a, z = vq[mask, first:], vh[mask, first:]
                        fixed, shape, scale = errors(a, z)
                        before, original_shape, _ = errors(raw_q[mask, first:], raw_h[mask, first:])
                        rec = dict(**base, rings=3-first, hit5=int(sum(fixed<=.05)),
                                   shape5=int(sum(shape<=.05)), raw5=int(sum(before<=.05)),
                                   raw_shape5=int(sum(original_shape<=.05)), best=fixed.min(),
                                   max_kms5=int(sum(abs(a-z).max(1)<=5)))
                        quantiles(rec, fixed=fixed, shape=shape, scale=scale, raw=before,
                                  raw_shape=original_shape, max_kms=abs(a-z).max(1))
                        rows.append(rec)
                    per = abs(vh[mask]/vq[mask]-1) <= .05
                    item = dict(**base, **{"pass"+str(j+1):int(per[:,j].sum()) for j in range(3)},
                                all3=int(per.all(1).sum()), outer2=int(per[:,1:].all(1).sum()))
                    assert item["all3"] == rows[-2]["hit5"] and item["outer2"] == rows[-1]["hit5"]
                    assert item["all3"] <= min(item[k] for k in ("pass1","pass2","pass3","outer2"))
                    comparison.append(item)
            print(prior, case, "verified", flush=True)
    write("joint", rows)
    write("comparison", comparison)


if __name__ == "__main__":
    main()
