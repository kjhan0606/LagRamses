"""Blinded stress test of line profiles at identical projected H I intensity."""
import json
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, ".")
from bank import N, counterfactual, templates, ins
from fixed import ARCSEC, KPC, nfw, read, write
from radial import setup
from transfer import image

STOPS = (0, 1, 8)


def operators(row, ops, diagnostics):
    name, i, tag = row["name"], int(row["index"]), row["batch"]
    entry, = [x for x in read("rings") if x["name"] == name]
    strength = float(row["strength"])
    field, data, _, radial, view, _, dv = setup(entry, strength)
    _, _, (src, _, gas, _) = image(entry)
    geo, = [t for t in read(tag+"_geo") if t["name"] == name and t["variant"] == "r_outer"]
    catalog = "DR1_flux" if tag == "DR1" else "DR2H_meta"
    meta, = [u for u in read(catalog) if u["name"] == name and u["team_release"] == src["team_release"]]
    obs = np.maximum(data["image"]*float(meta["f_sum_corr"])/float(meta["f_sum"]), 0)
    W = field["weights"]
    mask = (W != 0).any(axis=0)
    assert data["valid"][mask].all() and np.isfinite(obs[mask]).all()
    emit = field["convolve_emission"]
    for key, array in [("radial", radial), ("view", view), ("dv", dv),
                       ("intensity", field["intensity"]), ("ref", field["adjoint"])]:
        np.testing.assert_allclose(array, ops[f"{key}{i}"], rtol=1.e-12, atol=1.e-12)

    def adjoint(weights):
        # The archived operator already includes the intrinsic emission.
        return ins.spatial_setup(src, data, geo, gas[strength], fixed_weights=weights)["adjoint"]

    factors = np.ones_like(view)
    responses = []
    denom = np.linalg.norm(obs[mask])
    for k in range(max(STOPS)+1):
        predicted = emit(factors)
        ratio = np.ones_like(predicted)
        assert predicted[mask].min() > 0
        ratio[mask] = obs[mask]/predicted[mask]
        if k in STOPS:
            # Condition on exactly the same map for all line mixtures.
            weights = W*ratio
            A = adjoint(weights)*factors
            if k == 0:
                np.testing.assert_allclose(A, ops[f"adj{i}"], rtol=1.e-10, atol=1.e-12)
            np.testing.assert_allclose((predicted*ratio)[mask], obs[mask], rtol=1.e-12)
            for u in (np.ones_like(view), view, radial*view, np.sin(7*view+radial)):
                np.testing.assert_allclose(A@u, (weights*emit(factors*u)).sum(axis=(1, 2)), atol=1.e-10)
            responses.append(A)
            np.testing.assert_allclose(A.sum(axis=1), responses[0].sum(axis=1), atol=1.e-10)
            diagnostics.append(dict(index=i, name=name, iterations=k,
                relative_error_before_normalization=np.linalg.norm(predicted[mask]-obs[mask])/denom,
                minimum_factor=factors.min(), maximum_factor=factors.max(),
                max_monopole_change=abs((A-responses[0]).sum(axis=1)).max(),
                max_dipole_change=abs(((A-responses[0])@view)/(field["adjoint"]@view)).max()))
        if k < max(STOPS):
            # Scatter the residual through the transpose beam. The ratio
            # outside the measured footprint is one, including padding.
            residual = ratio-1
            d = adjoint(np.broadcast_to(residual, W.shape))[0]
            update = 1 + ins.OVERSAMPLE**2*d/field["intensity"]
            assert np.all(update > 0) and np.all(np.isfinite(update))
            factors *= update
    return np.concatenate(responses)


def main():
    ops = np.load("operator.npz", allow_pickle=False)
    forces = np.load("force.npz", allow_pickle=False)
    bank = np.load("bank.npz", allow_pickle=False)
    ref = np.load("screened.npz", allow_pickle=False)
    x = np.r_[0., forces["radius"]]
    rng = np.random.default_rng(20261220)
    sigmas = rng.choice(ins.SIGMAS, 4096)
    offsets = rng.normal(0., 5., 4096)
    checks, out, diagnostics, cache = [], {}, [], {}
    for row in read("selection"):
        i, name, tag, prior = int(row["index"]), row["name"], row["batch"], row["prior"]
        key = f"{i}_{prior}"
        print(name, key, flush=True)
        if i not in cache:
            cache[i] = (operators(row, ops, diagnostics), float(row["strength"]))
        A, strength = cache[i]
        assert strength == float(row["strength"])
        radial, radius, view, intensity, slope, dv = [
            ops[f"{k}{i}"] for k in ("radial","radius","view","intensity","slope","dv")]
        half, = {float(t["half_width"]) for t in read("contributions")
                 if t["name"] == name and t["policy"] == "cover"}
        _, grid, tables = templates(float(dv), half)
        source = np.load(tag+"-draws.npz", allow_pickle=False)
        order = json.loads(Path(tag+"-contract.json").read_text())["candidate_order"]
        prefix = f"candidate{order.index(name)}_{prior}_"
        test = bank[key+"_indices"]
        assert len(np.unique(test)) == 2*N
        d, h, c = [source[prefix+k][test] for k in ("distance_mpc","halo_mass_msun","concentration")]
        b, q = [np.interp(radial, x, np.r_[0., a])*KPC/1.e6 for a in forces[key+"_fine"]]
        signals = np.empty((2, 2, 2*N, len(STOPS), len(A)//len(STOPS), 7))
        for t, idx in enumerate(test):
            r = d[t]*radius*1.e3/ARCSEC
            s = sigmas[idx]
            speed2 = np.stack((r*q,r*b+nfw(h[t:t+1],c[t:t+1],r[None])[0]))+s**2*slope
            assert speed2.min() > 0
            v = counterfactual(np.sqrt(speed2), intensity, radial)[:2]*view+offsets[idx]
            j = np.floor((v-grid[0])/.125).astype(int)
            assert j.min() >= 0 and j.max()+1 < len(grid)
            table = tables[s]
            y = table[j]+(table[j+1]-table[j])*((v-grid[j])/.125)[...,None]
            signals[:, :, t] = (A@y).reshape(signals[:, :, t].shape)
        assert np.isfinite(signals).all()
        err = abs(signals[:, :, :, 0]-ref[key]).max()
        assert err < 1.e-8
        inv = np.linalg.inv(np.linalg.cholesky(bank[f"{i}_autocorrelation_hanning"]))
        for k, it in enumerate(STOPS[1:], 1):
            new = signals[:, :, :, k]
            out[f"{key}_{it}"] = new
            norm = np.linalg.norm((new-ref[key]).reshape(2,2,2*N,-1)@inv.T, axis=-1)
            for m, label in enumerate(("Q", "NFW")):
                z = norm[0, m]
                checks.append(dict(index=i, name=name, prior=prior, iterations=it,
                                   model=label, original_error=err, median=np.median(z),
                                   p95=np.quantile(z,.95)))
    assert len(checks) == 56 and len(diagnostics) == 21
    write("mixtures", diagnostics)
    write("checks", checks)
    np.savez_compressed("mixtures.npz", **out)
    print("BEAM_MIXTURES_VERIFIED")


if __name__ == "__main__":
    main()
