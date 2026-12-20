"""Compare unresolved H I configurations conditional on the same observed moment zero."""
import json
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0,".")
from bank import N, counterfactual, templates, ins
from fixed import ARCSEC, KPC, nfw, read, write

def conditional(row, i, adj, intensity, radial, view):
    """Vary the unresolved light at fixed intensity in each measured pixel."""
    from radial import setup
    from transfer import image

    name, tag = row["name"], row["batch"]
    entry, = [t for t in read("rings") if t["name"] == name]
    strength = float(row["strength"])
    field, data, _, r, u, _, _ = setup(entry, strength)
    np.testing.assert_allclose([r, u, field["intensity"]], [radial, view, intensity])
    _, _, (src, _, gas, _) = image(entry)
    cat = "DR1_flux" if tag == "DR1" else "DR2H_meta"
    meta, = [t for t in read(cat) if t["name"] == name and t["team_release"] == src["team_release"]]
    target = np.maximum(data["image"] * (float(meta["f_sum_corr"])/float(meta["f_sum"])), 0.)
    geo, = [t for t in read(tag+"_geo") if t["name"] == name and t["variant"] == "r_outer"]
    W = field["weights"]
    mask = np.any(W != 0., axis=0)
    assert data["valid"][mask].all()
    def back(weights):
        return ins.spatial_setup(src, data, geo, gas[strength], fixed_weights=weights)["adjoint"]

    bins = np.floor(2*radial).astype(int)
    base = np.bincount(bins, weights=intensity)
    weight = np.ones_like(radial)
    saved = []
    for n in range(5):
        model = field["convolve_emission"](weight)
        assert model[mask].min() > 0 and weight.min() >= 0
        ratio = np.ones_like(model)
        ratio[mask] = target[mask]/model[mask]
        if n in (0,1,4):
            # Per-pixel conditional spectrum B(I w S)/B(I w) times the
            # same measured integrated intensity for all choices of w.
            op = weight*back(W*ratio)
            np.testing.assert_allclose(model[mask]*ratio[mask],target[mask],rtol=1.e-12)
            np.testing.assert_allclose(op.sum(axis=1),adj.sum(axis=1),atol=1.e-10)
            if n == 0:
                np.testing.assert_allclose(op,adj,atol=1.e-12)
            for v in (view, view*radial, np.cos(5*radial+view)):
                direct = field["convolve_emission"](weight*v)
                np.testing.assert_allclose((W*ratio*direct).sum(axis=(1,2)),op@v,atol=1.e-10)
            measured = np.bincount(bins, weights=intensity*weight)
            np.testing.assert_allclose(measured,base,rtol=1.e-11)
            diagnostics.append(dict(index=i,name=name,iteration=n,pixels=mask.sum(),
                fractional_l2=np.linalg.norm((model-target)[mask])/np.linalg.norm(target[mask]),
                max_gain_change=np.max(abs((op-adj)@view/(field["adjoint"]@view))),
                max_weight=weight.max(),min_weight=weight.min(),
                max_bin_error=np.max(abs(measured-base))/base.max()))
            saved.append(op)
        if n == 4:
            break
        # Outside the aperture the multiplicative update is unity.
        # back() includes intensity and subpixel averaging. Normalize
        # the beam to unity on the full plane including unobserved sky.
        change = back(np.broadcast_to(ratio-1.,W.shape))[0]
        update = 1.+ins.OVERSAMPLE**2 * change/intensity
        assert update.min() >= -1.e-11
        weight *= np.maximum(update,0.)
        sums = np.bincount(bins, weights=intensity*weight)
        assert np.all(sums[bins] > 0)
        weight *= base[bins]/sums[bins]
    return np.concatenate(saved,axis=0)


ops = np.load("operator.npz",allow_pickle=False)
forces = np.load("force.npz",allow_pickle=False)
bank = np.load("bank.npz",allow_pickle=False)
x = np.r_[0.,forces["radius"]]
rng = np.random.default_rng(20261220)
sigmas = rng.choice(ins.SIGMAS,4096)
offsets = rng.normal(0.,5.,4096)
checks,out,cache,diagnostics = [],{},{},[]
old = np.load("screened.npz",allow_pickle=False)
for row in read("selection"):
    i,name,tag,prior = int(row["index"]),row["name"],row["batch"],row["prior"]
    key = f"{i}_{prior}"
    print(name,key,flush=True)
    radial,radius,view,intensity,slope,ref,adj,dv = [
        ops[f"{k}{i}"] for k in ("radial","radius","view","intensity","slope","ref","adj","dv")]
    if i not in cache:
        cache[i] = conditional(row,i,adj,intensity,radial,view)
    matrix = cache[i]
    half, = {float(t["half_width"]) for t in read("contributions")
             if t["name"]==name and t["policy"]=="cover"}
    _,grid,tables = templates(float(dv),half)
    source = np.load(tag+"-draws.npz",allow_pickle=False)
    order = json.loads(Path(tag+"-contract.json").read_text())["candidate_order"]
    prefix = f"candidate{order.index(name)}_{prior}_"
    test = bank[key+"_indices"]
    assert len(np.unique(test))==2*N
    d,h,c = [source[prefix+k][test] for k in ("distance_mpc","halo_mass_msun","concentration")]
    b,q = [np.interp(radial,x,np.r_[0.,a])*KPC/1.e6 for a in forces[key+"_fine"]]
    signals = np.zeros((2,2,2*N,len(matrix),7))
    rep = bank[key][:2]
    error = 0.
    for t,idx in enumerate(test):
        r = d[t]*radius*1.e3/ARCSEC
        s = sigmas[idx]
        speed2 = np.stack((r*q,r*b+nfw(h[t:t+1],c[t:t+1],r[None])[0]))+s**2*slope
        assert speed2.min()>0.
        pairs = counterfactual(np.sqrt(speed2),intensity,radial)[:2]
        v = pairs*view+offsets[idx]
        j = np.floor((v-grid[0])/.125).astype(int)
        assert j.min()>=0 and j.max()+1<len(grid)
        table = tables[s]
        y = table[j]+(table[j+1]-table[j])*((v-grid[j])/.125)[...,None]
        signals[:,:,t] = matrix@y
        error = max(error,np.max(abs(ref@y-rep[:,:,t])))
    assert error<1.e-8 and np.isfinite(signals).all()
    original,one,four = np.split(signals,3,axis=-2)
    np.testing.assert_allclose(original,old[key],rtol=1.e-10,atol=1.e-9)
    inv = np.linalg.inv(np.linalg.cholesky(bank[f"{i}_autocorrelation_hanning"]))
    for label,shift in (("one",one-original),("four",four-original),("difference",four-one)):
        norm = np.linalg.norm(shift.reshape(2,2,2*N,-1)@inv.T,axis=-1)
        for m in range(2):
            z = norm[0,m]
            checks.append(dict(index=i,name=name,prior=prior,change=label,model=["Q","NFW"][m],
                          original_error=error,median=np.median(z),p95=np.quantile(z,.95)))
    out[key] = np.stack([one,four])
assert len(checks)==84 and len(diagnostics)==21
write("checks",checks)
write("light",diagnostics)
np.savez_compressed("conditional.npz",**out)
print("CONDITIONAL_RESPONSE_VERIFIED")
