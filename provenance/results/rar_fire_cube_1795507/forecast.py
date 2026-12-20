"""Blind J124433 spectral forecast with dense accelerations and an annular dipole."""
import json
from pathlib import Path
import sys

import numpy as np
from scipy.special import ndtr, logsumexp

sys.path.insert(0, ".")
import instrument as ins
import task as beam
from fixed import ARCSEC, G, KPC, PRIORS, halo_inputs, nfw, quantiles, read, write

SEED = 20261220
WINDOW = 200.
NAME = beam.NAME


def setup():
    entry = beam.one("rings")
    scores, _, (src, stars, profiles, _) = beam.image(entry)
    fit, = [v for v in read("summary") if v["name"] == NAME and v["strength"] == v["chosen"]]
    strength = float(fit["chosen"])
    assert strength == 5. and entry["batch"] == "DR1"
    row, = [v for v in scores if v["strength"] == strength]
    np.testing.assert_allclose(row["rms"], float(fit["rms"]), rtol=1e-8)
    gas = profiles[strength]
    data = ins.read_maps(src, {NAME:beam.one("DR1_mom")}, {NAME:beam.one("DR1_chan")},
                         Path("DR1_images"), Path("DR1_counts"))
    field = ins.spatial_setup(src, data, beam.one("DR1_geo", variant="r_outer"), gas)
    assert len(field["pixels"]) == 3
    # A constant first moment cancels. A unit projected cosine tests the sign and normalization.
    np.testing.assert_allclose(field["adjoint"].sum(1), 0, atol=2e-12)
    check = field["convolve_emission"](field["cosine"])
    direct = np.sum(field["weights"]*check, axis=(1, 2))
    np.testing.assert_allclose(direct, field["adjoint"]@field["cosine"], atol=2e-12)
    assert min(direct) > 0
    flux, quality = beam.one("DR1_flux"), beam.one("DR1_quality")
    assert src["team_release"] == flux["team_release"] == quality["team_release"]
    dv = ins.C*ins.CHANNEL_HZ/float(flux["freq"])
    rms = float(quality["rms"])*float(flux["f_sum_corr"])/float(flux["f_sum"])
    v, edges, grid, tables = ins.channel_response(dv, WINDOW)
    # Extend the table (not the observed window) for fast outliers in the halo prior.
    grid = np.linspace(-500.,500.,2001)
    np.testing.assert_array_equal(grid,-grid[::-1])
    for s in ins.SIGMAS:
        p = np.diff(ndtr((edges[None, :]-grid[:, None])/s),axis=1)
        p = .25*p[:, :-2]+.5*p[:, 1:-1]+.25*p[:, 2:]
        tables[s] = dict(first=p@v, fraction=p.sum(1))
        np.testing.assert_allclose(tables[s]["first"], -tables[s]["first"][::-1], atol=1e-10)
        np.testing.assert_allclose(tables[s]["fraction"][len(grid)//2], 1., atol=1e-12)
    cov = {mode: ins.noise_covariance(data,field,rms,v,mode) for mode in ins.NOISE_MODELS}
    report = dict(name=NAME, seed=SEED, pixels=field["pixels"], response_to_cos=direct.tolist(),
                  window=float(v[-1]), channel_width=dv, rms_corrected=rms,
                  covariance={k:a.tolist() for k,a in cov.items()},
                  ring_noise={k:np.sqrt(a.diagonal()).tolist() for k,a in cov.items()},
                  scope="Conditional forecast using moment zero and channel counts only. No target velocity data.")
    return src, stars, gas, field, (v,edges,grid,tables), cov, report


def project(field, response, speed2, sigma, delta, pressure):
    """Integrate each emitting subpixel through the channel and beam response."""
    _, edges, grid, tables = response
    proj = field["cosine"]*np.sqrt(1-field["q"]**2)
    mass = field["intensity"]/field["intensity"].sum()
    v2 = speed2 + (sigma[:, None]**2*field["slope"] if pressure else 0.)
    invalid = (v2 < 0)@mass
    los = np.sqrt(np.maximum(v2,0))*proj+delta[:,None]
    assert abs(los).max() < grid[-1]
    moments = np.empty((len(los),3))
    lost = np.empty(len(los))
    for s, table in tables.items():
        mask = sigma == s
        if not mask.any():
            continue
        u = los[mask]
        first = np.interp(u, grid, table["first"])
        moments[mask] = first@field["adjoint"].T
        lost[mask] = 1.-np.interp(u,grid,table["fraction"])@mass
        # Test a channel integral and the complete convolution independently.
        if mask[0]:
            pix = int(abs(u[0]).argmax())
            p = np.diff(ndtr((edges-u[0,pix])/s))
            p = .25*p[:-2]+.5*p[1:-1]+.25*p[2:]
            assert abs(first[0,pix]-p@response[0]) < .05
            direct = (field["weights"]*field["convolve_emission"](first[0])).sum((1,2))
            np.testing.assert_allclose(moments[0], direct, atol=1e-9)
    assert np.isfinite(moments).all()
    return moments, lost, invalid


def forecasts(src, stars, gas, field, response, donors, draws, tag, prior, sigma, delta):
    prof = [p for p in read("profile") if p["prior"] == prior and p["mesh"] == "fine"]
    x, b, q, hi = np.array([[float(p[k]) for k in ("r_beam","gbar","gQ","sigma_hi")] for p in prof]).T
    np.testing.assert_array_equal(x,np.arange(1,321)/64)
    np.testing.assert_allclose(beam.dense.surface_profiles(stars,gas,src,prior,x,1.,16.)[1],1.36*hi)
    radial = field["radius"]/field["beam"]
    assert radial.max() < x[-1]
    def accel(a):
        return np.interp(radial,np.r_[0.,x],np.r_[0.,a])*KPC/1e6
    acc_b, acc_q = accel(b), accel(q)
    d = draws[tag+"distance_mpc"]
    np.testing.assert_allclose(d[:,None]*beam.R*field["beam"]*1e3/ARCSEC,draws[tag+"radius_kpc"],rtol=1e-10)
    assert d.shape == (4096,)
    models = ("QUMOND","NFW",*donors)
    series = {(name, p): [] for name in models for p in (False,True)}
    support = {name:np.ones(len(d),bool) for name in models}
    for i in range(0,len(d),32):
        ix = slice(i,i+32)
        r = d[ix,None]*field["radius"]*1e3/ARCSEC
        assert r.min() > 0
        for name in models:
            if name == "QUMOND":
                speed2 = r*acc_q
            elif name == "NFW":
                speed2 = r*acc_b+nfw(draws[tag+"halo_mass_msun"][ix],draws[tag+"concentration"][ix],r)
            else:
                _, z = donors[name]
                radius = z["radius"]
                # The first bin is 10 pc. Interpolate its enclosed mass at constant density.
                support[name][ix] = r.max(1)<=radius[-1]
                dm = np.interp(r,radius,z["dm_mass"])
                inside = r < radius[0]
                dm[inside] = z["dm_mass"][0]*(r[inside]/radius[0])**3
                speed2 = r*acc_b + G*dm/r
            for p in (False,True):
                series[name,p].append(project(field,response,speed2,sigma[ix],delta[ix],p))
    return {k:tuple(np.concatenate(v) for v in zip(*chunks)) for k,chunks in series.items()}, support


def classify(pair, cov, order, eps, sign, start, noise):
    # Hold out every evaluation index under both model labels.
    ref, test = np.split(order, 2)
    assert not np.intersect1d(ref,test).size
    sl = slice(start,None)
    c = cov[sl,sl]*noise**2
    delta = pair[0][:,sl]-pair[1][:,sl]
    distance = np.linalg.norm(np.linalg.solve(np.linalg.cholesky(c),delta.T),axis=0)
    out = dict(n_reference=len(ref),n_test_per_model=len(test),paired_oracle=float(ndtr(distance/2).mean()))
    quantiles(out, separation=distance)
    for i, name in enumerate(("Q","halo")):
        mock = pair[i][test]*sign[:,None] + noise*eps@np.linalg.cholesky(cov).T
        ll = [logsumexp(ins.loglikelihood(mock[:,sl],m[ref,sl],c),axis=1) for m in pair]
        odds = ll[i]-ll[1-i]
        assert np.isfinite(odds).all()
        out[name+"_correct"] = (odds > 0).mean()
        out[name+"_strong_correct"] = (odds >= np.log(10)).mean()
        out[name+"_strong_wrong"] = (odds <= -np.log(10)).mean()
    out["balanced"] = (out["Q_correct"]+out["halo_correct"])/2
    return out


def main():
    src, stars, gas, field, response, covs, report = setup()
    donors = halo_inputs()
    assert set(donors) == {"m11i","m11e"}
    draws = np.load("draws.npz",allow_pickle=False)
    order = json.loads(Path("contract.json").read_text())["candidate_order"]
    rng = np.random.default_rng(SEED)
    sigma = rng.choice(ins.SIGMAS,4096)
    delta = rng.normal(0.,5.,4096)
    sorting = rng.permutation(4096)
    eps = rng.normal(size=(1024,3))
    sign = rng.choice([-1.,1.],1024)
    rows, stats = [], []
    for prior in PRIORS:
        tag = "candidate"+str(order.index(NAME))+"_"+prior+"_"
        series, support = forecasts(src,stars,gas,field,response,donors,draws,tag,prior,sigma,delta)
        mstar = draws[tag+"distance_mpc"]**2*float(beam.one("stellar",prior=prior,
                            template_lines="1")["enclosed_stellar_mass_per_DA_Mpc2"])
        for halo in ("NFW","m11i","m11e"):
            # The alternative stellar prior has no mass-matched donor at median distance.
            if prior != PRIORS[0] and halo != "NFW":
                continue
            eligible = support[halo].copy()
            if halo in donors:
                eligible &= abs(np.log10(donors[halo][0]["Mstar90"]/mstar)) <= .3
            common = eligible.copy()
            for model in ("QUMOND",halo):
                for p in (False,True):
                    _, lost, clipped = series[model,p]
                    common &= clipped <= .001
                    assert np.isfinite(lost).all() and lost.min()>=-1e-10
            indices = sorting[common[sorting]]
            size = min(1024,len(indices)//2)
            assert size >= 256, (prior,halo,len(indices),eligible.sum())
            indices = indices[:2*size]
            for p in (False,True):
                pair = [series[m,p][0][common] for m in ("QUMOND",halo)]
                key = dict(prior=prior,halo=halo,pressure=int(p),eligible=int(eligible.sum()),used=int(common.sum()))
                for j in range(3):
                    rec = dict(**key,ring=j+1,loss_max=max(series[m,p][1][common].max() for m in ("QUMOND",halo)),
                               clipped_max=max(series[m,p][2][common].max() for m in ("QUMOND",halo)))
                    quantiles(rec, q=pair[0][:,j], other=pair[1][:,j], difference=pair[0][:,j]-pair[1][:,j],
                              pressure_Q=pair[0][:,j]-series["QUMOND",False][0][common,j],
                              pressure_halo=pair[1][:,j]-series[halo,False][0][common,j])
                    rows.append(rec)
                # Convert the shuffled original indices to positions in the common subset.
                positions = np.searchsorted(np.flatnonzero(common), indices)
                np.testing.assert_array_equal(np.flatnonzero(common)[positions],indices)
                for mode, cov in covs.items():
                    for start in (0,1):
                        for factor in ((1.,.5,.25) if p else (1.,)):
                            result = classify(pair,cov,positions,eps[:size],sign[:size],start,factor)
                            stats.append(dict(**key,mode=mode,rings=3-start,noise_factor=factor,**result))
            print(prior,halo,eligible.sum(),common.sum(),flush=True)
    write("velocities",rows)
    write("test",stats)
    Path("forecast.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
