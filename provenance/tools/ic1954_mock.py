"""IC 1954. Recover geometry from artificial H I spectra at two fixed sky footprints."""
import json
from pathlib import Path
import sys

import numpy as np
from scipy.ndimage import convolve1d
from scipy.special import ndtr
from ic1954_beam import TARGET, axes, check, design, opposing, regress, rms
from ic1954_sky import get, windows

N = 64
CH = np.arange(-180.,181.,4.)
FAMILIES = ("global","inner","infrared")


def inject(xy, q, scenario, phase_deg=37., twist_deg=0.):
    # This is a diagnostic injection. No line width or channel data are read.
    r = np.linalg.norm(xy, axis=1)
    t = np.arctan2(xy[:, 1], xy[:, 0])
    assert scenario in ("flat", "flat_stream", "rising", "stream")
    v = np.full_like(r, 120.) if scenario in ("flat", "flat_stream") else 120.*np.tanh(r/30.)
    if scenario in ("stream", "flat_stream"):
        if twist_deg:
            phase_deg = phase_deg + twist_deg*np.clip((r-72.)/64., -.5, .5)
        phase = 2*(t-np.deg2rad(phase_deg))
        u = 6.*np.sin(phase)
        v += 4.*np.cos(phase)
    else:
        u = 0.
    return np.sqrt(1.-q*q)*(v*np.cos(t)+u*np.sin(t))


def beams(ref):
    beam = ref["beam"]
    pos = TARGET@np.linalg.inv(ref["rotation"]).T
    z = pos@axes(beam[2]).T/beam[:2]
    # Normalized overlap of two untruncated elliptical Gaussian beams.
    cov = np.exp(-2*np.log(2)*((z[:,None]-z[None])**2).sum(axis=2))
    check(np.diag(cov),1.)
    return np.linalg.cholesky(cov+1.e-12*np.eye(len(pos)))


def profiles(w, los, channels=CH):
    check(np.diff(channels), 4., rtol=0., atol=0.)
    hi = (channels[None, :]+2-los[:,None])/8.
    lines = ndtr(hi)-ndtr(hi-.5)
    signal = w@lines
    check(signal.sum(axis=1), 1., atol=1.e-12, rtol=0.)
    check(signal@channels, w@los, atol=1.e-10, rtol=0.)
    return signal


def noise(rng, chol, channels=CH):
    z = rng.standard_normal((N, len(channels)+2, 90))@chol.T
    return ((z[:,:-2]+2*z[:,1:-1]+z[:,2:])/np.sqrt(6.)).transpose(0,2,1)


def extract(lines, channels=CH):
    # Same search band and window for every geometry. No injected velocity enters.
    score = convolve1d(lines, np.exp(-.5*(np.arange(-6,7)/2)**2), axis=2, mode="constant")
    centre = np.argmax(score, axis=2)
    inside = abs(np.arange(len(channels))-centre[...,None]) <= 6
    part = np.where(inside, lines, 0.)
    total = part.sum(axis=2)
    valid = (centre>=6)&(centre<len(channels)-6)&(total>0.)
    v = (part@channels)/np.where(valid, total, 1.)
    valid &= (abs(v-channels[centre])<=24.)
    return v, np.all(valid, axis=1)


def choose(v, valid, models, fit, truth):
    y = opposing(v.T)
    values = {}
    for group in FAMILIES:
        bank = [np.mean((p[fit][0]@y)**2, axis=0)**.5 for g,p in models if g==group]
        values[group] = np.min(bank, axis=0)
    scores = np.stack([values[g] for g in FAMILIES], axis=1)
    order = np.argsort(scores, axis=1)
    ties = (np.diff(np.sort(scores,axis=1), axis=1)[:,0] < 1.e-8)&valid
    mask = valid&~ties
    counts = {g:int(np.sum(mask&(order[:,0]==j))) for j,g in enumerate(FAMILIES)}
    result = dict(assigned=counts, failures=int((~valid).sum()), ties=int(ties.sum()), n=len(v),
                  correct=counts[truth], median_rms={g:float(np.median(values[g][valid])) if valid.any()
                                                  else None for g in FAMILIES})
    assert sum(counts.values())+result["failures"]+result["ties"]==len(v)
    return result


def main(base, extra):
    models = []
    for path, file in ((base,"light.json"),(extra,"cross.json")):
        data = json.loads(Path(file).read_text())[0]
        for name, meta in data["geometries"].items():
            family = dict(hi="global",ir="infrared",infrared="infrared",inner="inner")[name.split("_")[0]]
            for origin in ("s4g","survey"):
                models.append((family, name, origin, meta["q"], get(path, origin, name)))
    rng = np.random.default_rng(1954)
    records = []
    for title,(w, keep, ref, _) in windows(base).items():
        chol = beams(ref)
        bank = [(group, regress(opposing(w@design(p["xy_arcsec"][:,keep].T))))
                for group, name, origin, q, p in models]
        assert len(bank)==12
        for group, name, origin, q, p in models:
            if origin != "survey" or name not in ("hi_geometry","inner_hi","infrared_geometry"):
                continue
            np.testing.assert_array_equal(p["intensity"], ref["intensity"])
            xy = p["xy_arcsec"][:,keep].T
            for scenario in ("flat","rising","stream"):
                los = inject(xy,q,scenario)
                signal = profiles(w, los)
                if scenario=="flat":
                    oracle = choose((signal@CH)[None], np.ones(1,bool), bank, "first", group)
                    assert oracle["median_rms"][group]<1.e-10
                for snr in (None,20,50):
                    spec = signal[None,:,:]
                    if snr:
                        spec = spec+noise(rng, chol)*np.median(signal.max(axis=1))/snr
                    v, valid = extract(spec)
                    item = dict(footprint=title, truth=group, scenario=scenario, snr=snr,
                                active=int(valid.sum()), median_centroid_rms_kms=None)
                    if valid.any():
                        item["median_centroid_rms_kms"]=np.median(np.sqrt(np.mean(
                            (v[valid]-w@los)**2, axis=1)))
                    for fit in ("first","first_third"):
                        item[fit] = choose(v,valid,bank,fit,group)
                    records.append(item)
    assert len(records)==54
    for scenario in ("flat","rising","stream"):
        for snr in (None,20,50):
            sub = [r for r in records if r["snr"]==snr and r["scenario"]==scenario]
            for fit in ("first","first_third"):
                matrix = np.array([[sum(r[fit]["assigned"][target] for r in sub if r["truth"]==truth)
                                    for target in FAMILIES] for truth in FAMILIES])
                n=sum(x[fit]["n"] for x in sub)
                reject = sum(x[fit]["failures"]+x[fit]["ties"] for x in sub)
                assert matrix.sum()+reject==n
                print(scenario, snr, fit, matrix.tolist(), "correct",matrix.trace(),"/",n,"unassigned", reject)
    Path("recovery.json").write_text(json.dumps(dict(records=records, order=FAMILIES, seed=1954,
        scope="Artificial spectra and equal-weight residual ranking on fixed footprints. No observed velocities."),
        indent=2, allow_nan=False)+"\n")


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
