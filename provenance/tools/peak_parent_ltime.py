"""Measure how the LCDM expansion-step cap affects the model comparison."""
import json
from pathlib import Path

import numpy as np
from scipy.ndimage import gaussian_filter
from scipy.fft import rfftn, irfftn
from g434_matched_density import snapshot_density, grafic_density

sites = dict(np.load("sites.npz", allow_pickle=False))
assert {k:len(v) for k,v in sites.items()} == dict(q=54,l=13610,random=8192)
reports = {k:json.loads(Path(k+".json").read_text()) for k in ("q","l","fine")}
if Path("qfine.json").exists():
    reports["qfine"]=json.loads(Path("qfine.json").read_text())
    assert reports["qfine"]["steps"]==2*reports["q"]["steps"]
    assert reports["qfine"]["initial"]==reports["q"]["initial"]
assert reports["fine"]["steps"] > 3*reports["l"]["steps"]
assert reports["fine"]["initial"] == reports["l"]["initial"]
n = 256
freq = np.rint(n*np.fft.fftfreq(n)).astype(int)
k2 = freq[:,None,None]**2 + freq[None,:,None]**2 + np.arange(n//2+1)**2
window = ((k2>=16)&(k2<=112**2))*np.exp(-.5*(2*np.pi/n)**2*k2)
samples = {}
for run, report in reports.items():
    np.testing.assert_array_equal(sites["q"],report["sites_xyz"])
    d, meta = snapshot_density(Path(run+".h5"))
    assert meta == report["saved"] and d.min()>-1 and np.isfinite(d).all()
    for key in ("aexp","h0","boxlen_ini"):
        np.testing.assert_allclose(meta[key],reports["q"]["saved"][key],rtol=1e-10,atol=0)
    initial, header = grafic_density(Path("q.ic" if run in ("q","qfine") else "l.ic"))
    for key in ("omega_m","omega_b","h0"):
        np.testing.assert_allclose(header[key],meta[key],rtol=2e-6,atol=0)
    for tag,field in (("final",d),("initial",initial)):
        np.testing.assert_allclose(field[tuple(sites["q"].T)],report[tag]["contrast"],rtol=1e-12,atol=1e-15)
    delta = d-initial
    for band,field in [("full",gaussian_filter(delta,1.,mode="wrap")),
                       ("short",irfftn(rfftn(delta)*window))]:
        for group,xyz in sites.items():
            samples[group,band,run] = field[tuple(xyz.T)]

out = dict(aexp=reports["q"]["aexp"],steps={r:d["steps"] for r,d in reports.items()})
for group in sites:
    out[group] = {}
    for band in ("full","short"):
        q,l,fine = [samples[group,band,k] for k in ("q","l","fine")]
        separation = np.linalg.norm(q-fine)
        assert separation > 0
        out[group][band] = dict(count=len(q),lcdm_sign_changes=int(sum(np.sign(l)!=np.sign(fine))),
            opposite_base=int(sum(q*l<0)),opposite_fine=int(sum(q*fine<0)),
            same_opposition_both=int(sum((q*fine<0)&(q*l<0))),
            rms_dt_over_model=float(np.linalg.norm(l-fine)/separation),
            model_order_changes=int(sum(np.sign(q-l)!=np.sign(q-fine))),
            median_abs_dt=float(np.median(abs(l-fine))),median_abs_model=float(np.median(abs(q-fine))))
        if "qfine" in reports:
            qfine = samples[group,band,"qfine"]
            gap = qfine-fine
            # Conservative pointwise envelope from the two measured increments.
            envelope = abs(qfine-q)+abs(fine-l)
            assert np.linalg.norm(gap)>0
            out[group][band]["both_refined"] = dict(
                opposite=int(sum(qfine*fine<0)),
                order_changes=int(sum(np.sign(gap)!=np.sign(q-l))),
                all_four_opposite=int(sum((q*l<0)&(qfine*l<0)&(q*fine<0)&(qfine*fine<0))),
                gap_exceeds_both_increments=int(sum(abs(gap)>envelope)),
                q_dt_over_model=float(np.linalg.norm(qfine-q)/np.linalg.norm(gap)),
                l_dt_over_model=float(np.linalg.norm(fine-l)/np.linalg.norm(gap)))
np.savez("samples.npz",**{"_".join(key):v for key,v in samples.items()})
print(json.dumps(out,indent=2,allow_nan=False))
