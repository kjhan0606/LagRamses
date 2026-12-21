"""Measure the contribution of long waves to the aperture-averaged gas field."""
import json
from pathlib import Path
import sys

import numpy as np
from scipy.fft import irfftn, rfftn
from peak_gas_gravity import gravity, N
from peak_z9_peaks import sphere


def window(radius):
    offsets = sphere(radius)
    kernel = np.zeros((N,)*3)
    kernel[tuple((offsets % N).T)] = 1./len(offsets)
    return rfftn(kernel)


def filtered_norm(spectrum, smoothing, mask):
    squared = np.zeros((N,)*3)
    for component in spectrum:
        field = irfftn(component*smoothing*mask)
        squared += field*field
    return np.sqrt(squared)


mode, = sys.argv[1:]
prior = json.loads(Path("prior.json").read_text())
bulk = json.loads(Path("original.json").read_text())
assert prior["mode"] == bulk["mode"] == mode
epoch = prior["epoch"]
with np.load("prior_bulk.npz",allow_pickle=False) as archive:
    positions = tuple(archive["xyz"].T)
    original = archive["log_ratios"]
frequencies = np.rint(np.fft.fftfreq(N)*N).astype(int)
k_squared = (frequencies[:,None,None]**2 + frequencies[None,:,None]**2 +
             frequencies[None,None,:N//2+1]**2)
multiplicity = np.full(N//2+1,2.)
multiplicity[[0,-1]] = 1.
report = {}
sample = {}
for model in ("l","q"):
    spectrum = gravity(model,epoch)
    power = sum(np.abs(component)**2 for component in spectrum)*multiplicity/N**6
    np.testing.assert_allclose(np.sqrt(power.sum()),prior["fields"][model]["scale"]*
                               prior["fields"][model]["newton"]*1.e12,rtol=1.e-9,atol=0.)
    for j,radius in enumerate((2,4)):
        smoothing = window(radius)
        smoothed = power*np.abs(smoothing)**2
        total = smoothed.sum()
        for cutoff in (0,1,2,4,8):
            keep = k_squared > cutoff**2
            norm = filtered_norm(spectrum,smoothing,keep)
            high = smoothed[keep].sum()
            np.testing.assert_allclose(np.mean(norm**2),high,rtol=1.e-12)
            key = f"r{radius}_cut{cutoff}"
            report.setdefault(key,{})[model] = dict(removed_power=1.-high/total,
                                                  rms=float(np.sqrt(high)))
            sample[model,j,cutoff] = norm[positions]
    del spectrum
for j,radius in enumerate((2,4)):
    np.testing.assert_allclose(np.log10(sample["q",j,0]/sample["l",j,0]),original[:,j],atol=1.e-9)
for cutoff in (0,1,2,4,8):
    ratio = np.stack([sample["q",j,cutoff]/sample["l",j,cutoff] for j in (0,1)],axis=1)
    assert np.isfinite(ratio).all()
    report[f"matched_cut{cutoff}"] = dict(n=len(ratio),both_larger=int((ratio>1).all(1).sum()),
                          median=np.median(ratio,axis=0).tolist(),
                          within_01=int((abs(np.log10(ratio))<=.1).all(1).sum()))
print(json.dumps(dict(mode=mode,epoch=epoch,units="1e-12 m/s^2",results=report),
                 indent=2,allow_nan=False))
