"""Measure baryon transport under two force laws at fixed initial gas fields and expansion."""
from pathlib import Path
import json
import sys

import numpy as np

from zoom_trace_growth import evolved, initial


def compare_sites(first, second, expected_a, sites, pred, step, output, level=14):
    assert len(np.unique(sites, axis=0)) == 33
    paths = {"n": first, "q": second}
    base, _ = initial(first, sites, level, 100., .0493017)
    values = {}
    report = {}
    for key, root in paths.items():
        snap = "00001" if key == "n" else output
        header = (root/f"output_{snap}/info_{snap}.txt").read_text().splitlines()
        assert int(next(r.split("=")[1] for r in header if r.startswith("nstep_coarse"))) == step
        a, density, tag = evolved(root, sites, 100., .0493017, 19, snap)
        np.testing.assert_allclose(a, expected_a, rtol=1e-12, atol=0)
        diff = density-base
        values[key] = diff
        report[key] = dict(mean=diff.mean(), rms=np.sqrt(np.mean(diff**2)),
                           predicted_mean=pred.mean(), prediction_error_rms=np.sqrt(np.mean((diff-pred)**2)),
                           tagged_fraction=tag.sum()/density.sum())
    effect = values["q"] - values["n"]
    report.update(step=step, aexp=a, cells=len(sites), mean_force_difference=effect.mean(),
                  rms_force_difference=np.sqrt(np.mean(effect**2)), higher_with_qumond=int((effect>0).sum()),
                  qumond_mean_gain_over_newton=values["q"].mean()/values["n"].mean())
    np.savetxt(f"sites_{step}.csv", np.column_stack((sites,pred,values["n"],values["q"])),
               delimiter=",",header="ix,iy,iz,initial_flux_prediction,newton_change,qumond_change",
               comments="",fmt=["%d"]*3+["%.16e"]*3)
    return report


def compare(first, second, reference, flux_table, step, output):
    flux = np.genfromtxt(flux_table, names=True, delimiter=",")
    sites = np.column_stack([flux[k] for k in ("ix", "iy", "iz")]).astype(int)
    return compare_sites(first, second, reference["aexp"], sites, flux["q_predicted"], step, output)


if __name__ == "__main__":
    n,q,meta,flux,step,output = sys.argv[1:]
    print(json.dumps(compare(Path(n),Path(q),json.loads(Path(meta).read_text()),flux,int(step),output),
                     indent=2,allow_nan=False))
