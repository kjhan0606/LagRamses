"""Re-evaluate the instantaneous rms-radius derivative at common H. Never evolve the gas."""
import json
from pathlib import Path

import numpy as np

from peak_z9_flow import read_mesh, sample
from peak_z9_peaks import EPOCH
from peak_z9_volume import aperture, environment


def compression(key, reference, catalogue, rates):
    cube, meta = read_mesh(key,EPOCH)
    h = meta["hubble_kms_mpc"]
    np.testing.assert_allclose(h,rates["q" if key=="failed" else key],rtol=1.e-10,atol=0)
    minimum = None
    for radius in (2,4):
        _,d,stats = aperture(key,cube,meta,radius,catalogue)
        if key != "failed":
            assert stats == reference[key][f"r{radius}"]
        # H + (r . v_pec)/(r . r) < 0 iff H < Hcrit, after subtracting bulk flow.
        critical = h*(1-d)
        for target in rates.values():
            direct = dict(meta,hubble_kms_mpc=target)
            ids = [np.unravel_index(i,d.shape) for i in (critical.argmax(), abs(critical-target).argmin())]
            pts = np.array([[0,0,0],[255,255,255],*ids])
            check = sample(cube,direct,pts,radius)[:,1]
            np.testing.assert_allclose(check,critical[tuple(pts.T)]/target,rtol=5e-10,atol=3e-10)
            near = abs(critical-target)<target*1.e-8
            if near.any():
                critical[near] = target*sample(cube,direct,np.argwhere(near),radius)[:,1]
        minimum = critical if minimum is None else np.minimum(minimum,critical)
    return minimum


def summarize(x, h, high):
    flag = x>h
    n = int(flag.sum())
    in_high = int((high&flag).sum())
    return dict(both=n,fraction=float(flag.mean()),upper_decile=in_high,
                upper_share=in_high/n if n else None)


def main():
    accepted = json.loads(Path("reference.json").read_text())
    rates = {k:accepted[k]["meta"]["hubble_kms_mpc"] for k in ("q","l")}
    assert 0 < rates["q"] < rates["l"]
    catalogue = np.load("catalogue.npz",allow_pickle=False)
    rejected = np.load("diagnostic.npz",allow_pickle=False)
    np.testing.assert_array_equal(rejected["q_xyz"],catalogue["q_xyz"])
    results = dict(H_km_s_Mpc=rates, comparison="instantaneous H substitution only")
    for key in ("q","l","failed"):
        density = environment("q" if key=="failed" else key)
        high = density>=np.quantile(density,.9)
        del density
        x = compression(key,accepted,rejected if key=="failed" else catalogue,rates)
        trial = {k:summarize(x,h,high) for k,h in rates.items()}
        assert trial["q"]["both"]>=trial["l"]["both"]
        if key!="failed":
            assert trial[key]["both"]==accepted[key]["both"]
            baseline = accepted[key]["long_wave_association"]
            assert trial[key]["upper_decile"]==(baseline["overlap"] if baseline else 0)
            results[key] = trial
        if key=="q":
            q = x
        elif key=="failed":
            for k,h in rates.items():
                common = int(((q>h)&(x>h)).sum())
                union = int(((q>h)|(x>h)).sum())
                trial[k].update(common=common,union=union,jaccard=common/union if union else None,
                                lost=int(((q>h)&(x<=h)).sum()),gained=int(((q<=h)&(x>h)).sum()))
            results["rejected_1797701_diagnostic_only"] = trial
    results["warning"] = "1797701 failed. No convergence claim. No modified expansion history was integrated."
    Path("thresholds.json").write_text(json.dumps(results,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
