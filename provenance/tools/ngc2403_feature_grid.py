"""Compare the registered THINGS feature across matched mesh and box sequences."""
import json
from pathlib import Path

import numpy as np

from ngc2403_radial_contrast import contrast_weights


SAMPLE = np.array([13.,15.,17.]) * (3.16/3.2)


def feature(r, q, n):
    if (len(r)<3 or not np.all(np.diff(r)>0) or r[0]>SAMPLE[0] or r[-1]<SAMPLE[-1]
            or not np.isfinite([r,q,n]).all() or np.any(r<=0) or np.any(q<=0) or np.any(n<=0)):
        raise ValueError("Invalid speed or incomplete angular coverage")
    speeds = np.stack([np.interp(SAMPLE,r,v) for v in (q,n)])
    _, (w,) = contrast_weights(np.log10(SAMPLE),1)
    logs = 2*np.log10(speeds)-np.log10(SAMPLE)
    values = logs@w
    return dict(speed_km_s=speeds.tolist(),contrast_dex=values.tolist(),
                signed_gap_dex=float(values[0]-values[1]))


def changes(series):
    records = []
    for (a,old),(b,new) in zip(list(series.items())[:-1],list(series.items())[1:]):
        ratio = np.asarray(new["speed_km_s"])/np.asarray(old["speed_km_s"])
        q,n = np.array([old["contrast_dex"],new["contrast_dex"]]).T
        gaps = q[:,None]-n[None,:]
        records.append(dict(start=a,end=b,force_fractional_change=(ratio**2-1).tolist(),
                            contrast_change_dex=[float(q[1]-q[0]),float(n[1]-n[0])],
                            matched_gap_change_dex=float(gaps[1,1]-gaps[0,0]),
                            crossed_gap_dex=gaps.tolist(),
                            sign_preserved=bool(gaps.min()>1e-13 or gaps.max() < -1e-13)))
    return records


def report(folder):
    def read(name):
        return np.genfromtxt(folder/name,delimiter=",",names=True,dtype=None,encoding="utf-8")
    grids = read("resolution_rings.csv")
    boxes = read("inputs/boxes.csv")
    halo = read("inputs/photometric.csv")
    pilot = json.loads((folder/"inputs/pilot.json").read_text())
    anchor = pilot["NGC2403"]["windows_by_halfwidth_kpc"]["2.0"]["fixed_models"]
    results = {}
    for ml in (.5,.7):
        g = grids[grids["stellar_ml"]==ml]
        h = halo[halo["stellar_ml"]==ml]
        r = g["radius_kpc"]
        np.testing.assert_array_equal(r,h["radius_kpc"])
        mesh = {m:feature(r,g[f"qumond_{m}"],g[f"photometric_nfw_{m}"]) for m in (256,512,1024)}
        volume = {}
        for side in (64,96,128,192,256):
            b = boxes[(boxes["stellar_ml"]==ml)&(boxes["model"]=="vqumond")&(boxes["box_kpc"]==side)]
            b = np.sort(b,order="radius_kpc")
            np.testing.assert_array_equal(r,b["radius_kpc"])
            # Replace only the baryon contribution. The archived fitted halo is unused.
            vb2 = h["vbar"]**2 * b["gbar_m_s2"]/h["gbar_m_s2"]
            vn = np.sqrt(vb2 + (h["vnfw"]**2-h["vbar"]**2))
            volume[side] = feature(r,b["vmodel_km_s"],vn)
            if side in (64,256):
                ref = (g["qumond_512"],g["photometric_nfw_512"]) if side==64 else (h["vqumond"],h["vnfw"])
                np.testing.assert_allclose([b["vmodel_km_s"],vn],ref,atol=1e-5,rtol=0.)
        expected = anchor[str(ml)]
        np.testing.assert_allclose(volume[256]["contrast_dex"],
                                   [expected["QUMOND"],expected["NFW_nominal"]],atol=1e-11,rtol=0.)
        results[str(ml)] = dict(mesh_at_64_kpc=mesh,box_at_0125_kpc=volume,
                                mesh_changes=changes(mesh),box_changes=changes(volume))
    return dict(model_order=["QUMOND","photometric_NFW"],radii_kpc_at_3p16_Mpc=SAMPLE.tolist(),
                by_stellar_ml=results)


if __name__=="__main__":
    print(json.dumps(report(Path.cwd()),indent=2,allow_nan=False))
