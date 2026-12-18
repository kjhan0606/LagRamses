"""Compare dense Eulerian regions without using either model to move the sample."""
import csv
import json
from pathlib import Path

import numpy as np
from scipy.ndimage import gaussian_filter
from g434_matched_density import grafic_density, snapshot_density


def top(x):
    threshold = np.quantile(x, .99)
    selected = x >= threshold
    assert abs(selected.mean()-.01) < 1e-6
    return selected, float(threshold)


def overlap(x,y):
    both = int(np.count_nonzero(x & y))
    return dict(q=int(x.sum()),l=int(y.sum()),both=both,union=int((x|y).sum()))


with open("catalog.tsv") as f:
    catalog = list(csv.DictReader(f,delimiter="\t"))
sites = {}
for sample,count in (("q",54),("l",13610),("random",8192)):
    group = sorted((r for r in catalog if r["sample_signs"].startswith(sample+"_")),
                   key=lambda r:int(r["source_index"]))
    assert [int(r["source_index"]) for r in group]==list(range(count))
    xyz = np.array([[int(r["i"+c]) for c in "xyz"] for r in group])
    assert len(np.unique(np.ravel_multi_index(xyz.T,(256,)*3)))==count
    sites[sample]=tuple(xyz.T)
assert len(catalog)==sum(len(v[0]) for v in sites.values())
rates = np.load("values.npz",allow_pickle=False)
result, masks, arrays = {}, {}, {}
for b in "ql":
    root = Path(b)
    info = json.loads((root/"summary.json").read_text())
    assert set(map(tuple,info["sites_xyz"]))==set(zip(*sites["q"]))
    gas, raw = grafic_density(root/"ic8/ic_deltab")
    final, hdr = snapshot_density(root/"output_00001/data_00001.h5")
    np.testing.assert_allclose([hdr["aexp"],info["aexp"]],.02000715729523397,rtol=1e-10,atol=0)
    np.testing.assert_allclose([hdr["omega_m"],hdr["omega_b"],hdr["boxlen_ini"],hdr["h0"]],
                               [.315 if b=="l" else .0493017,.0493017,100,67.36],rtol=1e-6)
    np.testing.assert_array_equal(raw["origin_mpc"],[0,0,0])
    for stage,field in (("initial",gas),("final",final)):
        assert np.isfinite(field).all() and field.min()>-1
        smooth = gaussian_filter(field,1.,mode="wrap")
        np.testing.assert_allclose(smooth[tuple(np.array(info["sites_xyz"]).T)],info[stage]["smoothed"],atol=1e-14)
        mask, threshold = top(smooth)
        masks[b,stage]=mask
        result[b+"_"+stage]=dict(p99=threshold,rms=float(smooth.std()))
        for sample,idx in sites.items():
            values = smooth[idx]
            arrays[f"{sample}_{b}_{stage}"] = values
            if stage=="initial":
                np.testing.assert_allclose(values,rates[f"{sample}_{b}_0"][:,0],atol=2e-14)
        del smooth
    del gas,final
for stage in ("initial","final"):
    x,y = masks["q",stage],masks["l",stage]
    result[stage]=dict(box=overlap(x,y),**{s:overlap(x[ix],y[ix]) for s,ix in sites.items()})
for s in sites:
    increased=[]
    for b in "ql":
        rate = rates[f"{s}_{b}_0"][:,1]
        delta = arrays[f"{s}_{b}_final"]-arrays[f"{s}_{b}_initial"]
        increased.append(delta>0)
        result[s+"_"+b] = dict(positive_rate=int((rate>0).sum()),increased=int((delta>0).sum()),
                              sign_agreement=int((rate*delta>0).sum()),median_change=float(np.median(delta)))
    result[s+"_growth"]=overlap(*increased)
np.savez_compressed("contrasts.npz",**arrays)
print(json.dumps(result,indent=2,allow_nan=False))
