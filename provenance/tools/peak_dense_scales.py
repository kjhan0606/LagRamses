"""Dense-gas overlaps at several smoothing widths with a periodic translation control."""
from pathlib import Path
import json
import numpy as np
from scipy.ndimage import gaussian_filter
from scipy.fft import rfftn, irfftn
from g434_matched_density import grafic_density, snapshot_density


def translations(x,y):
    # All periodic shifts preserve the number, shapes and clustering of dense cells.
    z = irfftn(rfftn(x.astype(float))*rfftn(y.astype(float)).conj())
    counts = np.rint(z).astype(np.int64)
    assert np.max(abs(counts-z)) < 1e-5 and counts.min()>=0
    assert counts.sum()==x.sum()*y.sum()
    for shift in ((0,0,0),(1,-3,5)):
        assert counts[shift]==np.count_nonzero(x & np.roll(y,shift,(0,1,2)))
    raw = int(counts[0,0,0])
    return dict(common=raw, fraction=raw/int(x.sum()), mean=float(counts.mean()),
                maximum=int(counts.max()), at_least_as_large=int((counts>=raw).sum()),
                std=float(counts.std()))


def measure(fields, width, baseline):
    smoothed = [gaussian_filter(v,width,mode="wrap") if width else v for v in fields]
    levels = [.95,.99,.999]
    thresholds = np.array([np.quantile(v,levels) for v in smoothed]).T
    rows = {}
    for level, t in zip(levels, thresholds, strict=True):
        masks = [v>=k for v,k in zip(smoothed,t,strict=True)]
        q0,l0,q1,l1 = masks
        n = int(q0.sum())
        assert all(x.sum()==n for x in masks)
        assert abs(n/q0.size-(1-level))<1e-6
        both0,both1 = q0 & l0,q1 & l1
        row = dict(n=n,initial=translations(q0,l0),final=translations(q1,l1),
                   persistent_q=int((q0&q1).sum()),persistent_l=int((l0&l1).sum()),
                   common_both_times=int((both0&both1).sum()),
                   new_q_only=int((both1 & ~q0 & l0).sum()),
                   new_l_only=int((both1 & q0 & ~l0).sum()),
                   new_both=int((both1 & ~q0 & ~l0).sum()))
        assert sum(row[k] for k in ("common_both_times","new_q_only","new_l_only","new_both"))==row["final"]["common"]
        if width==1 and level==.99:
            for stage in ("initial","final"):
                assert row[stage]["common"]==baseline[stage]["box"]["both"]
                assert n==baseline[stage]["box"]["q"]==baseline[stage]["box"]["l"]
        rows[str(level)]=row
    return rows


if __name__=="__main__":
    baseline = json.loads(Path("baseline.json").read_text())
    fields = []
    for stage in ("initial","final"):
        for b in "ql":
            if stage=="initial":
                field,h = grafic_density(Path(b,"ic8/ic_deltab"))
                np.testing.assert_array_equal(h["origin_mpc"],[0]*3)
            else:
                field,h = snapshot_density(Path(b,"output_00001/data_00001.h5"))
                np.testing.assert_allclose(h["aexp"],.02000715729523397,rtol=1e-10,atol=0)
            assert field.shape==(256,)*3 and np.isfinite(field).all() and field.min()>-1
            fields.append(field)
    report = {}
    for width in (1,0,2,4):
        report[width] = measure(fields,width,baseline)
        Path(f"width_{width}.json").write_text(json.dumps(report[width],indent=2,allow_nan=False)+"\n")
    print(json.dumps(report,indent=2,allow_nan=False))
