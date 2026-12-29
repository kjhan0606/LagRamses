"""Report changes between 128 and 256 cells at fixed physical apertures."""
import csv
import json
import sys
from pathlib import Path

import numpy as np

from iv_live import R, FIELDS, N, RING_WIDTH
from iv_budget import split


def read(path):
    with Path(path).open() as f:
        return list(csv.DictReader(f))


def number(rows,key):
    v = np.array([float(a[key]) for a in rows])
    assert np.isfinite(v).all()
    return v


def profile(a,b):
    """Coarse and fine arrays. Use the finer L2 norm in the denominator."""
    change = a-b
    denom = np.linalg.norm(b)
    return dict(coarse=a.tolist(),fine=b.tolist(),difference=change.tolist(),
                max_abs_difference=float(max(abs(change))),
                relative_L2=float(np.linalg.norm(change)/denom) if denom else None,
                same_nonzero_sign=int(np.count_nonzero(a*b>0)))


def check(stage):
    assert N==256 and RING_WIDTH==20./128
    live = stage=="20myr"
    assert live or stage=="first"
    meta = {}
    for label,path in (("coarse",Path("coarse")),("fine",Path("."))):
        meta[label] = {}
        for m in FIELDS:
            report = json.loads((path/m/"report.json").read_text())
            assert report["model"]==m and report["stage"]==stage
            if label=="fine":
                assert report["mesh"]==256 and report["ring_width_kpc"]==RING_WIDTH
            for epoch in ("initial","final"):
                rings = read(path/m/(epoch+".csv"))
                np.testing.assert_allclose(number(rings,"radius_kpc"),R,atol=1.e-12,rtol=0)
            meta[label][m] = report["time_myr"]
    out = dict(stage=stage,radii_kpc=R.tolist(),time_myr=meta,models={})
    for times in meta.values():
        if live:
            assert all(20.<=t<20.5 for t in times.values())
        else:
            assert all(0.<t<.5 for t in times.values())
    for m in ("strong","halo"):
        a,b = [[x for x in read(p) if x["branch"]==m and x["reference"]=="weak"]
               for p in ("coarse/response.csv","response.csv")]
        for data in (a,b):
            np.testing.assert_allclose(number(data,"radius_kpc"),R,rtol=0,atol=1.e-12)
        body = {}
        for axis,column in (("R","mean_vr_kms"),("phi","vphi_kms"),("z","mean_vz_kms")):
            raw = axis+"_raw_kms"
            rate = axis+"_scaled_kms"
            for label,folder,rows in (("coarse",Path("coarse"),a),("fine",Path(),b)):
                v = number(read(folder/m/"final.csv"),column)-number(read(folder/"weak/final.csv"),column)
                np.testing.assert_allclose(number(rows,raw),v,atol=1.e-12,rtol=0.)
            body[axis+"_initial_kms_per_myr"] = profile(
                number(a,axis+"_initial_kms_per_myr"),number(b,axis+"_initial_kms_per_myr"))
            # First-step durations differ by mesh. Compare mean rates and
            # reserve equal-epoch velocity comparisons for the 20 Myr runs.
            def scaled(rows):
                t = np.minimum(number(rows,"time_myr"),number(rows,"ref_time_myr"))
                return number(rows,rate)/t
            body[axis+"_mean_rate_kms_per_myr"] = profile(scaled(a),scaled(b))
            if live:
                body[axis+"_kms"] = profile(number(a,raw),number(b,raw))
                body[axis+"_linear_20myr_kms"] = profile(20.*scaled(a),20.*scaled(b))
        for epoch in (("initial","final") if live else ("initial",)):
            fine = split(m,epoch)
            weak = split("weak",epoch)
            coarse = [x for x in read("coarse/terms.csv") if x["branch"]==m and x["epoch"]==epoch]
            assert len(coarse)==1
            values = {}
            for key,value in fine.items():
                x,y = float(coarse[0][key]), value-weak[key]
                values[key] = dict(coarse=x,fine=y,change=y-x,same_sign=bool(x*y>0))
            body[epoch+"_terms_dex"] = values
        out["models"][m] = body
    if live:
        budgets = [json.loads(Path(p).read_text()) for p in ("coarse/budget.json","budget.json")]
        out["energy_and_momentum"] = {m:{k:[u[m][k] for u in budgets]
            for k in ("residual","Lz_fraction","gas_change","kinetic_change","thermal_change")}
            for m in FIELDS}
        a,b = read("coarse/recovery.csv"),read("recovery.csv")
        assert len(a)==len(b)==9
        for key in ("inclination","fwhm_kpc"):
            np.testing.assert_array_equal(number(a,key),number(b,key))
        out["spectra_dex"] = profile(number(a,"fit_dex"),number(b,"fit_dex"))
        out["spectra_dex"]["inclination_deg"] = number(a,"inclination").tolist()
        out["spectra_dex"]["beam_kpc"] = number(a,"fwhm_kpc").tolist()
    Path("grid.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    for m,v in out["models"].items():
        print(m,"radial acceleration L2 change",v["R_initial_kms_per_myr"]["relative_L2"],
              "radial response rate L2 change",v["R_mean_rate_kms_per_myr"]["relative_L2"])
        if live:
            print(m,v["final_terms_dex"])


if __name__=="__main__":
    check(sys.argv[1])
