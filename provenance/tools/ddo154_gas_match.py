"""Do the same rings still match? Compare observed residuals to the gas response."""
import csv
import io
import json
from contextlib import redirect_stdout
from pathlib import Path
import numpy as np

with redirect_stdout(io.StringIO()):
    import ddo154_acceleration as base

f = np.genfromtxt("parent/fields.csv", delimiter=",", names=True)
reported = {}
for row in csv.DictReader(open("parent/responses.csv")):
    key = (float(row["height"]), int(row["box"]), int(row["mesh"]), int(row["strength"]),
           row["corr"], row["design"], row["anchor"], float(row["stellar"]), float(row["concentration"]))
    assert key not in reported
    reported[key] = row

checks, fits = [], []
for (h, (box, mesh)), (b, q) in base.A.items():
    for strength in (1, 16):
        rows = f[(f["height"]==h)&(f["box"]==box)&(f["mesh"]==mesh)&(f["strength"]==strength)]
        np.testing.assert_array_equal(rows["arcsec"], base.angles)
        np.testing.assert_array_equal([rows["baryon"], rows["qumond"]], [b,q])
        db, dq = rows["delta_b"], rows["delta_q"]
        bs, qs = b-db, q-dq
        assert min(bs)>0 and min(qs)>0
        setup = dict(height=h, box=box, mesh=mesh, strength=strength)
        for k, (i, j) in enumerate(base.pairs):
            w = base.P[k]
            checks.append(dict(**setup, inner=base.angles[i], outer=base.angles[j],
                before=np.log10(b[j]/b[i]), after=np.log10(bs[j]/bs[i]),
                obs=w@base.measurements["circular","diagonal","matched"][0],
                error=np.sqrt(base.measurements["circular","diagonal","matched"][2][k,k]),
                Q=w@q, Q_smooth=w@qs, response_Q=w@dq, response_N=w@db,
                response_gap=w@(dq-db)))
        for (profile,corr,design), (obs,T,C) in base.measurements.items():
            if profile != "circular":
                continue
            for key, dark in base.dark.items():
                record = reported.pop((h,box,mesh,strength,corr,design,*key))
                M = base.designs[design]
                def inner(a, v):
                    return (M@a)@np.linalg.solve(C,M@v)
                for col, gap in [("full", q-b-dark),("smoothed",qs-bs-dark),("response",dq-db)]:
                    np.testing.assert_allclose(inner(gap,gap), float(record[col])**2, rtol=1.e-10,atol=1.e-13)
                for model, smooth, t in [("Q",qs,dq),("N",bs+dark,db)]:
                    if model=="Q" and key!=next(iter(base.dark)):
                        continue
                    # Compare smooth + amplitude * template to the measured acceleration.
                    residual = obs-smooth
                    info = inner(t,t)
                    assert info>0
                    coef = inner(t,residual)/info
                    err = 1/np.sqrt(info)
                    np.testing.assert_allclose(1/err, float(record["qumond" if model=="Q" else "baryon"]),rtol=1.e-9)
                    z0, z1 = coef/err, (coef-1)/err
                    # Independently recover the change in the whitened squared residual.
                    chi0 = base.norm(T@residual)**2
                    chi1 = base.norm(T@(residual-t))**2
                    np.testing.assert_allclose(chi0-chi1, z0*z0-z1*z1, atol=1.e-10)
                    fits.append(dict(**setup, corr=corr, design=design, model=model,
                                     halo=str(key) if model=="N" else "", amplitude=coef, error=err,
                                     z_smooth=z0, z_original=z1, chi2_gain=chi0-chi1))
assert len(checks)==32 and len(fits)==1824 and not reported
base.write_csv("matched.csv",checks)
base.write_csv("fits.csv",fits)
report = {}
for strength in (1,16):
    row = {}
    for i in (150,180):
        part = [p for p in checks if p["strength"]==strength and p["inner"]==i]
        row[str(i)] = {k:base.span([p[k] for p in part]) for k in
                     ("before","after","response_gap","response_Q","response_N","obs","error")}
        row[str(i)]["within_005"] = sum(int(abs(p["after"])<=.05) for p in part)
    for model in ("Q","N"):
        sub = [p for p in fits if p["strength"]==strength and p["model"]==model and
               p["design"]=="matched" and p["box"]==64 and p["mesh"]==1024]
        row[model] = {k:base.span([p[k] for p in sub]) for k in
                     ("amplitude","error","z_smooth","z_original","chi2_gain")}
    report[str(strength)] = row
print(json.dumps(report,indent=2,allow_nan=False))
