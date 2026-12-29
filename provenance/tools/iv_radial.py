"""Compare the initial differential radial force to relative velocities."""
import csv
import json
import sys
from pathlib import Path

import numpy as np

from iv_live import (read_grafic, stellar_density, gravity, ring_force, X, S, N,
                     BOX_KPC, RING_WIDTH, UNIT_V, UNIT_T, MYR, R)


def rows(model, epoch):
    with Path(model,epoch+".csv").open() as f:
        return [{k:float(v) for k,v in row.items()} for row in csv.DictReader(f)]


def main(stage):
    rho = read_grafic(Path("ic/ic_d"),N)
    seed = json.loads(Path("seed.json").read_text())
    total = rho + stellar_density(N,seed)
    force = {}
    profiles = {}
    t = {}
    for m in ("weak","strong","halo"):
        profiles[m] = dict(initial=rows(m,"initial"),final=rows(m,"final"))
        report = json.loads(Path(m,"report.json").read_text())
        assert report["stage"]==stage
        t[m] = report["time_myr"]
        bar,force[m] = gravity(total,m)
        for key,ref in (("radius_kpc",R),("gbar",bar),("gravity",ring_force(force[m]))):
            np.testing.assert_allclose([r[key] for r in profiles[m]["initial"]],ref,rtol=1.e-10,atol=0.)
    table = []
    summary = {}
    for m in ("strong","halo"):
        ref = "weak"
        t0 = min(t[m],t[ref])
        acc = (force[m]-force[ref])*UNIT_V*MYR/UNIT_T
        sub = []
        for i,r in enumerate(R):
            mask = abs(S*BOX_KPC-r)<RING_WIDTH/2.
            x,y = np.where(mask)
            c,s = X[x,None]/S[mask,None],X[y,None]/S[mask,None]
            avg = lambda arr: float(np.average(arr,weights=rho[mask]))
            ar = avg(c*acc[0][mask]+s*acc[1][mask])
            az = avg(acc[2][mask])
            aph = avg(c*acc[1][mask]-s*acc[0][mask])
            data = dict(branch=m,reference=ref,radius_kpc=r,time_myr=t[m],ref_time_myr=t[ref])
            for axis,key,a in (("R","mean_vr_kms",ar),("phi","vphi_kms",aph),("z","mean_vz_kms",az)):
                def change(h):
                    return profiles[h]["final"][i][key]-profiles[h]["initial"][i][key]
                assert profiles[m]["initial"][i][key]==profiles[ref]["initial"][i][key]
                data[axis+"_initial_kms_per_myr"] = a
                data[axis+"_raw_kms"] = change(m)-change(ref)
                # Correct the small step mismatch to first order. At the
                # finite endpoint this is only a sensitivity estimate.
                data[axis+"_scaled_kms"] = t0*(change(m)/t[m]-change(ref)/t[ref])
                data[axis+"_prediction_kms"] = t0*a
            sub.append(data)
        table.extend(sub)
        def col(key):
            return np.array([row[key] for row in sub])
        expected,observed = col("R_prediction_kms"),col("R_scaled_kms")
        assert np.linalg.norm(expected)>0
        summary[m+"_minus_weak"] = dict(
            shorter_myr=t0,same_radial_sign_count=int(np.sum(expected*observed>0)),
            radial_relative_L2=np.linalg.norm(observed-expected)/np.linalg.norm(expected),
            radial_raw_max_kms=max(abs(col("R_raw_kms"))),
            radial_scaling_max_shift_kms=max(abs(col("R_raw_kms")-observed)),
            tangential_raw_max_kms=max(abs(col("phi_raw_kms"))),
            vertical_raw_max_kms=max(abs(col("z_raw_kms"))))
    with open("response.csv","x",newline="") as f:
        out = csv.DictWriter(f,fieldnames=table[0],lineterminator="\n")
        out.writeheader()
        out.writerows(table)
    Path("summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main(sys.argv[1])
