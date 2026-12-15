"""Assess the z49 baryon-only GR transfers at the 25 Mpc/h parent modes."""
import csv
import json
import math
from pathlib import Path
import sys

import numpy as np
from qumond_camb_thermo_probe import PARENT_BAND_EDGE, lattice_comparison, profile_settings, solve

BANDS = [2*math.pi*7.01/25,16.,32.,PARENT_BAND_EDGE]
CASES = ("coarse","coarse_fixed","fine","coarse_fixed_tighter")
PAIRS = [("thermal_start","coarse","coarse_fixed"),
         ("sampling","coarse_fixed","fine"),
         ("integration","coarse_fixed","coarse_fixed_tighter")]


def summarize(root, boost):
    settings,_,_=profile_settings("parent")
    pairs=PAIRS.copy()
    data={}
    for factor in (1,2,4):
        if factor>boost:
            break
        for case in CASES if factor==1 else CASES[:2]:
            name = case if factor==1 else f"{case}_{factor}"
            src = root/name if factor==1 else Path(name)
            cfg = json.loads((src/"settings.json").read_text())
            sampling,kmax,tol=settings[case]
            if (cfg["profile"]!="parent" or cfg["case"]!=case or cfg["redshift"]!=49 or
                cfg.get("background_boost",1)!=factor or cfg["k_per_logint"]!=sampling or
                cfg["requested_kmax_Mpc_inv"]!=kmax or cfg["integration_tolerance_boost"]!=tol):
                raise ValueError("Unexpected CAMB case")
            with np.load(src/"samples.npz") as arrays:
                if arrays["redshift"].item()!=49.:
                    raise ValueError("Wrong epoch")
                data[name]=dict(arrays)
            if factor>1:
                # CAMB may move early sampling nodes as the background is refined.
                # Compare each signed spline only on the same physical lattice below.
                q,old=[data[key]["q_Mpc_inv"] for key in (name,case)]
                if not math.isclose(cfg["h"],.6736,rel_tol=1.e-14):
                    raise ValueError("Changed wavenumber convention")
                print(name,len(q),len(old),"max relative node drift",
                      np.max(abs(q/old-1)) if q.shape==old.shape else "unequal lengths",
                      "raw range",q[0],q[-1],flush=True)
                prev = case if factor==2 else f"{case}_2"
                pairs.append((f"bg_{factor//2}_to_{factor}_{case}",prev,name))
        if factor>1:
            pairs.append((f"thermal_start_bg{factor}",f"coarse_{factor}",f"coarse_fixed_{factor}"))
    report=lattice_comparison(data,BANDS,n=256,pitch=25/256,pairs=pairs)
    bands=report["bands"]
    if bands[0]["modes"]!=1418 or len(bands)!=4:
        raise ValueError("Wrong long-wave sphere")
    # Independently recompute the aggregate on one unpartitioned lattice.
    whole=lattice_comparison(data,[PARENT_BAND_EDGE],n=256,pitch=25/256,pairs=pairs)["bands"][0]
    rows=[]
    for key,left,right in pairs:
        for prop in ("density","convergence","speed_fourier_norm"):
            total=whole[key][prop]["reference_power_weight"]
            p=np.array([r[key][prop]["reference_power_weight"] for r in bands])/total
            err=np.array([r[key][prop]["residual_over_reference_rms"] for r in bands])
            np.testing.assert_allclose(p.sum(),1.,rtol=1.e-12)
            np.testing.assert_allclose(np.sqrt(p@err**2),whole[key][prop]["residual_over_reference_rms"],
                                       rtol=2.e-12,atol=1.e-18)
            for label,r in zip(("j1to7","rest_below16","16to32","above32","all"),bands+[whole]):
                item=r[key][prop]
                rows.append(dict(test=key,field=prop,band=label,modes=r["modes"],
                         reference_power_fraction=item["reference_power_weight"]/total,
                         relative_rms_difference=item["residual_over_reference_rms"],
                         correlation=item["correlation"],ratio=item["rms_ratio"]))
    with Path(f"parent_{boost}.csv").open("x") as f:
        writer=csv.DictWriter(f,fieldnames=rows[0],lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    with Path(f"parent_{boost}.json").open("x") as f:
        json.dump(report,f,indent=2,allow_nan=False)
        f.write("\n")


if __name__=="__main__":
    op,arg,val=sys.argv[1:]
    factor=int(val)
    if op=="analyze":
        summarize(Path(arg),factor)
    elif op=="solve" and arg in CASES[:2] and factor in (2,4):
        solve("parent",arg,Path(f"{arg}_{factor}"),background_boost=factor)
    else:
        raise ValueError("Bad operation")
