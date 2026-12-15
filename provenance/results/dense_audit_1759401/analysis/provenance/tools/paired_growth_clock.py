"""Distinguish expansion-matched and elapsed-time-matched growth after z=49."""
import csv
import json
from pathlib import Path
import sys

import numpy as np

from paired_growth import HUBBLE_MYR, at, elapsed_myr, modes, norm, projection


def growth(seed, fields):
    l,n,q=fields
    d=q-n
    part=projection(d,seed[1])
    frac=(part*norm(seed[1])/norm(d))**2
    return dict(lcdm=norm(l)/norm(seed[0]),newtonian=norm(n)/norm(seed[1]),
                qumond=norm(q)/norm(seed[2]),ratio_Q_L=norm(q)/norm(l),
                delta_rms=norm(d),delta_parallel=part,parallel_power_fraction=frac)


def read(folder,n,branch):
    raw=np.fromfile(folder/"run/gas_base.bin",dtype="<f8").reshape(n+1,4105)
    a=raw[:,1]
    t=(raw[:,3]-raw[0,3])*HUBBLE_MYR
    d=raw[:,9:].reshape(n+1,16,16,16).transpose(0,3,2,1)
    d=d/d.mean(axis=(1,2,3),keepdims=True)-1.
    omega=.315 if branch=="lcdm" else .0493017
    calc=np.array([0.]+[elapsed_myr(a[0],aa,*map(float,np.float32([omega,1-omega]))) for aa in a[1:]])
    err=float(np.max(abs(t-calc)))
    if err>0.001:
        raise ValueError("Proper time differs from FRW integration by more than one kyr")
    samples={"initial":modes(d[0])}
    report={"max_clock_discrepancy_myr":err}
    for name,x,goal in [("z48",a,1./49.)]+[(str(dt),t,dt) for dt in (.5,1.,1.5)]:
        data,j,w=at(x,d,goal)
        samples[name]=modes(data)
        report[name]=dict(z=1/at(x,a,goal)[0]-1,myr=at(x,t,goal)[0],
                          step=j,weight=w,bracket_min_T_over_mu=float(np.min(raw[j-1:j+1,6]*raw[j-1:j+1,8])))
    return samples,report


def compute(archive,p,m):
    audit=json.loads((archive/"audit.json").read_text())["accepted"]
    scores={(s["method"],s["band"]):s for s in csv.DictReader((archive/"growth.csv").open())
            if s["z"]=="48.0"}
    results=[]
    meta={}
    for method,names in (("default",("lcdm","newtonian","qumond")),
                         ("half",("half","newtonian_half","qumond_half")),
                         ("flat",("lcdm_flat","newtonian_flat","qumond_flat"))):
        samples=[]
        for name,br in zip(names,("lcdm","newtonian","qumond")):
            src=m if br=="lcdm" or name.endswith("_flat") else p
            data,meta[name]=read(src/name,audit[name]["steps"],br)
            samples.append(data)
        for key in ("z48","0.5","1.0","1.5"):
            for band in samples[0][key]:
                start=[s["initial"][band] for s in samples]
                np.testing.assert_array_equal(start[1],start[2])
                now=[s[key][band] for s in samples]
                row=growth(start,now)
                if key=="z48":
                    ref=scores[method,band]
                    for br in ("lcdm","newtonian","qumond"):
                        np.testing.assert_allclose(row[br],float(ref[br+"_growth"]),rtol=1.e-12,atol=0.)
                    np.testing.assert_allclose(row["delta_rms"],float(ref["Q_minus_N_rms"]),rtol=1.e-12,atol=0.)
                results.append(dict(method=method,match=key,band=band,**row))
    with Path("clocks.json").open("x") as f:
        json.dump(meta,f,allow_nan=False,indent=2)
        f.write("\n")
    with Path("comparison.csv").open("x") as f:
        out=csv.DictWriter(f,fieldnames=results[0],lineterminator="\n")
        out.writeheader()
        out.writerows(results)


if __name__=="__main__":
    compute(*map(Path,sys.argv[1:]))
