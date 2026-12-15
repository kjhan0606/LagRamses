"""Check inclusion of modes 7 < |j| <= 15 at fixed gravity, expansion and AMR."""
from pathlib import Path
import json
import sys
import numpy as np

from paired_harmonics import (average, modes, compare, extract, force_prediction, shells,
                              H0, norm, write, BANDS)
from paired_mesh_audit import evaluate


def run(current, narrow, parent, last):
    if last not in (5,6):
        raise ValueError("Unexpected resolution")
    prior=json.loads((parent/"clock.json").read_text())
    dct={}
    epoch=[]
    history=[]
    states={}
    for lev in range(5,last+1):
        n=2**lev
        for tag,src in (("j7",narrow),("j15",current)):
            base=src/str(lev)
            print(tag,lev,flush=True)
            cube={}
            for branch in ("newtonian","qumond"):
                path=base/branch
                if (path/"run/effective.nml").read_bytes()!=(narrow/str(lev)/branch/"run/effective.nml").read_bytes():
                    raise ValueError("Changed gas run parameters")
                for l in (lev,lev+1):
                    if not (path/f"ic{l}").samefile(base/f"ic{l}"):
                        raise ValueError("Different gas and QUMOND ICs")
                h=[]
                state,a,m=evaluate(path,lev,branch,branch,68,"0.02",9,h)
                if state["hits"]!=0:
                    raise ValueError("Slope limiter active")
                states[f"{n}_{tag}_{branch}"]=state
                for row in h:
                    history.append(dict(seed=tag,**row))
                (initial,final),clock=extract(path/"run",n)
                np.testing.assert_array_equal(clock[:,1],a)
                np.testing.assert_equal(clock[-1,1],prior["final_a"])
                if branch=="newtonian":
                    cube["initial"]=initial
                    cube["clock"]=clock
                    f0=m
                else:
                    np.testing.assert_array_equal(initial,cube["initial"])
                    np.testing.assert_array_equal(clock,cube["clock"])
                    for z in sorted(m):
                        if z==49:
                            continue
                        for band in m[z]:
                            dct[n,tag,z,band]=m[z][band]-f0[z][band]
                cube[branch]=final
            if tag=="j7":
                with np.load(parent/f"dense_{n}.npz",allow_pickle=False) as archive:
                    for key in cube:
                        np.testing.assert_array_equal(archive[key],cube[key])
                clock7=cube["clock"]
            else:
                np.testing.assert_array_equal(clock7,cube["clock"])
                np.savez_compressed(f"extended_{n}.npz",**cube)
            f={k:modes(average(cube[k],32)) for k in ("initial","qumond","newtonian")}
            f["difference"]=f["qumond"]-f["newtonian"]
            f["taylor"]=force_prediction(cube["initial"],128,clock[0,1],
                            (clock[-1,3]-clock[0,3])/H0,7 if tag=="j7" else 15)
            dct[n,tag]=f
        for z in sorted(m):
            if z!=49.:
                for band in m[z]:
                    epoch.append(dict(base=n,z=z,band=band,
                                      **compare(dct[n,"j7",z,band],dct[n,"j15",z,band])))
    rows=[]
    for n in (32,64)[:last-4]:
        for lo,hi in BANDS:
            mask=(shells(32)>lo*lo)&(shells(32)<=hi*hi)
            narrow_f=dct[n,"j7"]
            extended=dct[n,"j15"]
            delta=extended["difference"][mask]
            init=extended["initial"][mask]
            initial_change=norm(init-narrow_f["initial"][mask])
            q=extended["qumond"][mask]
            neu=extended["newtonian"][mask]
            basic=dict(base=n,band=f"{lo}_{hi}",initial_added=initial_change,
                       initial=norm(init),growth_N=norm(neu-init),growth_Q=norm(q-init),
                       rms_N=norm(neu),rms_Q=norm(q),added_over_gap=initial_change/norm(delta))
            options={"j7_vs_j15":narrow_f["difference"][mask],
                     "taylor_vs_j15":extended["taylor"][mask]}
            if n==64:
                options["mesh32_vs_mesh64"]=dct[32,"j15"]["difference"][mask]
            for label,other in options.items():
                rows.append(dict(**basic,pair=label,**compare(other,delta)))
    write("endpoint.csv",rows)
    write("epochs.csv",epoch)
    write("history.csv",history)
    Path("audit.json").write_text(json.dumps(states,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    run(*map(Path,sys.argv[1:4]),int(sys.argv[4]))
