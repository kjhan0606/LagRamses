"""Matched z=49 to 48 Riemann-solver contrast at fixed reconstruction."""
from pathlib import Path
import csv
import json
import sys
import numpy as np

from paired_mesh_audit import evaluate,shift
from paired_sonic import write_table


def run(root,prior):
    accepted = json.loads((prior/"audit.json").read_text())
    with (prior/"growth.csv").open() as f:
        archived = {(r["case"],int(r["base"]),float(r["z"])):r for r in csv.DictReader(f)}
    results,rows,changes,fields = {},[],[],{}
    for line in (root/"cases.txt").read_text().splitlines()[1:]:
        name,l,case,steps,build,parent,inputs=line.split()
        level,n=int(l),int(steps)
        print(name,flush=True)
        new,old=root/name,root.parent/parent/case
        for sub in ("ic"+l,"ic"+str(level+1)):
            if not (new/sub).samefile(old/sub):
                raise ValueError("Different ICs")
        for lev in (level,level+1):
            f=f"run/paired_force_{lev}.tsv"
            if (new/f).read_bytes()!=(old/f).read_bytes():
                raise ValueError("Initial force changed")
        key="run/effective.nml"
        nml = (new/key).read_text()
        if nml.count("riemann='hllc'")!=1 or nml.replace("riemann='hllc'","riemann='llf'")!=(old/key).read_text():
            raise ValueError("Unmatched controls")
        all_a = []
        for solver,folder in (("llf",old),("hllc",new)):
            records = []
            state,a,F = evaluate(folder,level,case,"lcdm",n,"native",int(case=="baseline"),records)
            all_a.append(a)
            if solver=="llf":
                refstate = accepted[str(level)+"_"+case].copy()
                if level==5:
                    seed = F[49.]["0_7"]
                    orig = fields[4,case,solver][49.]["0_7"]
                    state["seed_relative_shift"] = np.linalg.norm(seed-orig)/np.linalg.norm(orig)
                if json.loads(json.dumps(state,allow_nan=False))!=refstate:
                    raise ValueError("Earlier run failed to reproduce")
                for r in records:
                    ref = archived[case,level,r["z"]]
                    np.testing.assert_allclose([r[k] for k in r if k!="case"],
                                               [float(ref[k]) for k in r if k!="case"],rtol=1.e-13,atol=0.)
            fields[level,case,solver] = F
            results[name+"_"+solver]=state
            for r in records:
                rows.append(dict(solver=solver,**r))
        np.testing.assert_array_equal(*all_a)
        for band in F[49.]:
            llf,hllc = [fields[level,case,k] for k in ("llf","hllc")]
            np.testing.assert_array_equal(llf[49.][band],hllc[49.][band])
            for z in (48.75,48.5,48.):
                d = shift(llf[z][band]-llf[49.][band],hllc[z][band]-hllc[49.][band])
                changes.append(dict(pair=name,band=band,z=z,**d))
    for case in ("baseline","flat"):
        for solver in ("llf","hllc"):
            f,g = [fields[l,case,solver] for l in (4,5)]
            for band in f[49.]:
                for z in (48.75,48.5,48.):
                    d = shift(f[z][band]-f[49.][band],g[z][band]-g[49.][band])
                    changes.append(dict(pair=case+"_"+solver,band=band,z=z,**d))
    write_table("growth.csv",rows)
    write_table("vectors.csv",changes)
    with Path("audit.json").open("x") as f:
        json.dump(results,f,indent=2,allow_nan=False)
        f.write("\n")


if __name__=="__main__":
    run(*map(Path,sys.argv[1:]))
