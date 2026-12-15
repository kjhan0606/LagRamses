"""Matched histories for the three gravity branches across three AMR spacings."""
import json
from pathlib import Path
import sys
import numpy as np
from paired_mesh_audit import TARGETS, evaluate, shift
from paired_sonic import write_table


def compare(roots):
    if len(roots)!=3:
        raise ValueError("Require three mesh sizes")
    cases=(roots[-1]/"cases.txt").read_text().splitlines()[1:]
    if cases!=["lcdm lcdm 60 native 9","newtonian newtonian 68 0.02 9","qumond qumond 68 0.02 9"]:
        raise ValueError("Unexpected trajectories")
    records, fields, clocks, growth, changes = {}, {}, {}, [], []
    for lev,root in enumerate(roots,4):
        for row in cases:
            case,branch,steps,dt,slope=row.split()
            print(lev,case,flush=True)
            stats,clock,mode=evaluate(root/case,lev,case,branch,int(steps),dt,int(slope),growth)
            clocks[lev,case]=clock
            fields[lev,case]=mode
            records[f"{lev}_{case}"]=stats
            if lev>4:
                np.testing.assert_allclose(clock,clocks[4,case],rtol=2.e-12,atol=0)
                orig=fields[4,case][49.]["0_7"]
                delta=mode[49.]["0_7"]-orig
                if np.linalg.norm(delta)>1.e-6*np.linalg.norm(orig):
                    raise ValueError("Inconsistent initial modes")
        np.testing.assert_array_equal(clocks[lev,"newtonian"],clocks[lev,"qumond"])
        for band in fields[lev,"qumond"][49.]:
            np.testing.assert_array_equal(fields[lev,"newtonian"][49.][band],fields[lev,"qumond"][49.][band])
    for z in TARGETS:
        for band in fields[4,"qumond"][z]:
            for case in ("lcdm","newtonian","qumond","Q_minus_N"):
                def signal(l):
                    if case=="Q_minus_N":
                        return fields[l,"qumond"][z][band]-fields[l,"newtonian"][z][band]
                    return fields[l,case][z][band]-fields[l,case][49.][band]
                first,second,third=map(signal,(4,5,6))
                for base,low,high in ((16,first,second),(32,second,third)):
                    changes.append(dict(case=case,band=band,z=z,coarse=base,fine=2*base,**shift(low,high)))
    write_table("growth.csv",growth)
    write_table("vectors.csv",changes)
    Path("audit.json").write_text(json.dumps(records,allow_nan=False,indent=2)+"\n")


if __name__=="__main__":
    compare(list(map(Path,sys.argv[1:])))
