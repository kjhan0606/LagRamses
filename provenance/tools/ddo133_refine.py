"""Fill the missing DDO 133 angle and resolution combinations."""
from pathlib import Path
import sys
import numpy as np
from ddo133_tilt import (photometry, stellar, radio, project, INCLINATION_DEG, GASES,
                         LIGHTS, CASES, ML, grid, FACT, RADIAL, NATIVE, OUTER, measure,
                         squared_speeds, write_csv)

OFF = (-1,1,-2,2)


def run(images,out,task):
    n,delta = task%4,OFF[task//4]
    inc = INCLINATION_DEG+delta
    p = photometry(images/"s4g")
    maps,coverage = project(CASES[n],p,stellar(p),{g:radio(images,g) for g in GASES},inc)
    out.mkdir()
    curves,checks = {},[]
    for mesh in (("base","fine") if abs(delta)==1 else ("fine",)):
        for im,ml in enumerate(ML):
            for light in LIGHTS:
                st = maps[light]*(ml/.5)
                _,h = grid(st.sum(),ml,"assigned")
                for gas in GASES:
                    fields,_ = measure(st,maps[gas],mesh,None,"")
                    q,g = [fields[name+"_mean"][1]*RADIAL*FACT for name in ("q","g")]
                    v = np.sqrt(squared_speeds(q,g,h)[:,NATIVE[OUTER]])
                    if v.shape!=(19,6) or not np.isfinite(v).all() or (v<=0).any():
                        raise ValueError("Invalid speed")
                    key = f"{mesh}_{im}_{light}_{gas}"
                    curves[key] = v
                    checks.append(dict(task=task,inc=inc,key=key,stellar=st.sum(),gas=maps[gas].sum(),
                                       minimum=v.min(),maximum=v.max()))
                    print(task,inc,key,flush=True)
    if len(curves)!=(24 if abs(delta)==1 else 12):
        raise ValueError("Incomplete grid")
    np.savez_compressed(out/"curves.npz",**curves)
    write_csv(out/"checks.csv",checks)
    write_csv(out/"coverage.csv",coverage)


if __name__=="__main__":
    run(Path(sys.argv[1]),Path(sys.argv[2]),int(sys.argv[3]))
