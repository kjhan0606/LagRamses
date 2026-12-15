"""Construct smooth advection in RAMSES supercomoving coordinates."""
from pathlib import Path
import hashlib
import json
import sys
import numpy as np

from paired_parent_ic import store

SHAPES = {"uniform":(40.,0.),"stationary":(0.,20.),"advected":(40.,20.)}
METHODS = {"min":("llf",1),"hllc":("hllc",1),"limit":("llf",9),"flat":("llf",0)}
SOURCE = {4:("paired_sonic_1758319","f91bf136f8193eb0be746f0229f88540a20159cfaee16eaa7b03815bb3697ea5"),
          5:("paired_mesh_1758466","4dbfb723b309e9b7511c97da65c227c3c865e1f51708bff7cb36a6c4931a9137")}
MODE = 2
STEPS = 28


def velocity(x, shape):
    u,amp = SHAPES[shape]
    phase = 2*np.pi*MODE*x
    return np.stack((np.full_like(x,u),amp*np.cos(phase),amp*np.sin(phase)))


def write_ic(folder,level,base,shape):
    folder.mkdir(parents=True)
    n = 2**level
    x = (np.arange(n)+.5)/n
    v = velocity(x,shape)
    a = np.zeros((n,)*3)
    results = {"deltab":store(folder/"ic_deltab",a,.315)}
    for axis,b in zip("xyz",v):
        values = np.broadcast_to(b,a.shape)
        results["velb"+axis] = store(folder/("ic_velb"+axis),values,.315)
    if level==base:
        sub = slice(3*n//8,5*n//8)
        a[sub,sub,sub] = 1.
    results["refmap"] = store(folder/"ic_refmap",a,.315)
    return results


def namelist(results,base,method):
    name,sha=SOURCE[base]
    path=results/name/"simulation/baseline/run/effective.nml"
    if hashlib.sha256(path.read_bytes()).hexdigest()!=sha:
        raise ValueError("Baseline namelist changed")
    solver,slope=METHODS[method]
    x=path.read_text()
    for old,new in [(" pic=.true."," pic=.false."),
                    (" nparttot="+str({4:10000,5:150000}[base])," nparttot=0"),
                    (" gravity_type=0"," gravity_type=1\n gravity_params=3*0.0d0"),
                    (" slope_type=1"," slope_type="+str(slope)),
                    (" riemann='llf'"," riemann='"+solver+"'")]:
        if x.splitlines().count(old)!=1:
            raise ValueError("Missing "+old)
        x=x.replace(old+"\n",new+"\n")
    for key in (" nstepmax="+str(STEPS)," aexp_step_limit=0.00075"," hydro=.true.",
                " pressure_fix=.false."," poisson=.true."," ic_refmap_fixed=.true.",
                " noutput=1"," aout=1.1"," tout=1.0d100"," foutput=1000000000"," fbackup=1000000000"):
        if x.splitlines().count(key)!=1:
            raise ValueError(key)
    return x


def stage(root,results):
    table=["name base shape method solver slope"]
    inputs={}
    for base in (4,5):
        for shape in SHAPES:
            ic=root/"fields"/str(2**base)/shape
            for l in (base,base+1):
                f=ic/f"ic{l}"
                inputs[str(f.relative_to(root))]=write_ic(f,l,base,shape)
            for method,(solver,slope) in METHODS.items():
                name=f"{method}{2**base}_{shape}"
                table.append(f"{name} {base} {shape} {method} {solver} {slope}")
                d=root/name
                (d/"run").mkdir(parents=True)
                for l in (base,base+1):
                    (d/f"ic{l}").symlink_to(ic/f"ic{l}",target_is_directory=True)
                p=d/"run/effective.nml"
                p.write_text(namelist(results,base,method))
                print(p.resolve())
    (root/"cases.txt").write_text("\n".join(table)+"\n")
    (root/"fields.json").write_text(json.dumps(inputs,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    stage(Path.cwd(),Path(sys.argv[1]))
