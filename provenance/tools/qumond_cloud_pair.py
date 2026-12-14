"""Matched moving diagnostic clouds in two fixed AMR hierarchies."""
import argparse
import json
from pathlib import Path
import subprocess
import sys

import numpy as np

from rar_native_particles import audit

TOOLS = Path(__file__).resolve().parent
DT, STEPS, WIDTH = .0002, 4, .03125
IC = np.array([[-.065,-.012,.009,0.,.25,0.,.002],
               [ .065, .012,-.009,0.,-.25,0.,.002]])


def namelist(level, law):
    text = (TOOLS.parents[1]/"tests/qumond_cloud_pair.nml").read_text()
    if level == 5:
        text = text.replace("levelmin=4","levelmin=5").replace("levelmax=5","levelmax=6")
        text = text.replace("min_level=5","min_level=6").replace("r_refine=0.25","r_refine=0.3125")
    if law == "qumond":
        text = text.replace("use_mond=.false.","use_mond=.true.")
    return text


def geometry(leaf, level):
    fine = leaf[:,1]==level+1
    x = leaf[fine,2:5]
    h = leaf[fine,5]
    if (np.any(x-h[:,None]/2<.3125) or np.any(x+h[:,None]/2>.6875)
            or np.sum(h**3)!=.375**3 or not np.all(leaf[~fine,1]==level)):
        raise ValueError("Refinement volume differs from the common physical box")
    return fine


def measure(case, level, law):
    if (case/"effective.nml").read_text()!=namelist(level,law) or not np.array_equal(
            np.loadtxt(case/"ic/ic_part"),IC):
        raise ValueError("Different inputs")
    for pattern,count in (("particles_epoch_*",5),("particle_step_*",4),("composite_epoch_*_leaf.tsv",5)):
        if len(list(case.glob(pattern)))!=count:
            raise ValueError("Incomplete or unexpected output series")
    leaves, trajectory = [], []
    for k in range(STEPS+1):
        field = case/f"composite_epoch_{k:05d}_leaf.tsv"
        path = case/f"particles_epoch_{k:05d}.tsv"
        with field.open() as f:
            a0 = float(next(f).split()[3])
            clock = float(next(f).split()[-1])
        with path.open() as f:
            width = float(next(f).split()[2])
            particle_clock = float(next(f).split()[-1])
        if (width!=WIDTH or (a0<=0 if law=="qumond" else a0!=0)
                or not np.allclose([clock,particle_clock],k*DT,atol=1e-16,rtol=0)):
            raise ValueError("Cloud width, gravity or epoch mismatch")
        leaf = np.loadtxt(field)
        geometry(leaf,level)
        if leaves and not np.array_equal(leaf[:,:6],leaves[0][:,:6]):
            raise ValueError("Changed leaf geometry")
        leaves.append(leaf)
        subprocess.run([sys.executable,str(TOOLS/"verify_rar_composite_publication.py"),
                        str(case.parent),str(case.parent/f"verify_{case.name}_{k}.json"),
                        "--case",case.name,"--leaf-file",field.name,"--snapshots","0",
                        "--evolving","--particles"],check=True)
        body = np.loadtxt(path)
        body = body[np.argsort(body[:,1])]
        dx = body[1,4:7]-body[0,4:7]
        da = body[1,10:13]-body[0,10:13]
        trajectory.append(dict(time=clock,separation=float(np.linalg.norm(dx)),
                               relative_inward_acceleration=float(-dx@da/np.linalg.norm(dx)),
                               mean_acceleration=body[:,10:13].mean(axis=0).tolist()))
    rho,report,_,end = audit(case,leaves,STEPS,DT,confined_probe=True)
    for k,(leaf,density) in enumerate(zip(leaves,rho)):
        gas = leaf[:,6]-density
        if (np.any(density[leaf[:,1]==level]) or np.any(gas<=0)
                or abs(gas@leaf[:,5]**3-1)>1e-11 or (k==0 and np.max(abs(gas-1))>1e-11)):
            raise ValueError("Unexpected coarse deposit or inconsistent gas mass")
    return dict(audit=report,trajectory=trajectory,final_relative_velocity=(end[1,3:]-end[0,3:]).tolist())


def compare(cases):
    def vector(key):
        r = cases[key]
        return np.r_[r["trajectory"][0]["relative_inward_acceleration"],
                     r["trajectory"][-1]["separation"],r["final_relative_velocity"]]
    gaps = {l:vector(f"L{l}_qumond")-vector(f"L{l}_newtonian") for l in (4,5)}
    return dict(order=["initial_relative_inward_acceleration","final_separation","final_dvx","final_dvy","final_dvz"],
                qumond_minus_newtonian={l:v.tolist() for l,v in gaps.items()},
                fine_minus_coarse={g:(vector("L5_"+g)-vector("L4_"+g)).tolist() for g in ("newtonian","qumond")},
                change_in_gravity_gap=(gaps[5]-gaps[4]).tolist())


def main(root, prepare):
    cases = {}
    for level in (4,5):
        for law in ("newtonian","qumond"):
            case = root/f"L{level}_{law}"
            if prepare:
                case.mkdir()
                (case/"ic").mkdir()
                np.savetxt(case/"ic/ic_part",IC,fmt="%.17g")
                (case/"effective.nml").write_text(namelist(level,law))
            else:
                cases[case.name] = measure(case,level,law)
    if not prepare:
        with (root/"summary.json").open("x") as f:
            json.dump(dict(cases=cases,comparison=compare(cases)),f,indent=2,allow_nan=False)


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("root",type=Path)
    cli.add_argument("--prepare",action="store_true")
    args = cli.parse_args()
    main(args.root,args.prepare)
