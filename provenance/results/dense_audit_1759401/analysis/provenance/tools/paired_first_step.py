"""Stage and check the first native LCDM and paired gas-only coarse passes."""
import hashlib
import json
from pathlib import Path
import re
import sys

import numpy as np

from paired_step_inventory import initial_gas_pair,reference,settings,verify

CASES = ("lcdm","newtonian","qumond")


def stage(root,parent,template):
    raw = template.read_bytes()
    if hashlib.sha256(raw).hexdigest()!="5dbca06a136a1a5e39388d59cdcdc28a1b9338fd0eebf788829395b9228241f5":
        raise ValueError("Changed base namelist")
    for branch in CASES:
        folder = parent/("lcdm" if branch=="lcdm" else "qumond")
        mass,_,cold = reference(folder,branch)
        run = root/branch/"run"
        run.mkdir(parents=True)
        for level in ("ic4","ic5"):
            (run.parent/level).symlink_to((folder/level).resolve(strict=True))
        nml = run/"effective.nml"
        text = settings(raw.decode(),branch).replace(" gravity_type=0"," gravity_type=0\n maxiter_fine=100")
        with nml.open("x") as stream:
            stream.write(text)
        if nml.read_text()!=text or text.count(" maxiter_fine=100")!=1:
            raise ValueError("Invalid solver policy")
        print(nml.resolve(),f"initial_gas={mass[0]:.16g} initial_cdm={cold:.16g}")


def log_check(log,branch,*,steps=1,base=4):
    if re.search(r"failed to converge|NaN/Inf detected|NaN detected|FATAL:|ERROR:|Aborting|GRID_GROW|"
                 r"Floating point exception|QUMOND composite publication failed|RAR_AMR_MAP\] source=density",log,re.I):
        raise ValueError("Runtime or solver failure")
    for marker in ("Run completed","IC/namelist omega_b consistent","IC refinement map fixed",
                   "FFTW3 CPU direct Poisson solver enabled"):
        if marker not in log:
            raise ValueError("Missing "+marker)
    floors = re.findall(r"\[RAR_IC_DENSITY\] level=(\d+).*?active_floored=(\d+) leaf_floored=(\d+)",log)
    if not {str(base),str(base+1)}.issubset({x[0] for x in floors}) or any(int(a)+int(b) for _,a,b in floors):
        raise ValueError("Missing density checks or floored cells")
    if "NaN_CHK" not in log:
        raise ValueError("Missing NaN checks")
    for line in log.splitlines():
        if "NaN_CHK" in line:
            nums = re.findall(r"=\s*([+-]?\d+)",line)
            if len(nums)<3 or any(map(int,nums[:3])):
                raise ValueError("Nonzero or incomplete NaN check")
    tags = re.findall(r"RAR_COMPOSITE_MODEL_V1\s+([TF])\s+([0-9]+)",log)
    if branch=="lcdm":
        if tags or "FFT direct solve DONE" not in log or "RAR_QUMOND_EVOLVE_BEGIN_V1" in log:
            raise ValueError("Unexpected LCDM gravity path")
    elif tags!=[("T" if branch=="qumond" else "F","0")]*(steps+1):
        raise ValueError("Wrong composite gravity path")


def summarize(root):
    from check_qumond_cosmo_step import check_case
    result,states,ends = {},{},{}
    for branch in CASES:
        run = root/branch/"run"
        if list(run.glob("output_*")) or list(run.glob("backup_*")):
            raise ValueError("Unexpected snapshot or backup")
        log = (run/"run.log").read_text()
        log_check(log,branch)
        result[branch] = verify(log,run.parent,branch)
        if branch!="lcdm":
            # check_case infers gravity from the directory name.
            alias = root/"diagnostics"/branch
            alias.parent.mkdir(exist_ok=True)
            alias.symlink_to(run.resolve())
            def geometry(init):
                if len(init)!=4544:
                    raise ValueError("Unexpected leaf count")
                cover = np.zeros((32,32,32),int)
                for lev in (4,5):
                    size = 2**lev
                    rows = init[init[:,1]==lev]
                    xyz = rows[:,2:5]*size
                    index = np.floor(xyz).astype(int)
                    np.testing.assert_array_equal(xyz,index+.5)
                    if np.any(index<0) or np.any(index>=size):
                        raise ValueError("Out of bounds")
                    selected = np.all((index>=size*3//8)&(index<size*5//8),axis=1)
                    if np.any(selected!=(lev==5)):
                        raise ValueError("Wrong refinement location")
                    counts = np.zeros((size,)*3,int)
                    np.add.at(counts,tuple(index.T),1)
                    cover += counts if lev==5 else np.kron(counts,np.ones((2,)*3,int))
                np.testing.assert_array_equal(cover,1)
                return float(np.float32(25/.6736))
            audit,states[branch],ends[branch] = check_case(alias,1,.02,external_y=0.,parent=geometry)
            result[branch]["gas_step"] = audit
    q,n = states["qumond"],states["newtonian"]
    result["initial_gas_pair"] = initial_gas_pair(root/"qumond",q[0],n[0])
    np.testing.assert_array_equal(result["qumond"]["gas_step"]["a"],result["newtonian"]["gas_step"]["a"])
    from paired_composite import audit as check_fields
    from check_qumond_cosmo_step import read_epoch
    for branch in ("newtonian","qumond"):
        files = sorted((root/branch/"run").glob("composite_epoch_*_leaf.tsv"))
        result[branch]["composite_fields"] = [
            check_fields(rows,*read_epoch(path)[2][:2])
            for path,rows in zip(files,states[branch],strict=True)]
    from paired_initial_force import compare
    epoch = result["lcdm"]["records"][0]["a"]
    np.testing.assert_allclose(epoch,result["qumond"]["gas_step"]["a"][0],rtol=1.e-12,atol=0)
    result["initial_force"] = compare(root/"lcdm/run",states,epoch,inputs=root/"lcdm")
    volume = q[0][:,5]**3
    gap = {}
    for key,value in ends["qumond"].items():
        change = (value-ends["newtonian"][key]).reshape(len(volume),-1)
        gap[key] = float(np.sqrt(volume@np.sum(change**2,axis=1)))
    result["gas_only_rms_gap_code_units"] = gap
    from paired_response import response
    result["physical_response"] = response(root,result,q[0],ends)
    result["scope"] = "Native LCDM has its own timestep. Only the two gas-only endpoints share a clock."
    return result


if __name__=="__main__":
    if sys.argv[1]=="stage":
        stage(Path.cwd(),Path(sys.argv[2]),Path("source/tests/qumond_cosmo_step.nml.in"))
    elif sys.argv[1]=="check":
        print(json.dumps(summarize(Path.cwd()),allow_nan=False,indent=2))
    else:
        raise ValueError("Unexpected action")
