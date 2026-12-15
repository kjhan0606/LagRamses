"""Exercise the archived SSP at first return for explicit and reader-default Z."""
from pathlib import Path
import contextlib
import io
import json
import re
import sys

import numpy as np
from lcdm_g434_birth_pilot import audit, deck, prepare, records

LOW=2.**-26
CASES={"low":{1:LOW,2:.75,3:.25-LOW,6:LOW},
       "zero":{1:0.,2:.75,3:.25,6:0.},
       "missing":{2:.76,3:.24}}
EXPECTED={"low":LOW,"zero":0.,"missing":1.e-50}


def check(root):
    result={}
    for case,z in EXPECTED.items():
        folder=root/case
        path=folder/"allow"
        log=(path/"run.log").read_text()
        if (path/"effective.nml").read_text()!=deck(.5):
            raise ValueError("Unexpected deck")
        if any(folder.rglob("output_*[0-9]")) or any(folder.rglob("backup_*")):
            raise ValueError("Unexpected dump")
        for marker in ("IC/namelist omega_b consistent","FFTW3 CPU direct Poisson solver enabled",
                       "FFT direct solve DONE","[RAR_FRW_CLOCK]","RAR_BIRTH_MASK"):
            if marker not in log:
                raise ValueError(marker)
        if re.search(r"failed to converge|Too many iterations|NaN detected|\b(nan|inf)\b",log,re.I):
            raise ValueError("Solver failure")
        birth=records(log,"RAR_STELLAR_BIRTH_V1",13)
        chem=records(log,"RAR_BIRTH_COMPOSITION_V1",17)
        np.testing.assert_array_equal(birth[:,:4],chem[:,:4])
        first=chem[chem[:,0]==0]
        if not len(first):
            raise ValueError("No first generation")
        np.testing.assert_allclose(first[:,4:6],z,rtol=1.e-10,atol=0.)
        for k,col in ((2,6),(3,7),(6,10)):
            np.testing.assert_allclose(first[:,col],CASES[case].get(k,0.),rtol=1.e-6,atol=0.)
        errors=re.findall(r"Phase 0 source evaluation failed:\s*(\d+)",log)
        status=int((path/"srun.status").read_text())
        item=dict(first_births=len(first),first_Z=float(first[0,4]),source_errors=errors,srun=status)
        if case=="low":
            if status or errors or int((folder/"block/srun.status").read_text()):
                raise ValueError("Low-Z control failed")
            with contextlib.redirect_stdout(io.StringIO()) as stream:
                audit(folder)
            item["control"]=json.loads(stream.getvalue())
        elif (status!=53 or errors!=["3"] or "Run completed" in log or "RAR_STELLAR_COMMIT_V1" in log
              or not re.search(r"High-mass previous cumulative failed:\s*1\s+3\b",log)
              or not re.search(r"Phase 0 feedback failed:\s*53\b",log)):
            raise ValueError("Unexpected source rejection behavior in "+case)
        result[case]=item
    if result["zero"]["source_errors"]!=result["missing"]["source_errors"]:
        raise ValueError("Different rejection codes")
    print(json.dumps(result,indent=2,allow_nan=False))


if __name__=="__main__":
    root=Path.cwd()
    if sys.argv[1]=="prepare":
        for name,fields in CASES.items():
            (root/name).mkdir()
            prepare(root/name,Path(sys.argv[2]),fields)
    elif sys.argv[1]=="check":
        check(root)
