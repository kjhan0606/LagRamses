"""Compare volume RMS forces at the same 80 completed steps, without using future outputs."""
import csv
import hashlib
from pathlib import Path
import re
import numpy as np


def history(label):
    root = Path(label)
    text = (root/"rank_0.log").read_text()
    split = re.search(r"RAR_QUMOND_EVOLVE_BEGIN_V1\s+80\s", text)
    assert split
    text = text[:split.start()]
    digest = hashlib.sha256(text.encode()).hexdigest()
    print(label, digest, flush=True)
    assert not re.search(r"failed to converge|did not converge|MPI_ABORT|FATAL:|ERROR:",text,re.I)
    def read(tag,n):
        rows = [s.split()[:n] for s in text.split("RAR_"+tag)[1:]]
        out = np.array(rows,dtype=float)
        assert np.isfinite(out).all()
        return out
    zoom = label.startswith("zoom")
    q = label.endswith("q")
    pubs = read("QUMOND_PUBLICATION_V1",10)
    model = re.findall(r"RAR_COMPOSITE_MODEL_V1\s+([TF])\s+0\b",text)
    assert model == ["T" if q else "F"]*len(pubs)
    assert (pubs[0,4]>0)==q and np.all(pubs[:,9]>0)
    assert np.max(abs(pubs[:,5:7]))<=1e-9 and np.max(abs(pubs[:,7]))<=1e-12
    assert np.all(pubs[:,2]==(20822628 if zoom else 256**3))
    end = read("QUMOND_EVOLVE_END_V1",5)
    gas = read("GLOBAL_INVENTORY_V1after_native_birth",34 if zoom else 33)
    last = pubs[np.r_[np.diff(pubs[:,0])!=0,True]]
    for arr in end,gas,last:
        np.testing.assert_array_equal(arr[:,0],np.arange(80))
    np.testing.assert_allclose(end[:,3],.0425,rtol=1e-12)
    np.testing.assert_allclose(end[:,2],last[:,1],rtol=0,atol=1e-11)
    assert np.all(np.diff(gas[:,1])>0) and np.all(gas[:,7]>0)
    assert np.all(gas[:,2]==(19 if zoom else 18)) and not gas[:,23 if zoom else 22:].any()
    np.testing.assert_allclose(gas[:,3],gas[0,3],rtol=1e-8)
    return np.column_stack([gas[:,1],end[:,2],last[:,9],gas[:,7],gas[:,3]])


labels = ("zoom","uniform","long")
with open("history.csv","x") as f:
    writer = csv.writer(f,lineterminator="\n")
    writer.writerow("case step aexp redshift force_q force_n force_ratio energy_q energy_n energy_ratio".split())
    clock = None
    for label in labels:
        q,n = [history(label+k) for k in "qn"]
        if clock is None:
            clock = q[:,:2]
        for arr in q,n:
            np.testing.assert_allclose(arr[:,:2],clock,rtol=0,atol=1e-11)
        np.testing.assert_allclose(q[:,4],n[:,4],rtol=1e-8)
        for step, (a,b) in enumerate(zip(q,n,strict=True),1):
            writer.writerow([label,step,a[0],1/a[0]-1,a[2],b[2],a[2]/b[2],a[3],b[3],a[3]/b[3]])
