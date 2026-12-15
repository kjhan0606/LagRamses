"""Check actual zero-metal stellar transfers against independent IMF quadrature."""
import contextlib
import gzip
import io
import json
from pathlib import Path
import re
import sys

import numpy as np

from lcdm_g434_birth_domain import CASES, prepare, records, audit
from rar_popiii import TRACKED, cumulative, load

ARCHIVE=Path(__file__).resolve().parents[1]/"results/g434_birth_domain_1752049"


def trial(folder):
    for mode in ("allow","block"):
        if int((folder/mode/"srun.status").read_text()):
            raise ValueError(f"Failed solver in {folder}/{mode}")
    with contextlib.redirect_stdout(io.StringIO()) as stream:
        audit(folder)
    return json.loads(stream.getvalue())


def check(root,src):
    result={name:trial(root/name) for name in ("low","zero")}
    for name in ("low/allow","low/block","zero/block","missing/allow"):
        if "RAR_POPIII_V1" in (root/name/"run.log").read_text():
            raise ValueError("Primordial dispatch leaked into "+name)
    prior=json.loads((ARCHIVE/"report.json").read_text())
    if result["low"]!=prior["low"]["control"]:
        raise ValueError("Enriched result changed")
    for name in ("low/allow","low/block"):
        old=gzip.decompress((ARCHIVE/name/"run.log.gz").read_bytes()).decode()
        new=(root/name/"run.log").read_text()
        for tag,size in (("STELLAR_BIRTH",13),("BIRTH_COMPOSITION",17),("STELLAR_COMMIT",28),("STELLAR_ELEMENT",9)):
            key="RAR_"+tag+"_V1"
            np.testing.assert_array_equal(records(old,key,size),records(new,key,size))
    missing=root/"missing/allow"
    rejected=(missing/"run.log").read_text()
    if (int((missing/"srun.status").read_text())!=53 or "RAR_STELLAR_COMMIT_V1" in rejected or
        not re.search(r"High-mass previous cumulative failed:\s*1\s+3\b",rejected)):
        raise ValueError("Missing Z must still fail")
    bad=records(rejected,"RAR_BIRTH_COMPOSITION_V1",17)
    if not len(bad):
        raise ValueError("No missing-Z births")
    np.testing.assert_allclose(bad[:,4:6],1.e-50,rtol=1.e-10,atol=0.)
    log=(root/"zero/allow/run.log").read_text()
    first=records(log,"RAR_BIRTH_COMPOSITION_V1",17)
    first=first[first[:,0]==0]
    np.testing.assert_array_equal(first[:,4:6],0.)
    commit=records(log,"RAR_STELLAR_COMMIT_V1",28)
    stars=records(log,"RAR_POPIII_V1",12)
    if not len(first) or len(stars)!=len(first) or len(stars)!=len(commit):
        raise ValueError("Expected one return per first-generation particle")
    np.testing.assert_array_equal(stars[:,:5],commit[:,:5])
    np.testing.assert_array_equal(stars[:,5],0.)
    np.testing.assert_allclose(stars[:,7]/commit[:,7],records(log,"RAR_STELLAR_BIRTH_V1",13)[:len(first),6],rtol=1e-12)
    sha,m,data=load(src)
    y=data["S4",1.2,0.]
    delta=[]
    for row,c in zip(stars,commit):
        age=row[6]*1000
        if not 0<age<20:
            raise ValueError("Invalid first age")
        ref=cumulative(m,y,age,1.2)
        birth=row[7]
        mass,energy=c[10],c[14]
        kinetic=np.dot(c[11:14],c[11:14])/(2*mass)
        measured=np.array([row[8],row[9],row[10],row[11],mass*c[7],(energy-kinetic)*c[9],c[15]*c[7],*list(c[16:27]*c[7])])/birth
        expected=np.array([ref[k] for k in ("listed_gas","kinetic_erg","outside_interval","inferred_unreturned",
                                            "listed_gas","kinetic_erg","listed_Z",*TRACKED)])
        np.testing.assert_allclose(measured,expected,rtol=1.e-8,atol=0.)
        delta.append(np.max(np.abs(measured/expected-1)))
    result.update(table_sha256=sha,age_Myr=float(stars[0,6]*1000),primordial_returns=len(stars),
                  maximum_relative_error=float(max(delta)),missing_Z_status=53,low_Z_ledger_identical=True)
    print(json.dumps(result,indent=2,allow_nan=False))


if __name__=="__main__":
    if sys.argv[1]=="prepare":
        for name,fields in CASES.items():
            folder=Path.cwd()/name
            folder.mkdir()
            prepare(folder,Path(sys.argv[2]),fields)
    elif sys.argv[1]=="check":
        check(Path.cwd(),Path(sys.argv[2]))
