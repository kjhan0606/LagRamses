"""Four-step feedback follow-up of the same cold box, explicitly zero initial metals."""
import json
from pathlib import Path
import re
import sys

import numpy as np

from lcdm_g434_birth_domain import CASES, prepare, records
from lcdm_g434_birth_pilot import deck, exchanges, CUTS
from rar_popiii import TRACKED, load, cumulative


def extended(cut,diffuse):
    s=deck(cut).replace(" nstepmax=2"," nstepmax=4")
    if diffuse:
        if s.count(" n_star=0.01\n")!=1:
            raise ValueError("Star formation threshold changed")
        s=s.replace(" n_star=0.01\n"," n_star=0.001\n")
    return s


def analyze(root,src,diffuse):
    states={}
    for mode,cut in CUTS.items():
        folder=root/mode
        log=(folder/"run.log").read_text()
        if int((folder/"srun.status").read_text()) or (folder/"effective.nml").read_text()!=extended(cut,diffuse):
            raise ValueError("Failed or altered run "+mode)
        if "Run completed" not in log or any(folder.glob("output_*")) or any(folder.glob("backup_*")):
            raise ValueError("Incomplete or unexpected output")
        for tag in ("IC/namelist omega_b consistent","FFT direct solve DONE","[RAR_FRW_CLOCK]","RAR_BIRTH_MASK"):
            if tag not in log:
                raise ValueError(tag)
        if re.search(r"failed to converge|Too many iterations|ERROR:|FATAL:|NaN detected|\b(?:nan|inf)\b",log,re.I):
            raise ValueError("Invalid solver log")
        states[mode]=records(re.sub(r"RAR_GLOBAL_INVENTORY_V1\s*","RAR_GLOBAL_INVENTORY_V1",log),
                             "RAR_GLOBAL_INVENTORY_V1after_cooling",33)
        inv=states[mode]
        np.testing.assert_array_equal(inv[:,0],np.arange(4))
        if np.any(inv[:,2]!=18) or np.any(inv[:,21:23]!=960) or np.any(inv[:,26:]):
            raise ValueError("Unexpected mesh, CDM or list state")
        if mode=="block" and (np.any(inv[:,24:26]) or "RAR_STELLAR_BIRTH_V1" in log or "RAR_STELLAR_COMMIT_V1" in log):
            raise ValueError("Stars in blocked control")
    a,b=states["allow"],states["block"]
    np.testing.assert_allclose(a[:,23],b[:,23],rtol=1.e-12)
    delta=a[:,3]+a[:,25]-b[:,3]
    np.testing.assert_allclose(delta,0.,atol=1.e-12)
    log=(root/"allow/run.log").read_text()
    sha,m,data=load(src)
    y=data["S4",1.2,0.]
    pieces=re.split(r"Main step=\s*\d+ mcons=",log)
    if len(pieces)!=5:
        raise ValueError("Missing coarse step")
    result=[]
    last={}
    errs=[]
    for step,text in enumerate(pieces[:-1]):
        births=records(text,"RAR_STELLAR_BIRTH_V1",13)
        chem=records(text,"RAR_BIRTH_COMPOSITION_V1",17)
        np.testing.assert_array_equal(births[:,:4],chem[:,:4])
        np.testing.assert_allclose(chem[:,4],chem[:,5],rtol=1.e-10,atol=0.)
        np.testing.assert_allclose(chem[:,6:].sum(axis=1),1.,atol=1.e-6)
        np.testing.assert_array_equal(chem[:,0],step)
        stars=records(text,"RAR_POPIII_V1",12)
        c=records(text,"RAR_STELLAR_COMMIT_V1",28,True)
        if len(c):
            exchanges(c,records(text,"RAR_STELLAR_ELEMENT_V1",9,True))
        if len(stars)!=sum(item["zero_births"] for item in result):
            raise ValueError("Incorrect primordial cohort")
        if len(c)-len(stars)!=sum(item["supported_enriched"] for item in result):
            raise ValueError("Incorrect enriched cohort")
        if len(c)!=(a[step-1,24] if step else 0):
            raise ValueError("Expected one commit per existing star")
        np.testing.assert_allclose(a[step,25],(a[step-1,25] if step else 0)+births[:,6].sum()-c[:,7].sum(),rtol=1e-11,atol=0.)
        commits={tuple(row[1:6]):row[1:] for row in c}
        for row in stars:
            key=tuple(row[:5])
            r=commits.pop(key)
            slot=int(row[2])
            np.testing.assert_allclose(row[5],last.get(slot,0.),rtol=1e-10,atol=0.)
            last[slot]=row[6]
            ref=cumulative(m,y,row[6]*1000,1.2,start=row[5]*1000)
            total=cumulative(m,y,row[6]*1000,1.2)
            measured=np.array([row[8],row[9],r[10]*r[7],r[15]*r[7],*list(r[16:27]*r[7])])/row[7]
            expected=np.array([ref[k] for k in ("listed_gas","kinetic_erg","listed_gas","listed_Z",*TRACKED)])
            np.testing.assert_allclose(measured,expected,rtol=1.e-8,atol=0.)
            if np.any(expected>0):
                errs.append(float(np.max(np.abs(measured[expected>0]/expected[expected>0]-1))))
            np.testing.assert_allclose((row[10]+row[11])/row[7],1-total["listed_gas"],rtol=1e-10)
        z=chem[:,4]
        result.append(dict(step=step,births=len(z),zero_births=int(sum(z==0)),below_grid=int(sum((z>0)&(z<1.e-11))),
                           supported_enriched=int(sum((z>=1.e-11)&(z<=.03))),max_Z=float(max(z,default=0.)),
                           primordial_commits=len(stars),other_commits=len(commits),dm_mass=a[step,23],
                           paired_baryon_difference=delta[step],allow_a=a[step,1],block_a=b[step,1]))
    if not errs or not any(r["primordial_commits"] for r in result[2:]):
        raise ValueError("No repeated primordial feedback")
    print(json.dumps(dict(table_sha256=sha,steps=result,max_relative_error=max(errs)),indent=2,allow_nan=False))


if __name__=="__main__":
    diffuse=sys.argv[3:]==["--diffuse"]
    if sys.argv[3:] and not diffuse:
        raise ValueError("Unexpected arguments")
    if sys.argv[1]=="prepare":
        prepare(Path.cwd(),Path(sys.argv[2]),CASES["zero"])
        for mode,cut in CUTS.items():
            path=Path(mode)/"effective.nml"
            path.write_text(extended(cut,diffuse))
            if path.read_text()!=extended(cut,diffuse):
                raise ValueError("Deck mismatch")
    elif sys.argv[1]=="check":
        analyze(Path.cwd(),Path(sys.argv[2]),diffuse)
