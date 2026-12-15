"""Cold pre-enriched CPU test of the adaptive birth gate, independent of Group 434 data."""
import json
from pathlib import Path
import re
import shutil
import sys

import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"tests"))
from check_grafic_zoom_reader import HEADER, record
from check_qumond_cosmo_step import records
from check_qumond_cosmo_stellar import exchanges
from prepare_qumond_cosmo_stellar import ABUNDANCE, ARCHIVE, TABLES, digest, namelist, without_external

CUTS = {"allow":.5, "block":.75}


def deck(cut):
    s = without_external(namelist(False))
    changes = {
        " cooling_varmax=256.":" cooling_varmax=4.",
        " nstepmax=4":" nstepmax=2",
        " gpu_fft=.false.":" gpu_fft=.false.\n gpu_particle=.false.\n gpu_poisson=.false.\n gpu_hydro=.false.",
        " omega_m=0.0493017":" omega_m=0.315",
        " omega_l=0.9506983":" omega_l=0.685",
        " initfile(3)='../ic5'\n":"",
        " nparttot=8192":" nparttot=65536",
        " courant_factor=0.4":" courant_factor=0.1",
        " ivar_refine=0\n ic_refmap_fixed=.true.\n m_refine=5*-1.":
        f""" ivar_refine=18
 var_cut_refine=0.5
 ic_refmap_fixed=.false.
 m_refine=5*4.
 mass_cut_refine={2*(1-.0493017/.315)/8**4:.17e}
 rar_adaptive_birth=.true.
 rar_birth_level=4
 rar_birth_cut={cut}""",
        " gravity_type=0":" gravity_type=0\n maxiter_fine=100\n epsilon=1.0d-4"}
    for a,b in changes.items():
        if s.count(a)!=1:
            raise ValueError("Template mismatch "+a)
        s=s.replace(a,b)
    return s


def prepare(root,donor,abundance=ABUNDANCE):
    hashes={name:h for h,name in (line.split() for line in (ARCHIVE/"inputs.sha256").read_text().splitlines())}
    (root/"ssp").mkdir()
    for name in TABLES:
        target=root/"ssp"/name
        shutil.copyfile(donor/name,target)
        if digest(target)!=hashes[name]:
            raise ValueError("Changed stellar table")
    for lev in (3,4):
        n=2**lev
        folder=root/f"ic{lev}"
        folder.mkdir()
        header=HEADER.pack(n,n,n,16./n,0.,0.,0.,.02,.315,.685,67.36,.0493017)
        z,y,x=(np.indices((n,n,n))+.5)/n
        mask=np.maximum.reduce([abs(x-.5),abs(y-.5),abs(z-.5)])<.25
        zero=np.zeros_like(x)
        fields=dict(deltab=.08*np.cos(2*np.pi*x)*np.sinc(1/n),tempb=zero,refmap=mask,pvar_00013=.625*mask)
        for axis in "xyz":
            for field in ("velb","velc","posc"):
                fields[field+axis]=zero
        for k,value in abundance.items():
            fields[f"pvar_{k:05d}"]=zero+value
        for name,data in fields.items():
            with (folder/("ic_"+name)).open("xb") as f:
                f.write(record(header))
                for plane in np.asarray(data,dtype="<f4"):
                    f.write(record(plane.tobytes()))
    for name,cut in CUTS.items():
        (root/name).mkdir()
        path=root/name/"effective.nml"
        path.write_text(deck(cut))
        if path.read_text()!=deck(cut):
            raise ValueError("Changed runtime configuration")
        print(path.resolve())


def audit(root):
    report={}
    for name,cut in CUTS.items():
        path=root/name
        log=(path/"run.log").read_text()
        if (path/"effective.nml").read_text()!=deck(cut) or any(path.glob("output_*")) or any(path.glob("backup_*")):
            raise ValueError("Modified deck or unexpected output")
        if re.search(r"ERROR:|FATAL:|failed to converge|Too many iterations|\*\*\* DIAG|NaN detected|NaN/Inf|\b(?:nan|inf)\b",log,re.I):
            raise ValueError("Invalid solver log in "+name)
        for token in ("Run completed","IC/namelist omega_b consistent","FFTW3 CPU direct Poisson solver enabled",
                      "FFT direct solve DONE","[RAR_AMR_MAP] source=density","[RAR_FRW_CLOCK]"):
            if token not in log:
                raise ValueError("Missing "+token)
        mask=re.findall(r"RAR_BIRTH_MASK slot=18 min_level=\s*(\d+)\s+cut=\s*(\S+)",log)
        if len(mask)!=1 or int(mask[0][0])!=4 or float(mask[0][1])!=cut:
            raise ValueError("Wrong birth configuration")
        births=records(log,"RAR_STELLAR_BIRTH_V1",13)
        chemistry=records(log,"RAR_BIRTH_COMPOSITION_V1",17)
        commits=records(log,"RAR_STELLAR_COMMIT_V1",28,True)
        elements=records(log,"RAR_STELLAR_ELEMENT_V1",9,True)
        np.testing.assert_array_equal(births[:,:4],chemistry[:,:4])
        if name=="block" and len(births)+len(commits)+len(elements):
            raise ValueError("Stellar activity in blocked control")
        if name=="allow" and (not len(births) or np.any(births[:,1]<4) or np.any(births[:,6]<=0)):
            raise ValueError("Missing or invalid births")
        if len(births):
            np.testing.assert_allclose(chemistry[:,4],chemistry[:,5],rtol=1e-10,atol=0.)
            np.testing.assert_allclose(chemistry[:,6:].sum(axis=1),1.,rtol=1e-6)
        report[name]=dict(cut=cut,birth_events=len(births),stellar_mass_formed_code=float(births[:,6].sum()),
                          returns=exchanges(commits,elements) if name=="allow" else None)
    states={}
    for name in CUTS:
        log=(root/name/"run.log").read_text()
        joined=re.sub(r"RAR_GLOBAL_INVENTORY_V1\s*", "RAR_GLOBAL_INVENTORY_V1",log)
        inv=records(joined,"RAR_GLOBAL_INVENTORY_V1after_cooling",33)
        np.testing.assert_array_equal(inv[:,0],[0,1])
        if np.any(inv[:,2]!=18) or np.any(inv[:,21:23]!=960) or np.any(inv[:,26:]):
            raise ValueError("Invalid inventory or particle counts")
        item=report[name]
        returned=(item["returns"] or {}).get("stellar_debit_code",0.)
        np.testing.assert_allclose(inv[-1,25],item["stellar_mass_formed_code"]-returned,rtol=1.e-10,atol=0.)
        if inv[-1,24]!=item["birth_events"]:
            raise ValueError("Stellar particle count mismatch")
        states[name]=inv
        item.update(final_gas_code=inv[-1,3],final_stars_code=inv[-1,25])
    a,b=states["allow"],states["block"]
    np.testing.assert_allclose(a[:,1],b[:,1],rtol=1.e-12)
    np.testing.assert_allclose(a[:,23],b[:,23],rtol=1.e-12)
    delta=(a[:,3]+a[:,25])-(b[:,3]+b[:,25])
    np.testing.assert_allclose(delta,0.,rtol=0.,atol=1.e-12)
    report["paired_baryon_difference_code"]=delta.tolist()
    print(json.dumps(report,allow_nan=False,indent=2))


if __name__=="__main__":
    if sys.argv[1]=="prepare":
        prepare(Path.cwd(),Path(sys.argv[2]))
    elif sys.argv[1]=="audit":
        audit(Path.cwd())
