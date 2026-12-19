"""Capacity, gas and timing checks for a registered QUMOND or LCDM first step."""
from pathlib import Path
import json
import re
import sys

import numpy as np
from lcdm_peak_l13_gate import buffered_grids

TARGET = .01000222816632185


def read(name):
    return json.loads(Path(name+".json").read_text())


def preflight(model):
    meta, reg, marked = read("site"), read("registration"), read("masks")
    assert meta["site"]=="q_PP" and meta["original_xyz"]==[244,168,81]
    assert reg["finest_ic"]==14 and len(reg["levels"])==7
    for k in range(8,15):
        assert reg["levels"][str(k)]["marked_cells"]==meta["levels"][str(k)]["marked"]==marked[str(k)]["marked"]
    raw = (8**8-1)//7 + sum(marked[str(k)]["marked"] for k in range(8,14))
    assert raw==reg["physical_oct_estimate"] and raw<20_000_000
    limit=read("clearance")["apertures"]
    inner, = limit
    assert inner["particles"]==33*64**3 and inner["radius_parent"]==2
    assert not any(inner[x] for x in ("centre_misses","cic_misses","possible_incoming"))
    assert inner["min_spare_layers"]>=1
    result=dict(model=model,raw_octs=raw,shifted_box=meta["shifted_box"],inner=inner["particles"])
    if model=="l":
        grids=buffered_grids()
        octs=(8**8-1)//7+sum(n for i,n in grids.items() if i>8)
        counts={i:8*g-grids.get(i+1,0) for i,g in grids.items()}
        assert 0<octs<20_000_000 and min(counts.values())>0
        assert sum(counts.values())==1+7*octs<128_000_000
        assert sum(n*8**(14-i) for i,n in counts.items())==8**14
        assert counts[14]>=marked["14"]["marked"]
        result.update(buffered_grids=grids,buffered_octs=octs,cdm=sum(counts.values()))
    return result


def check(model, deep=False):
    q = model=="q"
    log = Path("rank_0.log" if q else "run.log").read_text()
    report, tagged = read("summary"), read("tag_mass")
    assert log.count("IC/namelist omega_b consistent:")>=7
    assert "FFTW3 CPU direct Poisson solver enabled" in log and "Run completed" in log
    slot=19 if q else 18
    birth_level = 22 if deep else 14
    assert re.search(rf"RAR_BIRTH_MASK slot={slot} min_level=\s*{birth_level}\s+cut=\s*0\.500",log)
    np.testing.assert_allclose(report["final_a"],TARGET,rtol=1.e-12,atol=0.)
    assert np.isfinite(report["gas_mass"]) and report["gas_mass"]>0
    if q:
        widths=re.findall(r"RAR_QUMOND_CLOUD_V1 CUBE_TOPHAT COMOVING_CODE\s+(\S+)\s+(\S+)",log)
        width = 2.**(1-birth_level)
        np.testing.assert_array_equal(np.asarray(widths,float), [[width,width]])
        assert "RAR_QUMOND_FFT_PRECOND_V1" in log
        ref = tagged["q_fraction_of_cosmic_gas"]
        measured=report["mask_mass"]
    else:
        assert "FFT direct solve DONE" in log and "RAR_QUMOND_PUBLICATION" not in log
        assert report["total_cdm"]==read("capacity")["cdm"]
        assert read("base_summary")["same_as_gathered"] and read("tree_summary")["passed"]
        calls=re.findall(r"\[RAR_COOLING_LEVEL\] level=\s*(\d+) step=\s*(\d+).*?nonfinite_cells=\s*(\d+)",log)
        assert set(range(8,15)) <= {int(level) for level,step,bad in calls if int(step)==0}
        assert not any(int(bad) for _,_,bad in calls)
        ref = tagged["lcdm_fraction_of_total"]
        measured=report["tag_mass"]
    np.testing.assert_allclose(measured,ref,rtol=1.e-5,atol=0.)
    if deep:
        old = read("baseline")
        assert report["initial_grids"]==old["initial_grids"]
        for key in ("gas_mass","mask_mass","level_tag_mass","rms_force","energy") if q else ("gas_mass","tag_mass","cdm_mass"):
            np.testing.assert_allclose(report[key],old[key],rtol=1.e-7,atol=0)
    return dict(model=model,aexp=report["final_a"],gas_fraction=report["gas_mass"],
                tagged_gas=measured,expected=ref,tag_error=measured/ref-1,
                site=read("site")["site"],target=TARGET)


if __name__=="__main__":
    mode, model=sys.argv[1:]
    assert model in ("q","l")
    print(json.dumps({"preflight":preflight,"check":check,"deep":lambda m:check(m,True)}[mode](model),indent=2,allow_nan=False))
