"""One-step checks for the wide GRAFIC hierarchy."""
import json
import re
from pathlib import Path
import sys
import numpy as np

def read(name):
    return json.loads(Path(name+".json").read_text())

mode,b = sys.argv[1:]
q = b=="q"
assert b in ("q","l")
profile = read("fields")
reg = read("registration")
coverage = read("coverage")
cap = read("forecast")["wide"]
assert coverage["original_xyz"]==[15,226,88] and reg["finest_ic"]==11
assert reg["physical_oct_estimate"]==coverage["physical_oct_estimate"]==3263887
assert coverage["clearance"]["min_spare_layers"]>=1
assert not any(coverage["clearance"][k] for k in ("centre_misses","cic_misses","possible_incoming"))
assert coverage["unmarked_children"]==0 and profile["11"]["tagged"]==3662336
expected = profile["11"][b]["refinement_total_mass_in_gas"]
if mode=="pre":
    masks = {}
    for i in range(8,12):
        name = str(i)
        n = reg["levels"][name]["marked_cells"]
        assert n==profile[name]["refined"]==coverage["levels"][name]["marked"]
        masks[name] = dict(marked=n,mass=profile[name][b]["refinement_total_mass_in_gas"])
        assert Path(f"ic{i}/ic_refmap").is_file()
    assert cap["octs"]<20_000_000 and cap["cdm"]==1+7*cap["octs"]<128_000_000
    if not q:
        from lcdm_peak_l13_gate import buffered_grids
        assert buffered_grids()=={int(k):v for k,v in cap["grids"].items()}
    print(json.dumps(masks,indent=2))
    sys.exit(0)

assert mode=="post"
r = read("summary")
log = Path("rank_0.log" if q else "run.log").read_text()
assert "Run completed" in log and log.count("IC/namelist omega_b consistent:")>=4
assert "FFTW3 CPU direct Poisson solver enabled" in log
assert re.search(rf"RAR_BIRTH_MASK slot={19 if q else 18} min_level=\s*11\s+cut=\s*0\.500",log)
mass = r["mask_mass" if q else "tag_mass"]
np.testing.assert_allclose(mass,expected,atol=0,rtol=1e-5)
np.testing.assert_allclose(r["final_a"],.01000222816632185,atol=0,rtol=1e-12)
if q:
    assert "RAR_QUMOND_FFT_PRECOND_V1" in log
    widths = re.findall(r"RAR_QUMOND_CLOUD_V1 CUBE_TOPHAT COMOVING_CODE\s+(\S+)\s+(\S+)",log)
    np.testing.assert_array_equal(np.asarray(widths,float),[[2.**-10]*2])
    assert r["leaves"]==1+7*sum(r["initial_grids"].values())
else:
    assert "FFT direct solve DONE" in log and "RAR_QUMOND_PUBLICATION" not in log
    assert read("base_summary")["same_as_gathered"] and read("tree_summary")["passed"]
    assert cap["cdm"]==r["total_cdm"] and r["particles_by_initial_level"]==cap["cdm_by_level"]
    calls = re.findall(r"\[RAR_COOLING_LEVEL\] level=\s*(\d+) step=\s*(\d+).*?nonfinite_cells=\s*(\d+)",log)
    assert set(range(8,12))<={int(i) for i,j,n in calls if int(j)==0}
    assert all(int(n)==0 for _,_,n in calls)
samples = re.findall(r"NaN_CHK\s+\S+\s+uold=\s*(\d+)\s+f=\s*(\d+)\s+d0=\s*(\d+)",log)
assert samples and not any(int(a) for row in samples for a in row)
energy = [float(v) for v in re.findall(r"eint_min=\s*(\S+)",log)]
assert energy and np.isfinite(energy).all() and min(energy)>0
print(json.dumps(dict(model=b,epoch=r["final_a"],mass=r["gas_mass"],mask_mass=mass,
                      expected_mask=expected,relative_error=mass/expected-1,
                      finite_checks=len(samples),min_logged_internal_energy=min(energy)),
                 indent=2,allow_nan=False))
