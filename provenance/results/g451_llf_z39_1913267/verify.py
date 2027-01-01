"""Check the LLF audit against the complete set of writer logs and saved epoch."""
from pathlib import Path
import hashlib
import json
import math

assert __debug__
def read(name):
    return json.loads(Path(name+".json").read_text())

s,r,p = map(read,("summary","audit","policy"))
assert Path("COMPLETE").read_text().strip()=="G451_Z39_VERIFIED l"
assert s["model"]=="l" and s["step"]==1020 and math.isclose(s["aexp"],.025,abs_tol=1.e-15)
assert s["active_stars"]==s["sinks"]==s["cumulative_births"]==0
assert s["particles"]==51043042 and r["last_a"]==s["aexp"]
assert p["route"]=="llf32" and p["hydro_transport"]=="llf_sonic_minmod"
assert p["start_step"]==r["first_label"]==772
assert r["last_label"]==s["step"]-1 and r["updates"]==s["step"]-p["start_step"]
assert p["expected_new_dumps"]==1 and p["expected_backups"]==0
assert r["failure_markers_in_visible_prefixes"]==r["nonfinite_cooling_cells"]==0
assert r["cooling_level_records"]==1420 and r["past_hllc_latest_onset"]
assert r["namelist_sha256"]==hashlib.sha256(Path("effective.nml").read_bytes()).hexdigest()
digests=lambda f:{name:h for h,name in (line.split() for line in Path(f).read_text().splitlines())}
assert digests("inputs.sha256")["ramses_final3d"]==r["binary_sha256"]
logs=digests("logs.sha256")
assert len(logs)==32 and logs=={k:v["sha256"] for k,v in r["prefixes"].items()}
assert all(r[k]<1.e-12 for k in ("maximum_relative_gas_mass_change","maximum_relative_tagged_mass_change"))
print(len(logs),"full rank logs",r["updates"],"updates",r["cooling_level_records"],"cooling records")
