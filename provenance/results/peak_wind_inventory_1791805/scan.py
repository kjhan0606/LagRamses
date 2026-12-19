"""Measure the common enriched wind table before the first terminal event."""
import csv
import json
from pathlib import Path
import re
import runpy
import sys

original_winds=runpy.run_path("precision.py")["original_winds"]
ssp=Path(sys.argv[1])
meta=(ssp/"history.nml").read_text()
assert "version=5" in meta and "input_imf_id=1" in meta
def series(name):
    rows=re.findall(r"^\s*"+name+r"\((\d+)\)=(\S+)",meta,flags=re.M)
    assert [int(k) for k,v in rows]==list(range(1,980))
    return [float(v) for k,v in rows]

zgrid=sorted(set(series("metallicity")))
assert len(zgrid)==11
times=[15000,100000,1000000]
first_death=min(series("terminal_age_yr"))
assert max(times)<first_death
ref=json.loads(Path("previous.json").read_text())
assert original_winds(ssp/"phase0_yields.dat",zgrid[0],ref["continuous"]["enriched"])==ref["winds"]
events=[dict(id=0,step=t,ages_gyr=(0,t*1e-9),initial_msun=1.) for t in times]
rows=[]
for z in zgrid:
    for r in original_winds(ssp/"phase0_yields.dat",z,events):
        eject=r["mass_msun"]
        tracked=r["tracked_heavy_msun"]
        other=r["unassigned_msun"]
        total=tracked+other
        assert 0<=tracked<=eject and -1.e-12*eject<=other<=eject
        rows.append(dict(z=z,age_yr=r["step"],wind_per_initial=eject,
                         tracked_per_initial=tracked,unassigned_per_initial=other,
                         effective_z=total/eject if eject else None,
                         tracked_z=tracked/eject if eject else None,
                         unassigned_fraction=other/total if total else None,
                         dominant_node_msun=r["largest_node_msun"] if other else None))
with open("grid.csv","w",newline="") as stream:
    writer=csv.DictWriter(stream,fieldnames=rows[0].keys(),lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
print(json.dumps(dict(first_terminal_yr=first_death,grid=zgrid,ages=times,
                      reproduced_events=len(ref["winds"]),
                      majority_unassigned=[dict(age_yr=t,knots=[r["z"] for r in rows if r["age_yr"]==t
                                               and (r["unassigned_fraction"] or 0)>.5]) for t in times]),
                 indent=2,allow_nan=False))
