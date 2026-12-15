"""Characterize the rejected 1753530 log. No production approval is emitted."""
from pathlib import Path
import json
import math
import re
from lcdm_g434_stellar_history import census, parse_record

log=Path("run.log").read_text()
assert log.count("Run completed")==1
neg=[line for line in log.splitlines() if "*** DIAG" in line]
assert len(neg)==4
Path("negatives.txt").write_text("\n".join(neg)+"\n")
before,sep,after=log.partition(neg[0])
assert sep and re.search(r"after_stellar_transport\s+11\s",before)
assert re.search(r"before_cooling\s+11\s",after)
rows=[re.search(r"rank=\s*(\d+) godunov\+sync lev=\s*8 eint_min=\s*(\S+) neg=\s*(\d+)",s)
      for s in neg]
assert all(rows) and len({r[1] for r in rows})==4
n=sum(int(r[3]) for r in rows)
assert n==6
blocks=census(log,12)
calls=[parse_record(s,("level",),("end","dt","seconds","endpoint_seconds"))
       for s in log.splitlines() if s.lstrip().startswith("[RAR_FRW_CLOCK]")]
base=[c for c in calls if c["level"]==8]
assert len(base)==12
drift={k:max(abs(b[-1][i]/blocks[0][-1][i]-1) for b in blocks)
       for k,i in (("gas",3),("H",9),("He",10),("DM",23),("mask",20))}
line,=[s for s in log.splitlines() if "RAR_COOLING_LEVEL] level=8 step=11 " in s]
leaves=int(re.search(r"leaf_updates=(\d+)",line)[1])
assert "nonfinite_cells=0 " in line
result=dict(accepted=False,negative_cells=n,min_energy_density=min(float(r[2]) for r in rows),
            level8_cooling_updates=leaves,relative_drift=drift,
            final_a=blocks[-1][-1][1],last_base_cooling=line,
            level13_calls=sum(c["level"]==13 for c in calls),
            proper_Myr=math.fsum(c["seconds"] for c in base)/(365.25*86400e6))
Path("adaptive.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
