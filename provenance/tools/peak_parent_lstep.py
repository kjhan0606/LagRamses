"""Check the fixed parent before and after the two LCDM coarse steps."""
import json
import math
from pathlib import Path
import re
import sys

from lcdm_g434_metal_pair import initial_particles

log = Path("rank_0.log").read_text()
before = "".join(Path(f"rank_{i}.log").read_text().split("Initial mesh structure")[0] for i in range(8))
ranks = initial_particles(before,256**3)
for text in ("Run completed","IC/namelist omega_b consistent:","FFTW3 CPU direct Poisson solver enabled",
             "FFT direct solve DONE","[RAR_COOLING_LEVEL]"):
    if text not in log:
        raise ValueError("Missing "+text)
if "RAR_QUMOND_PUBLICATION_V1" in log or "RAR_EMPTY_PIC_GRAFIC_V1" in log:
    raise ValueError("Incorrect branch")
parts = re.split(r"RAR_GLOBAL_INVENTORY_V1\s*(\w+)\s+",log)
phases = ["before_stellar_transport","after_stellar_transport","before_cooling","after_cooling"]
target = float(sys.argv[1]) if len(sys.argv)>1 else None
# The fixed-epoch production check must reject negative internal energy before
# cooling. The two-step mode is also used for diagnostic replays that
# deliberately reproduce invalid states and therefore remains permissive.
if target is not None:
    for rank in range(8):
        if "godunov+sync lev=" in Path(f"rank_{rank}.log").read_text():
            raise ValueError(f"Negative pre-cooling internal energy on rank {rank}")
steps = len(parts[1::2])//4
if steps<2 or (target is None and steps!=2) or parts[1::2] != phases*steps:
    raise ValueError("Unexpected source calls")
fb=.0493017/.315
rows=[]
for i,block in enumerate(parts[2::2]):
    r=list(map(float,block.split()[:33]))
    if len(r)!=33 or not all(map(math.isfinite,r)) or r[0]!=i//4 or r[2]!=18:
        raise ValueError("Invalid inventory")
    if r[21:23] != [256**3]*2 or any(r[24:]) or not math.isclose(r[23],1-fb,rel_tol=1e-7):
        raise ValueError(f"Particle inventory {r[21:]}")
    if not math.isclose(r[3],fb,rel_tol=1e-5) or r[7]<=0 or r[8]!=0 or any(r[11:21]):
        raise ValueError("Gas mass, energy or enrichment")
    if not all(math.isclose(x/r[3],y,rel_tol=1.e-5) for x,y in zip(r[9:11],(.76,.24))):
        raise ValueError("Primordial abundances")
    rows.append(r)
if not .01 < rows[3][1] < rows[7][1] or not re.search(r"Main step=\s*2 ",log):
    raise ValueError("Missing endpoint")
if target is not None:
    if not (.020<=target<.021 or target==.10003091600664463) or not math.isclose(r[1],target,rel_tol=1.e-10):
        raise ValueError("Did not land at the QUMOND epoch")
    if not all(rows[i][1]>rows[i-4][1] for i in range(7,len(rows),4)):
        raise ValueError("Invalid coarse epochs")
print(json.dumps(dict(steps=steps,gas_mass=r[3],cdm_mass=r[23],ranks=ranks,leaves=int(r[21]),
                      particles=int(r[22]),aexp=r[1],energy=r[7]),indent=2))
