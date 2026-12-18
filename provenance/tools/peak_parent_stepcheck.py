"""Compare the original trajectories through their last common positive step."""
import json
from pathlib import Path
import sys
import re
import numpy as np
from check_qumond_cosmo_step import records
from peak_parent_gravity import history

count=int(sys.argv[2]) if len(sys.argv)>2 else 310
if not 1 <= count <= 310 or sys.argv[1] not in ("old","both"):
    raise ValueError("Expected old or both and 1..310 full steps")
out={"common_full_steps":count}
columns=[]
labels=[]
for tag in (["old","half"] if sys.argv[1]=="both" else ["old"]):
    factor=1 if tag=="old" else 2
    for model in ("q","n"):
        key=tag+model
        text=Path(key+".log").read_text()
        clocks,a,f,start=history(key,count*factor,.085/factor)
        # Ignore any incomplete Fortran record after the last common time.
        marker=re.search(r"RAR_QUMOND_EVOLVE_BEGIN_V1\s+"+str(count*factor)+r"\s",text)
        text=text[:marker.start()]
        end=records(text,'RAR_GLOBAL_INVENTORY_V1after_native_birth',33)
        np.testing.assert_array_equal(end[:,0],clocks[:,0])
        e=end[:,7]
        use=slice(factor-1,None,factor)
        if not columns:
            t=clocks[:,2]
            epoch=a
            columns.append(a)
            labels.append("a")
        np.testing.assert_allclose(clocks[use,2],t,atol=5e-11,rtol=0)
        np.testing.assert_allclose(a[use],epoch,atol=5e-13,rtol=0)
        columns.extend((f[use],e[use]))
        labels.extend((key+"_rms_force",key+"_gas_energy"))
        out[key]=dict(initial_force=start,final_force=f[use][-1],last_energy=e[use][-1])
    ratio=columns[-4]/columns[-2]
    out[tag]=dict(final_force_ratio=ratio[-1],min_ratio=ratio.min(),max_ratio=ratio.max(),
                  final_gas_energy_ratio=columns[-3][-1]/columns[-1][-1])
if sys.argv[1]=="both":
    for field in ("final_force_ratio","final_gas_energy_ratio"):
        out[field+"_relative_change"]=out["half"][field]/out["old"][field]-1
    for i,label in enumerate(labels[1:5],1):
        delta=columns[i+4]/columns[i]-1.
        out[label]=dict(max_abs_relative_change=np.max(abs(delta)),last_relative_change=delta[-1])
out.update(last_common_a=epoch[-1],redshift=1/epoch[-1]-1)
np.savetxt("matched.tsv",np.column_stack(columns),header="\t".join(labels),delimiter="\t")
print(json.dumps(out,indent=2,allow_nan=False))
