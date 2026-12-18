"""Match thermal and cooling records even when one integration aborts."""
from pathlib import Path
import json
import re
import subprocess
import sys
import numpy as np
from check_qumond_cosmo_step import records

def markers(text, name):
    return list(re.finditer(r"RAR_QUMOND_EVOLVE_"+name+r"_V1\s+(\d+)\s",text))

logs={}
counts={}
for key in ("oldq","oldn","halfq","halfn"):
    text=Path(key+".log").read_text()
    begins=markers(text,"BEGIN")
    ends=markers(text,"END")
    for events in (begins,ends):
        assert [int(e[1]) for e in events]==list(range(len(events)))
    assert len(ends)<=len(begins)<=len(ends)+1
    main=list(re.finditer(r"Main step=\s*(\d+).*?ekin=\s*(\S+) eint=\s*(\S+)\s",text))
    assert [int(x[1]) for x in main]==list(range(1,len(main)+1))
    counts[key]=min(len(begins)-1,len(ends),len(main))
    logs[key]=text,begins,main

count=min(310,*(v//(2 if k.startswith("half") else 1) for k,v in counts.items()))
assert count>=200
subprocess.run([sys.executable,"-sB",str(Path(__file__).with_name("peak_parent_stepcheck.py")),
                "both",str(count)],stdout=Path("summary.json").open("w"),check=True)
a=np.loadtxt("matched.tsv")[:,0]
columns={"a":a}
report=dict(common_steps=count,redshift=1/a[-1]-1,available_steps=counts)
for key,(text,begins,main) in logs.items():
    stride=2 if key.startswith("half") else 1
    n=count*stride
    prefix=text[:begins[n].start()]
    def inventory(tag,width):
        data=records(prefix,"RAR_GLOBAL_INVENTORY_"+tag,width)
        assert np.isfinite(data).all()
        return data
    prior=inventory("V1before_native_return",33)
    final=inventory("V1after_native_birth",33)
    before=inventory("V2before_cooling",35)
    after=inventory("V2after_cooling",35)
    for arr in (prior,final):
        np.testing.assert_array_equal(arr[:,0],np.arange(n))
        assert (arr[:,21]==256**3).all() and not arr[:,22:].any()
    for arr in (before,after):
        np.testing.assert_array_equal(arr[:,0],np.repeat(np.arange(n),2))
        np.testing.assert_array_equal(arr[:,3],np.tile([9,8],n))
        np.testing.assert_array_equal(arr[:,2],np.repeat(final[:,1],2))
    delta=(after[:,9]-before[:,9]).reshape(n,2).sum(axis=1)
    total=final[:,7]
    np.testing.assert_allclose(prior[:,7]+delta,total,rtol=1e-10,atol=0.)
    np.testing.assert_allclose([float(m[2]) for m in main[:n]],total,rtol=.005,atol=0.)
    # E.g. 1.91E-12 represents a bin of width 1e-14.
    import decimal
    printed=[decimal.Decimal(m[3]) for m in main[:n]]
    u=np.array(list(map(float,printed)))
    err=np.array([.5*10.**x.as_tuple().exponent for x in printed])
    assert np.all((u>err)&(u+err<total))
    use=slice(stride-1,None,stride)
    np.testing.assert_allclose(final[use,1],a,atol=5e-13,rtol=0.)
    columns[key+"_thermal"]=u[use]
    columns[key+"_rounding"]=err[use]
    columns[key+"_net_cooling"]=delta.cumsum()[use]
    report[key]=dict(thermal=float(u[-1]),rounding=float(err[-1]),thermal_fraction=float(u[-1]/total[-1]),
                     cumulative_cooling_change=float(delta.sum()),positive_cooling_steps=int((delta>0).sum()))
for model in ("q","n"):
    old,half="old"+model,"half"+model
    diff=columns[half+"_thermal"]-columns[old+"_thermal"]
    error=columns[half+"_rounding"]+columns[old+"_rounding"]
    report[model]=dict(last_difference_interval=[diff[-1]-error[-1],diff[-1]+error[-1]],
                       disjoint_bins=int((np.abs(diff)>error*1.000001).sum()))
np.savetxt("heat.tsv",np.column_stack(list(columns.values())),header="\t".join(columns),delimiter="\t")
print(json.dumps(report,indent=2,allow_nan=False))
