"""Resolve the native main-step gas energy diagnostic in supercomoving code units."""
import json
import re
from pathlib import Path

import h5py
import numpy as np

root=Path("src")
log=(root/"rank_0.log").read_text()
def inventory(version, label, width):
    tag=f"RAR_GLOBAL_INVENTORY_V{version}{label}"
    rows=np.array([list(map(float,part.split(None,width)[:width])) for part in log.split(tag)[1:]])
    assert np.isfinite(rows).all()
    return rows

first=inventory(1,"before_native_return",34)
end=inventory(1,"after_native_birth",34)
before=inventory(2,"before_cooling",36)
after=inventory(2,"after_cooling",36)
for x in (first,end):
    np.testing.assert_array_equal(x[:,0],np.arange(9))
    assert (x[:,2]==19).all() and not x[:,23:].any()
for x in (before,after):
    np.testing.assert_array_equal(x[:,0],np.repeat(np.arange(9),7))
    np.testing.assert_array_equal(x[:,3],np.tile(np.arange(14,7,-1),9))
    np.testing.assert_array_equal(x[:,2],np.repeat(end[:,1],7))
cool=(after[:,9]-before[:,9]).reshape(9,7).sum(1)
np.testing.assert_allclose(first[:,7]+cool,end[:,7],rtol=1e-10,atol=0)
main=np.array(re.findall(r"Main step=\s*(\d+) mcons=\s*(\S+) econs=\s*(\S+) epot=\s*(\S+) ekin=\s*(\S+) eint=\s*(\S+)",log),float)
np.testing.assert_array_equal(main[:,0],np.arange(1,10))
assert (main[:,3]==0).all()
energy=end[:,7]
metric=(energy-energy[0])/(energy+energy[0])
np.testing.assert_allclose(main[:,4],energy,rtol=.005,atol=0)
np.testing.assert_allclose(main[:,2],metric,rtol=0,atol=.000051)
totals=np.zeros(6)
with h5py.File(root/"output_00001/data_00001.h5") as f:
    assert f["header"].attrs["nstep_coarse"].item()==8
    for level in range(8,15):
        a,u,g=[f[f"{kind}/level_{level}"] for kind in ("amr","hydro","gravity")]
        for start in range(0,a["son_flag"].size,131072):
            sl=slice(start,start+131072)
            use=a["son_flag"][sl]==0
            rho,*p,e=[u[f"uold_{i}"][sl][use] for i in range(1,6)]
            force=np.stack([g[f"f_{i}"][sl][use] for i in range(1,4)])
            kin=.5*np.sum(np.square(p),axis=0)/rho
            assert np.all(rho>0) and np.all(e>kin)
            totals+=np.array([rho.sum(),kin.sum(),(e-kin).sum(),e.sum(),(p*force).sum(),np.sum(force**2)])/8**level
mass,kin,thermal,total,power,f2=totals
ref=json.loads((root/"summary.json").read_text())
np.testing.assert_allclose([mass,total,np.sqrt(f2)],[end[7,3],energy[7],ref["checkpoint"]["rms"]],rtol=1e-8,atol=0)
np.testing.assert_allclose(total,kin+thermal,rtol=1e-12,atol=0)
change=energy[7]-energy[0]
net=cool[1:8].sum()
np.savetxt("steps.tsv",np.column_stack((main[:,0],end[:,1],first[:,7],cool,energy,main[:,2],metric)),
           delimiter="\t",header="step a before_sources cooling_net end_energy printed_metric reconstructed")
print(json.dumps(dict(step1=energy[0],step8=total,kinetic8=kin,thermal8=thermal,metric8=metric[7],
                      relative_to_step1=change/energy[0],change=change,cooling_net=net,
                      cooling_fraction=net/change,unassigned=change-net,instantaneous_p_dot_g8=power,
                      max_metric_error=max(abs(metric-main[:,2]))),indent=2,allow_nan=False))
