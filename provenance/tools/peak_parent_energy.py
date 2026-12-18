"""Audit gas energy inventories without assigning a Newtonian energy to QUMOND."""
import json
from pathlib import Path
import re
import sys

import h5py
import numpy as np
from check_qumond_cosmo_step import records
from ramses_snapshot_units import physical_units,M_PER_KPC

root=Path(sys.argv[1])
level={"grid6":6,"grid7":7}.get(sys.argv[2],8)
partial=sys.argv[2]=="failed_q"
report={"steps":310} if partial else json.loads((root/"summary.json").read_text())
text=(root/"rank_0.log").read_text()
steps=report["steps"]
def read(tag,n):
    a=records(text,"RAR_GLOBAL_INVENTORY_"+tag,n)
    assert np.isfinite(a).all()
    return a
prior=read("V1before_native_return",33)
final=read("V1after_native_birth",33)
for arr in (prior,final):
    np.testing.assert_array_equal(arr[:,0],np.arange(steps))
    assert (arr[:,21]==(2**level)**3).all() and (arr[:,22:]==0).all()
    assert (arr[:,7]>0).all()
before=read("V2before_cooling",35)
after=read("V2after_cooling",35)
for arr in (before,after):
    np.testing.assert_array_equal(arr[:,0],np.repeat(np.arange(steps),2))
    np.testing.assert_array_equal(arr[:,3],np.tile([level+1,level],steps))
    np.testing.assert_array_equal(arr[:,2],np.repeat(final[:,1],2))
cool=(after[:,9]-before[:,9]).reshape(-1,2).sum(1)
np.testing.assert_allclose(prior[:,7]+cool,final[:,7],rtol=1e-10,atol=0)
main=np.array(re.findall(r'Main step=\s*(\d+) mcons=\s*(\S+) econs=\s*(\S+) epot=\s*(\S+) ekin=\s*(\S+) eint=\s*(\S+)',text),float)
assert np.isfinite(main).all() and (main[:,3]==0).all()
idx=main[:,0].astype(int)-1
np.testing.assert_array_equal(idx,np.arange(len(main)))
assert len(main) in (steps-1,steps)
# Compare the printed gas term to the independently logged total gas energy.
gas=final[idx,7]
np.testing.assert_allclose(main[:,4],gas,rtol=.005)
estimate=(gas-gas[0])/(gas+gas[0])
print_error=np.max(abs(main[:,2]-estimate))
np.testing.assert_allclose(main[:,2],estimate,atol=.00051,rtol=0)
if partial:
    assert "nonpositive raw evolving gas internal energy" in (root/"rank_12.log").read_text()
    assert not list(root.glob("output_[0-9]*"))
    print(json.dumps(dict(prefix_only=True,steps=steps,a=final[-1,1],last_printed_econs=main[-1,2],
        maximum_printed_error=print_error,net_cooling_module=cool.sum(),total=final[-1,7],
        change_from_first_pre_cooling=final[-1,7]-prior[0,7]),indent=2,allow_nan=False))
    np.savetxt("gas.tsv",np.column_stack((final[:,0]+1,final[:,1],prior[:,7],cool,final[:,7])),delimiter="\t",
               header="step\ta\tbefore_return\tcooling_change\tend_gas_energy")
    sys.exit(0)
path=root/"output_00001/data_00001.h5"
with h5py.File(path) as h:
    a=report["aexp"]
    saved={k:float(np.asarray(h["header"].attrs[k]).item()) for k in ("boxlen_ini","h0","omega_m")}
    assert int(np.asarray(h["header"].attrs["levelmin"]).item())==level
    if "saved" in report:
        for k,value in saved.items():
            np.testing.assert_allclose(report["saved"][k],value,rtol=1e-12)
    else:
        assert level in (6,7) and steps==621
        np.testing.assert_allclose(list(saved.values()),[100,67.36,.0493017],rtol=1e-6)
    u=physical_units(path,a,saved["boxlen_ini"],saved["h0"],saved["omega_m"])
    kms=u.box_kpc*M_PER_KPC/u.time_seconds/1000
    amr=h[f"amr/level_{level}"]
    gas=h[f"hydro/level_{level}"]
    gravity=h[f"gravity/level_{level}"]
    size=(2**level)**3
    assert amr["son_flag"].size==size and not np.any(amr["son_flag"][:])
    sums=np.zeros(9)
    low=np.inf
    for lo in range(0,size,2**19):
        chunk=slice(lo,lo+2**19)
        d,*pp,e=[gas[f"uold_{i}"][chunk] for i in range(1,6)]
        f=np.stack([gravity[f"f_{i}"][chunk] for i in range(1,4)])
        assert (d>0).all() and np.isfinite(f).all()
        p=np.stack(pp)
        k=.5*(p*p).sum(0)/d
        t=e-k
        assert np.min(t)>0
        low=min(low,float(np.min(t/d)))
        sums+=np.array([d.sum(),k.sum(),t.sum(),e.sum(),(f*f).sum(),(p*f).sum(),*(p.sum(1))])/size
assert np.isfinite(sums).all()
mass,kin,thermal,total,f2,power=sums[:6]
np.testing.assert_allclose([mass,total,np.sqrt(f2)],[final[-1,3],final[-1,7],report["final_rms_force"]],rtol=1e-9)
np.testing.assert_allclose(sums[6:],final[-1,4:7],atol=1e-16)
np.testing.assert_allclose(kin+thermal,total,rtol=1e-13)
np.savetxt("gas.tsv",np.column_stack((final[:,0]+1,final[:,1],prior[:,7],cool,final[:,7])),delimiter="\t",
           header="step\ta\tbefore_return\tcooling_change\tend_gas_energy")
out=dict(steps=steps,a=a,main_steps=len(main),last_printed_econs=main[-1,2],
         maximum_printed_error=print_error,net_cooling_module=cool.sum(),
         change_from_first_pre_cooling=total-prior[0,7],kinetic=kin,thermal=thermal,total=total,
         rms_speed_kms=np.sqrt(2*kin/mass)*kms,min_specific_thermal_km2_s2=low*kms**2,
         rms_sound_kms=np.sqrt(10/9*thermal/mass)*kms,endpoint_gravity_power=power,
         bulk_speed_kms=np.linalg.norm(sums[6:])*kms/mass)
print(json.dumps(out,indent=2,allow_nan=False))
