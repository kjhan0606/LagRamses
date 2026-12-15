"""Check physical BH mass, accepted accretion, and thermal energy before cooling."""
import json
from pathlib import Path
import re
import sys
import numpy as np
from check_qumond_cosmo_step import records

root = Path(sys.argv[1])
h0 = float(np.float32(67.36))
mass = float(np.float32(.0493017))*1.88e-29*(h0/100)**2*(16*3.08e24)**3
close = np.testing.assert_allclose


def audit(mode):
    text = (root/mode/"run.log").read_text()
    clock = records(text,"RAR_QUMOND_SSP_CLOCK_V1",6)
    dt = records(text,"RAR_QUMOND_EVOLVE_END_V1",5)
    for rows in clock,dt:
        np.testing.assert_array_equal(rows[:,0],[0,1])
    if np.any(clock[:,5]<=0) or np.any(clock[:,3]<=.8):
        raise ValueError("Invalid expansion or proper time")
    src = records(text,"RAR_NATIVE_SINK_SOURCE_V1",7)
    if len(src)<3 or np.any(src[:,2]!=1):
        raise ValueError("Missing unique sink")
    close(src[:,4],src[:,5],rtol=1e-12,atol=0)
    ev = records(text,"RAR_NATIVE_SINK_ACCRETION_V1",50)
    if not len(ev) or np.any(ev[:,3]!=1) or np.any(ev[:,4]!=18) or np.any(ev[:,7]<0):
        raise ValueError("Missing or invalid donor events")
    close(ev[:,8],.9*ev[:,7],rtol=1e-12,atol=0)
    close(ev[:,10],.1*ev[:,7]*mass*2.99792458e10**2,rtol=1e-10,atol=0)
    close((ev[:,11]-ev[:,29])*ev[:,6],ev[:,7],atol=5e-19,rtol=1e-8)
    close(ev[:,29:46],ev[:,11:28]*(ev[:,29:30]/ev[:,11:12]),rtol=1e-12,atol=5e-15)
    compact = re.sub(r"RAR_NATIVE_SINK_INVENTORY_V1\s*","RAR_NATIVE_SINK_INVENTORY_V1",text)

    def inventory(label):
        rows = records(compact,"RAR_NATIVE_SINK_INVENTORY_V1"+label,13)
        np.testing.assert_array_equal(rows[:,0],[0,1])
        close(rows[:,2],1,rtol=0,atol=0)
        close(rows[:,1],dt[:,2],rtol=1e-13,atol=1e-15)
        return rows

    pre,post = inventory("before_feedback"),inventory("after_feedback")
    before,after = inventory("before_accretion"),inventory("after_accretion")
    gross = np.array([ev[ev[:,0]==k,7].sum() for k in range(2)])
    if gross[0]<=0:
        raise ValueError("No first-step mass transfer")
    close(before[:,3]-after[:,3],gross,rtol=1e-7,atol=1e-14)
    close(after[:,8],1e-8+.9*gross.cumsum(),rtol=1e-11,atol=1e-20)
    close(np.delete(pre,7,1),np.delete(post,7,1),rtol=0,atol=0)
    heat = post[:,7]-pre[:,7]
    parts = compact.split("RAR_NATIVE_SINK_INVENTORY_V1before_feedback")[1:]
    for delta,part in zip(heat,parts):
        deposits = records(part.split("RAR_NATIVE_SINK_INVENTORY_V1after_feedback")[0],"RAR_AGN_COMMIT_V1",27)
        close(delta,deposits[:,13].sum(),atol=1e-18,rtol=1e-8)
    erg = heat*mass*(16*1e5*h0/clock[:,3])**2
    if mode=="on":
        if erg[0]<=0:
            raise ValueError("No first-step gas heating")
        close(erg,.15*.1*.9*gross*mass*3e10**2,rtol=1e-6,atol=0)
    elif np.any(heat) or "RAR_AGN_COMMIT_V1" in text:
        raise ValueError("Disabled AGN deposited energy")
    out = dict(scale_factor=clock[:,3].tolist(),gross_code=gross.tolist(),final_bh_code=post[-1,8],
               deposited_erg=erg.tolist(),radiated_erg=(.1*gross*mass*2.99792458e10**2).tolist(),
               max_deposit_mass_error=float(max(abs(src[:,4]-src[:,5]))),
               endpoint_time_bias=(dt[:,3]*clock[:,3]**2/(clock[:,2]-clock[:,1])-1).tolist())
    return pre[0], ev[ev[:,0]==0], out


off,e0,a = audit("off")
on,e1,b = audit("on")
np.testing.assert_array_equal(off,on)
np.testing.assert_array_equal(e0,e1)
print(json.dumps(dict(off=a,on=b),indent=2,allow_nan=False))
