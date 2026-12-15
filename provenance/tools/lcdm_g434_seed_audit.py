"""Separate accepted Bondi mass, radiated energy, and actual gas heat."""
import sys
import json
import re
from pathlib import Path
import numpy as np
from check_qumond_cosmo_step import records

root=Path(sys.argv[1])
mass=float(np.float32(.315))*1.88e-29*(float(np.float32(67.36))/100)**2*(16*3.08e24)**3
check=np.testing.assert_allclose


def audit(name):
    log=(root/name/"run.log").read_text()
    ev=records(log,"RAR_NATIVE_SINK_ACCRETION_V1",50)
    if not len(ev) or np.any(ev[:,3]!=1) or np.any(ev[:,4]!=18) or np.any(ev[:,7]<0):
        raise ValueError("Unknown sink, negative mass or invalid scalar layout")
    check(ev[:,6],2**(-3*ev[:,1]),rtol=1e-13,atol=0)
    check(ev[:,9],.1,rtol=0,atol=0)
    check(ev[:,8],.9*ev[:,7],rtol=1e-12,atol=0)
    check(ev[:,10],.1*ev[:,7]*mass*2.99792458e10**2,rtol=1e-10,atol=0)
    x,y=ev[:,11:29],ev[:,29:47]
    if np.any(x[:,0]<=0) or np.any(y[:,0]<=0):
        raise ValueError("Empty donor")
    check((x[:,0]-y[:,0])*ev[:,6],ev[:,7],atol=5e-19,rtol=1e-8)
    check(y,x*(1-ev[:,7:8]/ev[:,6:7]/x[:,:1]),rtol=1e-12,atol=1e-25)
    check(ev[:,47:],ev[:,8:9]*x[:,1:4]/x[:,:1],rtol=1e-12,atol=1e-25)
    chunks=re.split(r"RAR_GLOBAL_INVENTORY_V1\s*(before_agn|after_agn)\s+",log)
    if chunks[1::2]!=["before_agn","after_agn"]*5:
        raise ValueError("Missing feedback boundaries")
    data=np.array([list(map(float,t.split()[:33])) for t in chunks[2::2]])
    if not np.isfinite(data).all() or np.any(data[:,32]!=1) or np.any(data[:,22]!=960):
        raise ValueError("Invalid physical inventory")
    pre,post=data[::2],data[1::2]
    check(pre[:,0],np.arange(5),atol=0,rtol=0)
    check(pre[:,27],pre[:,28],atol=1e-19,rtol=1e-10)
    check(np.delete(pre,7,axis=1),np.delete(post,7,axis=1),rtol=0,atol=0)
    delta=post[:,7]-pre[:,7]
    acc=np.array([ev[ev[:,0]<k,8].sum() for k in range(5)])
    check(pre[:,28],1e-8+acc,rtol=1e-10,atol=1e-19)
    radiation=np.array([ev[ev[:,0]<k,10].sum() for k in range(5)])
    total=pre[:,3]+pre[:,25]+pre[:,28]+radiation/(mass*2.99792458e10**2)
    check(total,total[0],rtol=0,atol=1.e-12)
    unit=mass*(16*1.e5*float(np.float32(67.36))/pre[:,1])**2
    for k,part in enumerate(chunks[2::4]):
        deposits=records(part,"RAR_AGN_COMMIT_V1",27)
        if len(deposits):
            check(deposits[:,8],0,atol=0,rtol=0)
            check(deposits[:,7],deposits[:,13],atol=1e-23,rtol=1e-10)
        check(delta[k],deposits[:,13].sum(),atol=2e-23,rtol=1e-10)
    if name=="on":
        check(delta*unit,.15*.1*np.diff(np.r_[0,acc])*mass*3e10**2,rtol=1e-8,atol=1e40)
    elif np.any(delta) or "RAR_AGN_COMMIT_V1" in log:
        raise ValueError("Disabled feedback altered gas")
    out=dict(aexp=pre[:,1].tolist(),mass_code=pre[:,28].tolist(),star_count=pre[:,24].tolist(),
        deposited_erg=(delta*unit).tolist(),cumulative_radiation_erg=radiation.tolist(),
        max_mass_drift_code=float(max(abs(total-total[0]))),post_boundary_receipts=int(sum(ev[:,0]==4)))
    return pre,ev,out


off,e0,a=audit("off")
on,e1,b=audit("on")
k=int(np.flatnonzero(np.array(b["deposited_erg"])>0)[0])
np.testing.assert_array_equal(off[:k+1],on[:k+1])
np.testing.assert_array_equal(e0[e0[:,0]<k],e1[e1[:,0]<k])
print(json.dumps(dict(first_step=k,first_thermal_fraction=b["deposited_erg"][k]/b["cumulative_radiation_erg"][k],
                      off=a,on=b),indent=2,allow_nan=False))
