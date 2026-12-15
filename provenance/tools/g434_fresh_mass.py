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
    if not np.isfinite(data).all() or np.any(data[:,32]!=np.repeat([0,0,0,1,1],2)) or np.any(data[:,22]!=960):
        raise ValueError("Invalid physical inventory")
    pre,post=data[::2],data[1::2]
    check(pre[:,0],np.arange(5),atol=0,rtol=0)
    check(pre[:,27],pre[:,28],atol=1e-19,rtol=1e-10)
    check(np.delete(pre,7,axis=1),np.delete(post,7,axis=1),rtol=0,atol=0)
    delta=post[:,7]-pre[:,7]
    acc=np.array([ev[ev[:,0]<k,8].sum() for k in range(5)])
    assert re.findall(r"Level =\s*(\d+) New sink =\s*(\d+) Tot =\s*(\d+)",log)==[("5","1","1")]
    seed=np.array([0.,0.,0.,1.,1.])*2e38/mass
    check(pre[:,28],seed+acc,rtol=1e-9,atol=1e-19)
    check(pre[:,23],pre[0,23],rtol=0,atol=1e-12)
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
    main=re.findall(r"Main step=\s*(\d+) mcons=\s*(\S+)",log)
    assert [int(r[0]) for r in main]==[1,2,3,4]
    gas_change=pre[1:,3]/pre[1,3]-1
    displayed=[float(x[1]) for x in main]
    check(displayed,[float(f"{x:.2E}") for x in gas_change],rtol=0,atol=0)
    radiated=radiation/(mass*2.99792458e10**2)
    check(radiated,[ev[ev[:,0]<k,7].sum()*.1 for k in range(5)],rtol=1e-10,atol=0)
    assert np.all(np.isfinite(total))
    return dict(gas=pre[:,3].tolist(),stars=pre[:,25].tolist(),bh=pre[:,28].tolist(),
                star_count=pre[:,24].tolist(),radiated=radiated.tolist(),dm=pre[:,23].tolist(),
                seed_code=seed[-1],retained_code=acc.tolist(),gas_relative=gas_change.tolist(),
                reported_mcons=displayed,baryons_with_radiation=total.tolist(),
                max_absolute_drift=float(max(abs(total-total[0]))),
                max_relative_drift=float(max(abs(total/total[0]-1))),
                thermal_deposit_erg=(delta*unit).tolist(),post_boundary_rows=int(sum(ev[:,0]==4)),
                accretion_rows=len(ev),site_nan_rows=sum("NaN" in line for line in log.splitlines()
                   if line.startswith("RAR_SINK_SITE_V1")))


quiet,ledger=map(audit,("quiet","ledger"))
bad=ledger.pop("site_nan_rows")
assert quiet.pop("site_nan_rows")==0
assert quiet==ledger
assert bad==(3 if root.name.endswith("1755026") else 0)
print(json.dumps(dict(ledger_nan_rows=bad,**quiet),indent=2,allow_nan=False))
