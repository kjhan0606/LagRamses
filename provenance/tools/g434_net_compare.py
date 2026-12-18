"""Compare aligned native leaf histories, including the time dependence of the null signal."""
import csv
import json
from pathlib import Path
import sys
import numpy as np
from check_qumond_cosmo_step import read_epoch

first,second = map(Path,sys.argv[1:3])
results = []
for tag in sorted(p.name for p in first.glob("q*_*_?") if p.is_dir()):
    old,new = first/tag,second/tag
    assert (old/"effective.nml").read_bytes()==(new/"effective.nml").read_bytes()
    for f in old.glob("ic?/ic_*"):
        assert f.read_bytes()==(new/f.relative_to(old)).read_bytes()
    wave = tag.endswith("_1")
    peak = gap = maxforce = maxmass = 0.
    for i in range(33):
        name = f"composite_epoch_{i:05d}_leaf.tsv"
        a,t,k,x = read_epoch(old/name)
        b,u,l,y = read_epoch(new/name)
        np.testing.assert_array_equal([a,t],[b,u])
        np.testing.assert_array_equal(k,l)
        np.testing.assert_array_equal(x[:,:6],y[:,:6])
        w = y[:,5]**3
        if not i:
            np.testing.assert_array_equal(x,y)
            mass = w@y[:,6]
        for z in (x,y):
            maxmass = max(maxmass,abs(w@z[:,6]-mass))
        d = y[:,6]-y[0,6]
        peak = max(peak,np.ptp(d))
        maxforce=max(maxforce,np.max(abs(y[:,10:])))
        gap=max(gap,np.sqrt(w@((x[:,6]-y[:,6])**2))/mass)
    baseline = np.sqrt(w@((x[:,6]-mass)**2))/mass
    results.append(dict(run=tag,max_mass_error=maxmass,max_new_span=peak,
                        max_new_force=maxforce,max_rms_gap=gap,
                        gap_over_final=gap/baseline if wave else None))
    assert maxmass < 1e-12
assert len(results)==18
with open("comparison.csv","x") as f:
    writer=csv.DictWriter(f,fieldnames=results[0])
    writer.writeheader()
    writer.writerows(results)
print(json.dumps(results,indent=2,allow_nan=False))
