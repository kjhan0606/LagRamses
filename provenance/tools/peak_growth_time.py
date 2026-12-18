"""Sensitivity of each long-wave score to the time step of the full-spectrum reference."""
import csv
import json
from pathlib import Path

import numpy as np
from scipy.fft import rfftn
from g434_matched_density import grafic_density, snapshot_density

n=256
k=np.rint(n*np.fft.fftfreq(n)).astype(int)
z=np.arange(129)[None,None,:]
s=k[:,None,None]**2+k[None,:,None]**2+z**2
mask=(s>=16)&(s<=112**2)
r2=s[mask]
weights=np.broadcast_to(np.where(z==0,1.,2.),s.shape)[mask]
band=np.searchsorted(np.square([8,16,32,64,96]),r2,side="right")
def read(label,steps):
    root=Path(label)
    ic,h=grafic_density(root/"ic8/ic_deltab")
    data,meta=snapshot_density(root/"output_00001/data_00001.h5")
    summary=json.loads((root/"summary.json").read_text())
    assert summary["steps"]==steps and summary["saved"]==meta
    np.testing.assert_allclose(meta["aexp"],.020007157295234,rtol=1.e-11,atol=0)
    assert data.min()>-1 and np.isfinite(data).all()
    return rfftn(data-ic,norm="forward")[mask]

a=read("coarse",621)
b=read("fine",1242)
with open("cross.csv") as f:
    previous=[r for r in csv.DictReader(f) if (r["left"],r["right"],r["field"],r["epoch"])==
              ("qfine","q","density","change") and int(r["lo"])>=4]
assert len(previous)==8
for row in previous:
    lo,hi=int(row["lo"]),int(row["hi"])
    use=(r2>=lo**2)&(r2<hi**2 if hi!=112 else r2<=hi**2)
    ratio=np.sqrt((weights[use]@abs(a[use]-b[use])**2)/(weights[use]@abs(a[use])**2))
    np.testing.assert_allclose(ratio,float(row["rms_difference_over_right"]),atol=1.e-12,rtol=1.e-7)

long=read("long",621) if Path("long").exists() else None
if long is not None:
    with open("bands.csv") as f:
        prior={(r["smoothing"],r["lower_mode"]):float(r["score"]) for r in csv.DictReader(f)
               if r["case"]=="original"}
    assert len(prior)==14
with open("timing.csv","x") as f:
    w=csv.writer(f,lineterminator="\n")
    w.writerow("filter lower_mode coarse_rms fine_rms relative_change score_coarse score_fine delta_score time_over_residual".split())
    for name,factor in [("raw",weights),("one_cell",weights*np.exp(-(2*np.pi/n)**2*r2))]:
        def rms(v):
            p=np.bincount(band,weights=factor*abs(v)**2)
            return np.sqrt(np.r_[p,p.sum()])
        ca,cb,err=rms(a),rms(b),rms(a-b)
        if long is not None:
            ra,rb=rms(a-long),rms(b-long)
            sa,sb=1-(ra/ca)**2,1-(rb/cb)**2
            assert np.all(abs(ra-rb)<=err+1.e-16)
        for i,key in enumerate(("4","8","16","32","64","96","all")):
            extra=[""]*4
            if long is not None:
                np.testing.assert_allclose(sa[i],prior[name,key],rtol=0,atol=1.e-12)
                extra=[sa[i],sb[i],sb[i]-sa[i],err[i]/ra[i]]
            w.writerow([name,key,ca[i],cb[i],err[i]/ca[i],*extra])
