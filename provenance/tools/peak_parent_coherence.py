"""Separate signed input correlations from subsequent hydro correlations."""
import csv
import json
from pathlib import Path

import numpy as np
from scipy.fft import rfftn
from qumond_parent_spectra import spline

data = dict(np.load("linear.npz", allow_pickle=False))
norm = json.loads(Path("seed/normalization.json").read_text())
with open("seed/wnoise_0008.bin", "rb") as f:
    np.testing.assert_array_equal(np.fromfile(f, "<i4", 3), [256]*3)
    noise = np.fromfile(f, "<f8").reshape((256,)*3)
a = np.arange(-31,32)
z = np.arange(32)
n2 = a[:,None,None]**2 + a[None,:,None]**2 + z[None,None,:]**2
keep = (n2>0) & (n2<32**2)
n2 = n2[keep]
idx = np.searchsorted(data["shell"],n2)
np.testing.assert_array_equal(data["shell"][idx], n2)
k = data["k"][idx]
ft = rfftn(noise)[np.ix_(a%256,a%256,z)][keep]/256**1.5
w = np.broadcast_to(np.where(z==0,1.,2.),keep.shape)[keep]
power = w*abs(ft)**2*norm["force_pnorm"]*(2*np.pi/100)**3*k**norm["nspec"]
tables = {b:np.loadtxt(f"seed/{b}/transfer_z99.dat") for b in ("q","l")}
hydro = list(csv.DictReader(open("bands.csv")))
audit = list(csv.DictReader(open("modes.csv")))
rows = []
for rec in hydro:
    field = rec["field"]
    left, right = int(rec["n_min"]),int(rec["n_stop"])
    mask = (n2>=left**2)&(n2<right**2)
    weight = power[mask]
    for source, t in (("seed",0),("base",0),("fine",0),("base",1),("fine",1),("hydro",1)):
        if source=="hydro":
            q, l, diff = (float(rec[name]) for name in ("q","l","l_q"))
            corr = (q*q+l*l-diff*diff)/(2*q*l)
        else:
            def transfer(b):
                if source=="seed":
                    if field=="delta":
                        return spline(tables[b],2,k[mask])
                    return spline(tables[b],11,k[mask])*norm["factors"][b]["H_km_s_Mpc"]/(100*norm["h"])
                return data[f"{source}_{b}_{field}"][t,idx[mask]]
            x,y = transfer("q"),transfer("l")
            q, l, diff = (np.sqrt(weight @ (v**2)) for v in (x,y,x-y))
            corr = weight @ (x*y)/q/l
            np.testing.assert_allclose(q*q+l*l-2*corr*q*l, diff**2, rtol=1e-10, atol=0.)
            if source in ("seed","fine"):
                for b, value in (("l",l),("q",q)):
                    ref, = [r for r in audit if r["model"]==b and r["field"]==field
                            and int(r["n_min"])==left and int(r["n_stop"])==right and int(r["epoch"])==t]
                    if source=="seed":
                        err = abs(float(ref["rms"])/value-1)
                        assert err <= float(ref["seed_error"])+1e-11
                    else:
                        np.testing.assert_allclose(value,float(ref["gr_rms"]),rtol=1e-10,atol=0.)
        assert np.isfinite([q,l,diff,corr]).all() and abs(corr)<=1+1e-12
        rows.append(dict(field=field,n_min=left,n_stop=right,source=source,epoch=t,
                         q_rms=q,l_rms=l,ratio=q/l,r=corr,difference=diff))
assert len(rows)==60
with open("coherence.csv","x",newline="") as out:
    writer=csv.DictWriter(out,fieldnames=rows[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
