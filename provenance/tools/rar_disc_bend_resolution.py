"""Resolution sensitivity of signed log acceleration bends in the smooth disc."""
import csv
import json
import sys
from pathlib import Path
import numpy as np

base = Path(sys.argv[1])
meta = json.loads((base/"result.json").read_text())
for name,level in (("low",6),("high",7)):
    m = meta[name]
    if m["levelmax"]!=level or not m["baryon_source_bitwise_equal"] or m["q_first_stage_relative_difference"]>2e-8:
        raise ValueError("Unmatched gravity sources")
if meta["low"]["source_commit"]!=meta["high"]["source_commit"]:
    raise ValueError("Different solver versions")
table = np.genfromtxt(base/"rotation_rar.csv",delimiter=",",names=True)
r = table["radius_kpc"]
if len(r)!=32 or not np.all(np.diff(r)>0):
    raise ValueError("Unexpected radial sample")
names = ("newtonian_baryon","newtonian_halo","qumond_baryon")
high = np.array([table[key] for key in ("gbar_cgs","g_lcdm_cgs","g_qumond_cgs")])
change = np.array([table["fractional_force_resolution_change_"+n] for n in names])
low = high/(1+change)
for a in (high,low):
    if not np.isfinite(a).all() or np.any(a<=0):
        raise ValueError("Nonphysical accelerations")
for n,g in zip(names,high):
    np.testing.assert_allclose(table["v_"+n+"_kms"]**2,g*r*3.0856775814913673e21/1e10,rtol=1e-12)
def rms(x):
    return float(np.sqrt(np.mean(x*x)))

def curves(g):
    return np.log10(np.vstack((g,g[2]-g[0],g[1]/g[2])))
labels = (*names,"extra","halo_over_qumond")
a,b = curves(low),curves(high)
result = dict(source_commit=meta["high"]["source_commit"],radius_kpc=[r[0],r[-1]],
              cell_kpc=[10/64,10/128],force_shift_rms_dex=dict(zip(labels,map(rms,b-a))),bends=[])
x = np.log10(r)
with open("bends.csv","x") as stream:
    writer=csv.writer(stream)
    writer.writerow(["half_span_kpc","r_kpc","halo_minus_q_low_dex","halo_minus_q_high_dex","shift_dex"])
    for h in (1,2,3,4,6,8):
        i=np.arange(h,len(x)-h)
        w=(x[i]-x[i-h])/(x[i+h]-x[i-h])
        def bend(y):
            return y[...,i]-(1-w)*y[...,i-h]-w*y[...,i+h]
        np.testing.assert_allclose(bend(2*x+3),0,atol=2e-15)
        u,v=bend(a),bend(b)
        np.testing.assert_allclose(v[1]-v[2],v[-1],atol=1e-14)
        span=float(r[h]-r[0])
        for j,y,z in zip(i,u[-1],v[-1]):
            writer.writerow([span,r[j],y,z,z-y])
        # Fix the central radii to remove edge attrition as span grows.
        keep=(i>=8)&(i<len(x)-8)
        if keep.sum()!=16:
            raise ValueError("Wrong common radial support")
        delta=v[-1,keep]-u[-1,keep]
        common=dict(centres=int(keep.sum()),first_kpc=float(r[i[keep][0]]),last_kpc=float(r[i[keep][-1]]),
                    shift_over_contrast=rms(delta)/rms(v[-1,keep]),
                    sign_reversals=int(np.sum(u[-1,keep]*v[-1,keep]<0)))
        result["bends"].append(dict(half_span_kpc=span,centres=len(i),common=common,
            high_rms_dex=dict(zip(labels,map(rms,v))),shift_rms_dex=dict(zip(labels,map(rms,v-u))),
            shift_over_contrast=rms(v[-1]-u[-1])/rms(v[-1]),
            contrast_sign_reversals=int(np.sum(u[-1]*v[-1]<0))))
print(json.dumps(result,indent=2,allow_nan=False))
