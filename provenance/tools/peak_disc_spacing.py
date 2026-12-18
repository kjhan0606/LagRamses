"""Fixed 64 kpc periodic NGC 2403 force experiment with a fixed halo for each M/L."""
import csv
import json
from pathlib import Path
import numpy as np
from ngc2403_fr02_periodic_boxes import solve_disc,KPC_CM
from ngc2403_radial_contrast import contrast_weights

p=Path("inputs")
contract=json.loads((p/"source_contract.json").read_text())
assert np.isclose(contract["unit_length_cm"]/KPC_CM,64)
stars,gas=[np.loadtxt(p/f,skiprows=1) for f in ("star_profile_code.dat","hi_profile_code.dat")]
time=json.loads((p/"units.json").read_text())["newtonian_fields"][0]["unit_time_s"]
base=np.genfromtxt(p/"compiled.csv",delimiter=",",names=True,usecols=(0,3,4,5,6))
halo=np.genfromtxt(p/"photometric.csv",delimiter=",",names=True,usecols=(0,1,4,6))
r=base["radius_kpc"]
assert r.size==64 and np.all(np.diff(r)>0)
ix=np.searchsorted(r,[1.77,2.18,2.57])
np.testing.assert_array_equal(r[ix],[1.77,2.18,2.57])
_,w=contrast_weights(np.log10(r[ix]),1)
def contrast(v):
    return (w*np.log10(v[ix]**2/r[ix])).sum().item()
summary=[]
with open("curves.csv","x") as stream:
    writer=csv.writer(stream)
    writer.writerow("ml dx_pc radius_kpc baryon_kms qumond_kms nfw_kms".split())
    for ml,key in ((.5,"05"),(.7,"07")):
        rows=halo[halo["stellar_ml"]==ml]
        np.testing.assert_array_equal(rows["radius_kpc"],r)
        dm=rows["vnfw"]**2-rows["vbar"]**2
        assert np.all(dm>0)
        prev=None
        for n in (512,1024,2048):
            mass,b,q=solve_disc(stars,gas,contract,ml,n//2,r,time,8,dx=1/n)
            if n==512:
                for v,col in ((b,"newton"),(q,"qumond")):
                    np.testing.assert_allclose(v,base[col+"_ml"+key],rtol=0,atol=1.e-5)
            h=np.sqrt(b*b+dm)
            vals=np.array([b,q,h])
            assert np.all(np.isfinite(vals)) and np.all(vals>0)
            dx=64000/n
            for row in zip(r,b,q,h):
                writer.writerow((ml,dx,*row))
            stream.flush()
            cb,cq,ch=map(contrast,vals)
            item=dict(ml=ml,dx_pc=dx,mass_msun=mass,bar=cb,q=cq,nfw=ch,q_minus_nfw=cq-ch)
            if prev is not None:
                item["max_speed_change_kms"]=abs(vals-prev).max(axis=1).tolist()
                item["max_triplet_speed_change_kms"]=abs(vals[:,ix]-prev[:,ix]).max(axis=1).tolist()
                item["contrast_change_dex"]=(np.array([cb,cq,ch])-list(map(contrast,prev))).tolist()
                item["gap_change_dex"]=cq-ch-summary[-1]["q_minus_nfw"]
            summary.append(item)
            print(json.dumps(item,allow_nan=False),flush=True)
            prev=vals
Path("summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")
