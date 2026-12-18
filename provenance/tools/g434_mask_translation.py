"""Compare the registered mask with a regular lattice of periodic translations."""
import json
import sys
from pathlib import Path
import numpy as np
from g434_initial_velocity import velocity
from g434_matched_density import grafic_density
from g434_matched_thermal import refmap

def measure(x,y,indices):
    a=x[:,indices]
    b=y[:,indices]
    a-=a.mean(axis=1,keepdims=True)
    b-=b.mean(axis=1,keepdims=True)
    return float(np.sum(a*b)/np.sqrt(np.sum(a*a)*np.sum(b*b)))

def load(path):
    d,h=grafic_density(path/"ic_deltab")
    v=np.stack([velocity(path/f"ic_velb{axis}",reg,h) for axis in "xyz"])
    return d.reshape(1,-1),v.reshape(3,-1).astype(float)

q,f,prior=map(Path,sys.argv[1:])
mask,reg=refmap(q/"ic_refmap")
other,reg2=refmap(f/"ic_refmap")
np.testing.assert_array_equal(reg,reg2)
np.testing.assert_array_equal(mask,other)
coords=np.argwhere(mask)
assert len(coords)==15116
x=load(f)
y=load(q)
offsets=np.indices((8,8,8)).reshape(3,-1).T*32
table=[]
for offset in offsets:
    idx=np.ravel_multi_index(((coords+offset)%256).T,mask.shape)
    table.append([measure(a,b,idx) for a,b in zip(x,y)])
data=np.array(table)
assert np.isfinite(data).all() and np.max(np.abs(data))<=1
ref=json.loads(prior.read_text())["fields"]
out={}
for i,key in enumerate(("delta","velocity_kms")):
    v=data[1:,i]
    np.testing.assert_allclose(data[0,i],ref[key]["centered_correlation"],atol=1e-12,rtol=0)
    out[key]=dict(registered=data[0,i],full_volume=measure(x[i],y[i],np.arange(256**3)),
                  shifted_count=len(v),negative=int((v<0).sum()),below_registered=int((v<data[0,i]).sum()),
                  quantiles_05_50_95=np.quantile(v,[.05,.5,.95]).tolist())
np.savetxt("translations.tsv",np.column_stack((offsets,data)),fmt=["%d"]*3+["%.16e"]*2,
           delimiter="\t",header="dx\tdy\tdz\tdelta_r\tvelocity_r")
print(json.dumps(out,indent=2,allow_nan=False))
