"""Sensitivity of paired angular momentum amplitudes to sites and spatial blocks."""
import csv
import numpy as np

with open("evolution.csv") as f:
    rows = list(csv.DictReader(f))
with np.load("sites.npz",allow_pickle=False) as z:
    sites = z["points"]
    assert sites.shape==(8192,3) and np.all((sites>=0)&(sites<256))
    v = {key:z[key] for key in z.files if key!="points"}

def measure(row, case):
    def get(model):
        start,end = [v["_".join([row["shape"],row["scale"],case,model,t])] for t in ("initial","final")]
        return dict(initial=start,final=end,increment=end-start)[row["epoch"]]
    x = get(row["model"]) if row["model"]!="q-n" else get("q")-get("n")
    return np.linalg.norm(x,axis=1)

def ratio(a,b,mask):
    return np.sqrt(np.sum(b[mask]**2)/np.sum(a[mask]**2))

def region_stats(a,b,shift):
    label = (((sites+shift)%256)//128) @ [1,2,4]
    assert np.bincount(label).min()>500
    sub = [ratio(a,b,label==j) for j in range(8)]
    leave = [ratio(a,b,label!=j) for j in range(8)]
    return sub,leave

out = []
for row in rows:
    a,b = [measure(row,k) for k in ("full","cut")]
    assert min(a.min(),b.min())>0
    np.testing.assert_allclose([np.sqrt(np.mean(x*x)) for x in (a,b)],
                               [float(row[k+"_rms"]) for k in ("full","cut")],rtol=1e-12)
    mask = np.maximum(a,b)<=np.quantile(np.maximum(a,b),.99)
    each,remain = region_stats(a,b,0)
    offset,left = region_stats(a,b,64)
    item = {k:row[k] for k in ("shape","scale","epoch","model","rms_ratio")}
    item.update(trimmed_ratio=ratio(a,b,mask),median_pair=np.median(b/a),
                fraction_larger=np.mean(b>a),median_amplitudes=np.median(b)/np.median(a),
                octants_up=sum(x>1 for x in each),translated_up=sum(x>1 for x in offset),
                block_min=min(each+offset),block_max=max(each+offset),
                omit_min=min(remain+left),omit_max=max(remain+left))
    out.append(item)
    if row["epoch"]=="final" and row["model"] in ("q","q-n","l"):
        print(row["shape"],row["scale"],row["model"],*(f"{float(x):.5g}" for x in list(item.values())[4:]))
assert len(out)==66
with open("blocks.csv","x",newline="") as f:
    writer = csv.DictWriter(f,out[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(out)
