"""Compare forces at identical positions on adding the next long-wave band."""
import json
from pathlib import Path
import numpy as np

f=np.load("forces.npz",allow_pickle=False)
source=json.loads(Path("source.json").read_text())
bands=(200,400,800,1600)
names=("q_increment","q_total","newton_total","lcdm")

def metrics(x,y):
    assert x.shape==y.shape and x.ndim==1 and np.isfinite([x,y]).all()
    assert np.linalg.norm(y)>0
    return dict(relative_l2=float(np.linalg.norm(y-x)/np.linalg.norm(y)),
                flips=int(np.sum(x*y<0)),zeros=int(np.sum((x==0)|(y==0))),
                rms=float(np.sqrt(np.mean(y*y))))

def inspect(store):
    prev=dict(q_increment=store['q_short'],q_total=store['q_short'],
              newton_total=store['newton_short'],lcdm=store['lcdm_short'])
    report=[]
    for b in bands:
        cur={k:store[f"{k}_{b}"] for k in names}
        np.testing.assert_array_equal(cur['q_total']-store[f'q_long_{b}'],cur['q_increment'])
        item={k:metrics(prev[k],cur[k]) for k in names}
        item['opposite_q_newton']=int(sum(cur['q_total']*cur['newton_total']<0))
        item['opposite_q_lcdm']=int(sum(cur['q_total']*cur['lcdm']<0))
        item['upper_mpc_h']=b
        item['count']=len(cur['q_total'])
        item['increment_rms_over_short']=float(np.linalg.norm(cur["q_increment"])/np.linalg.norm(store["q_short"]))
        report.append(item)
        prev=cur
    return report

cases=[]
fields=[]
for seed in range(8):
    sites=f[f"sites_{seed}"]
    assert sites.shape[1]==3 and np.all((sites>=0)&(sites<256))
    assert len(np.unique(sites,axis=0))==len(sites)
    suffix=f"_seed{seed}"
    store={k[:-len(suffix)]:f[k] for k in f.files if k.endswith(suffix)}
    assert all(v.shape==(len(sites),) for v in store.values())
    fields.append(store)
    rows=inspect(store)
    for row,old in zip(rows,source["cases"][seed],strict=True):
        assert row["count"]==old["sites"] and row["opposite_q_lcdm"]==old["opposite_lcdm"]
    cases.append(rows)
fine=inspect({k:f["fine_"+k] for k in fields[0]})
combined=inspect({k:np.concatenate([d[k] for d in fields]) for k in fields[0]})
for i,row in enumerate(combined):
    for k in names:
        a=[c[i][k]["relative_l2"] for c in cases]
        row[k]['seed_range']=[min(a),max(a)]
        row[k]['seed0_resolution_l2']=source['convergence'][f"{k}_{bands[i]}"]['relative_l2']
        row[k]['seed0_fine_band_l2']=fine[i][k]['relative_l2']
        assert row[k]['flips']==sum(c[i][k]['flips'] for c in cases)
    row['seed_increment_ratios']=[c[i]['increment_rms_over_short'] for c in cases]
print(json.dumps(dict(combined=combined,cases=cases,fine=fine),indent=2,allow_nan=False))
