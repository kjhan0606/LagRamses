"""Pair only common locations at a common physical aperture and epoch."""
import json
from pathlib import Path
import numpy as np

def load(branch):
    folder=Path(branch)
    meta=json.loads((folder/'summary.json').read_text())
    t=np.loadtxt(folder/'sites.tsv',ndmin=2)
    assert t.shape[1]==13 and np.isfinite(t).all()
    rows={tuple(v[:4]):v[5:] for v in t}
    assert len(rows)==len(t)
    for k,row in rows.items():
        assert k[3] in (8,16) and all(x in range(-48,49,16) for x in k[:3])
        assert row[1]<=row[2]<=row[3]
        np.testing.assert_allclose(row[1:4].mean(),row[4],atol=1e-12)
    for R in (8,16):
        assert sum(k[3]==R for k in rows)==meta[str(R)]['n']
    return meta,rows

def compare(lm,l,qm,q):
    assert (lm['mode'],qm['mode'])==('early','qzoom')
    np.testing.assert_allclose([lm['aexp'],qm['aexp']],.01007596192292711,rtol=1e-10,atol=0)
    np.testing.assert_allclose(lm['dx'],qm['dx'],rtol=1e-9,atol=0)
    report=dict(a=lm['aexp'],H_l=lm['H'],H_q=qm['H'])
    paired=[]
    for R in (8,16):
        keys=sorted(k for k in l.keys()&q.keys() if k[3]==R)
        if not keys:raise ValueError('no shared locations')
        a,b=(np.stack([t[k] for k in keys]) for t in (l,q))
        # first 5 columns are normalized by the respective expansion rate
        def measure(v,H):
            return dict(median=np.median(v,axis=0).tolist(),
                        inward=int(sum(v[:,0]<0)),any_axis=int(sum(v[:,1]<0)),
                        all_axes=int(sum(v[:,3]<0)),median_rate_kms_kpc=float(np.median(v[:,0]*H)))
        report[str(R)]=dict(radius_kpc=R*lm['dx'],common=len(keys),excluded=343-len(keys),
             lcdm=measure(a,lm['H']),qumond=measure(b,qm['H']),
             median_q_minus_l=np.median(b-a,axis=0).tolist(),
             joint_inward=int(sum((a[:,0]<0)&(b[:,0]<0))))
        paired.append(np.column_stack([np.array(keys),a,b]))
    return report,np.vstack(paired)

if __name__=='__main__':
    report,table=compare(*load('l'),*load('q'))
    names='rate eig1 eig2 eig3 trace_over_3 inward_kms rotation_fraction contraction_fraction'.split()
    np.savetxt('paired.tsv',table,delimiter='\t',header='x y z R '+' '.join(m+'_'+k for m in 'lq' for k in names))
    print(json.dumps(report,indent=2,allow_nan=False))
