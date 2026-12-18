"""Summarize paired mock surveys without using the target velocities."""
import csv
import numpy as np

def decisions(s):
    # Equal model weights. The 0.90 threshold is descriptive, not calibrated.
    prob=np.exp(s-np.logaddexp.reduce(s,axis=-1,keepdims=True))
    np.testing.assert_allclose(prob.sum(axis=-1),1.,atol=1.e-10,rtol=0.)
    assert np.isfinite(s).all()
    win=s.argmax(axis=-1)
    return win,np.where(prob.max(axis=-1)>=.90,win,3)

rows=list(csv.DictReader(open('confusion.csv')))
scores=np.load('scores.npz')
assert len(scores.files)==12 and len(rows)==108
out=[]
for key in scores.files:
    p,omit=key.split('_omit_')
    prior=['constant_sfr_broad','broad_formed_mass'][int(p[1])]
    s=scores[key]
    assert s.shape==(3,3,768,3)
    win,strong=decisions(s)
    labels=['qumond','nfw','straight']
    for j,trend in enumerate(labels[:2]+['midpoint']):
        for k,truth in enumerate(labels):
            row,=[r for r in rows if (r['prior'],r['omit'],r['trend'],r['truth'])==(prior,omit,trend,truth)]
            np.testing.assert_array_equal(np.bincount(win[j,k],minlength=3),
                                          [int(row[x]) for x in ('q','nfw','straight')])
            assert int(row['forced_q'])==int((s[j,k,:,0]>s[j,k,:,1]).sum())
    for scenario,(i,j) in dict(original=(0,1),exchanged=(1,0),midpoint=(2,2),
                                q_line=(0,0),nfw_line=(1,1)).items():
        q=s[i,0]
        h=s[j,1]
        controls=sorted(set((i,j)))
        result=dict(prior=prior,omit=omit,scenario=scenario,
                    forced=((q[:,0]>q[:,1]).mean()+(h[:,1]>h[:,0]).mean())/2)
        for mode,a in [('best',win),('strong',strong)]:
            hit=((a[i,0]==0).mean()+(a[j,1]==1).mean())/2
            wrong=((a[i,0]==1).mean()+(a[j,1]==0).mean())/2
            neither=((a[i,0]>=2).mean()+(a[j,1]>=2).mean())/2
            np.testing.assert_allclose(hit+wrong+neither,1.,rtol=0,atol=1e-14)
            false=(a[controls,2]<2).mean()
            result.update({mode+'_correct':hit,mode+'_wrong_gravity':wrong,
                           mode+'_neither':neither,mode+'_false_on_straight':false})
        out.append(result)
assert len(out)==60
with open('decisions.csv','x') as f:
    w=csv.DictWriter(f,fieldnames=out[0].keys())
    w.writeheader()
    w.writerows(out)
