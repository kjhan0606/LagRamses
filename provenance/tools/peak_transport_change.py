"""Compare initial flow with subsequent density changes at fixed comoving sites."""
import json
from pathlib import Path
import numpy as np

def compare(rq,rl,q,l,n):
    for v in (rq,rl,q,l,n):
        assert v.shape==rq.shape and np.isfinite(v).all()
    dq=q-n
    dl=n-l
    total=q-l
    np.testing.assert_allclose(dq+dl,total,atol=1e-15,rtol=1e-12)
    def classify(idx):
        if not np.any(idx):
            return dict(count=0)
        def count(v):
            return int(np.count_nonzero(v[idx]))
        def rms(v):
            return np.sqrt(np.mean(v[idx]**2))
        cross=2*np.mean(dq[idx]*dl[idx])
        np.testing.assert_allclose(rms(total)**2,rms(dq)**2+rms(dl)**2+cross,
                                   rtol=1.e-12,atol=1.e-24)
        return dict(count=int(idx.sum()),q_positive=count(q>0),l_positive=count(l>0),
                    n_positive=count(n>0),q_l_opposite=count(q*l<0),q_n_opposite=count(q*n<0),
                    q_vs_initial_opposite=count(q*rq<0),l_vs_initial_opposite=count(l*rl<0),
                    n_vs_initial_opposite=count(n*rq<0),
                    rms_q_minus_l=rms(total),rms_q_minus_n=rms(dq),rms_n_minus_l=rms(dl),
                    twice_cross=cross,median_q_minus_n=np.median(dq[idx]))
    segment=np.where((rq==0)|(rl==0),4,2*(rq<0).astype(int)+(rl<0).astype(int))
    out={key:classify(segment==j) for j,key in enumerate(('both_in','Q_in_L_out','Q_out_L_in','both_out','zero'))}
    assert sum(r['count'] for r in out.values())==len(q)
    out['all']=classify(np.ones(len(q),bool))
    return out

def test():
    q=np.array([1.,-1.,2.,-2.,0.])
    l=np.array([1.,1.,-1.,-1.,0.])
    r=compare(q,l,-q,l,q)
    assert r['zero']['count']==1 and r['all']['q_n_opposite']==4
    assert r['all']['n_vs_initial_opposite']==0 and r['both_in']['q_l_opposite']==1
    assert r['all']['q_vs_initial_opposite']==4 and r['all']['l_vs_initial_opposite']==0

if __name__=="__main__":
    test()
    rates=np.load("rates.npz",allow_pickle=False)
    changes=np.load("changes.npz",allow_pickle=False)
    baseline=json.loads(Path("initial.json").read_text())
    observed=json.loads(Path("final.json").read_text())
    result=dict(aexp=observed["aexp"])
    assert .020<=result["aexp"]<.021
    for group in ('q','l','random'):
        result[group]={}
        for band in ('full','short'):
            r=[rates[f'{group}_{band}_{k}_rate'] for k in 'ql']
            x=[changes[f'{group}_{band}_{k}'] for k in 'qln']
            row=compare(*r,*x)
            for key in ('both_in','Q_in_L_out','Q_out_L_in','both_out'):
                assert row[key]['count']==baseline[group][band][key]
            assert row['all']['q_l_opposite']==observed[group][band]['opposite_ql']
            for k in 'qln':
                assert row['all'][k+'_positive']==observed[group][band][k]['positive']
            result[group][band]=row
    print(json.dumps(result,indent=2,allow_nan=False))
