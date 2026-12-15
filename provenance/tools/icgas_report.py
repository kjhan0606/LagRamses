"""Compare velocity bends with and without the actual restoring beam."""
from pathlib import Path
import sys
import numpy as np
from lvhis_na import read,save

def main(runs):
    details = []
    seen = set()
    for folder in runs:
        data = read(folder/'response.csv')
        checks = read(folder/'checks.csv')
        assert len(data)==96 and len(checks)==24
        assert max(abs(float(c[k])) for c in checks for k in ('angular_error','mass_error'))<1e-11
        assert min(float(c['min_fraction']) for c in checks)>0
        lookup = {}
        for row in data:
            x = np.array([float(row[f'p{k}']) for k in range(11)])
            np.testing.assert_allclose(x.mean(),float(row['mean_kms']),atol=1e-12)
            if row['modes']=='even':
                np.testing.assert_allclose(x,0,atol=1e-9)
            else:
                lookup[row['law'],int(row['myr']),int(row['mid']),row['beam']] = x
        assert len(lookup)==48
        info = {k:data[0][k] for k in ('origin','ml','spacing','pattern','reservoir')}
        assert all(all(r[k]==v for k,v in info.items()) for r in data)
        key = tuple(info.values())
        assert key not in seen
        seen.add(key)
        for mid in (168,184):
            for t in range(10,61,10):
                for beam in ('intrinsic','LVHIS'):
                    q,h = [lookup[law,t,mid,beam] for law in 'qh']
                    d = q-h
                    details.append(dict(run=folder.name,**info,mid=mid,myr=t,beam=beam,
                                        q=q.mean(),halo=h.mean(),gap=d.mean(),
                                        rms=np.mean(d**2)**.5,positive=int((d>0).sum())))
    save('gaps.csv',details)
    summary = []
    for mid in (168,184):
        for t in range(10,61,10):
            for name in ('intrinsic','LVHIS'):
                for test in ('base','all'):
                    x = [r for r in details if r['mid']==mid and r['myr']==t and r['beam']==name
                         and (test=='all' or (r['spacing'],r['pattern'],r['reservoir'])==('4','10','0'))]
                    assert len(x)==(len(runs) if test=='all' else 4)
                    q,h,d = [np.array([r[k] for r in x]) for k in ('q','halo','gap')]
                    # A positive margin means separated intervals for a scalar score.
                    margin = max(q.min()-h.max(),h.min()-q.max())
                    summary.append(dict(test=test,mid=mid,myr=t,beam=name,count=len(x),
                                        gap_min=d.min(),gap_max=d.max(),positive=int((d>0).sum()),
                                        q_min=q.min(),q_max=q.max(),h_min=h.min(),h_max=h.max(),margin=margin))
    save('summary.csv',summary)
    for s in summary:
        if s['test']=='all' and s['beam']=='LVHIS':
            print(s['mid'],s['myr'],s['gap_min'],s['gap_max'],s['positive'],s['margin'])

if __name__=='__main__':
    main(list(map(Path,sys.argv[1:])))
