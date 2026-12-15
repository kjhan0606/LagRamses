"""How much do C1 bends add at fixed NGC 1744 history? Mock velocities only."""
from pathlib import Path
import numpy as np
from ngc1744_histories import read, save, R, X, distances, measure

SRC = Path('provenance/results/ngc1744_oval_1758197/products')
VARIANTS = ('sphere','one','four','plus45','minus45','turn90')
HISTORIES = [(w,t) for w in (0,10,20) for t in range(10,181,10)]
D = -np.diff(np.eye(6),n=2,axis=0)


def library():
    groups = {}
    for row in read(SRC/'rings.csv'):
        assert row['grid']=='fine' and float(row['damping'])==.5
        if int(row['myr'])==0:
            continue
        key = row['case'],row['variant'],row['law'],int(row['pattern']),int(row['myr'])
        groups.setdefault(key,[]).append([float(row[k]) for k in ('r','live1','live3c','live3s')])
    assert len(groups)==4*6*2*54
    for key,rows in groups.items():
        data = np.array(rows)
        np.testing.assert_array_equal(data[:,0],R)
        assert np.isfinite(data).all() and data[:,1].min()>0
        groups[key] = data[:,1:]
    picks = {}
    for row in read(SRC/'selected.csv'):
        c,v = row['case'],row['variant']
        def history(l):
            return tuple(int(row[l+s]) for s in ('w','t'))
        q,h = history('q'),history('h')
        diff = measure(groups[c,v,'q',*q],groups[c,v,'h',*h],np.ones(6,bool))
        np.testing.assert_allclose(distances(diff),[float(row[s]) for s in ('shape','third')],rtol=1e-10)
        picks[c,v] = (q,h)
        for ht in HISTORIES:
            np.testing.assert_array_equal(groups[c,v,'q',*ht],groups[c,'sphere','q',*ht])
    assert len(picks)==24 and len({q for q,h in picks.values()})==1
    return groups,picks


def features(u):
    return np.log(u[:,0]), u[:,1:]/u[:,:1]


def covariance(rho):
    C = rho**np.abs(np.subtract.outer(np.arange(6),np.arange(6)))
    W = np.linalg.inv(C)
    P = W-W@X@np.linalg.solve(X.T@W@X,X.T@W)
    B = D.T@np.linalg.solve(D@C@D.T,D)
    np.testing.assert_allclose(B,P,atol=1e-12)
    np.testing.assert_allclose(D@X,0,atol=1e-14)
    return W,B


def score(q,h,W,B):
    z,u = features(q)
    y,v = features(h)
    delta = z-y
    third = np.sum((u-v)*(W@(u-v)))
    bends = delta@B@delta
    assert min(third,bends)>0
    return third,bends


def main():
    data,picks = library()
    rows,summary = [],[]
    for rho in (0.,np.exp(-1.)):
        W,B = covariance(rho)
        for c in 'ABCD':
            for v in VARIANTS:
                q,h = picks[c,v]
                for mode,qtime,htime in [('selected',q,h)]+[('paired',a,a) for a in HISTORIES]:
                    a,b = data[c,v,'q',*qtime],data[c,v,'h',*htime]
                    t,s = score(a,b,W,B)
                    # A multiplicative normalization and tilt applied to all
                    # harmonics of either template must not change this test.
                    alt = b*np.exp(X@np.array([.15,-.002]))[:,None]
                    np.testing.assert_allclose([t,s],score(a,alt,W,B),rtol=1.e-8,atol=1.e-14)
                    rows.append(dict(rho=rho,case=c,variant=v,mode=mode,qw=qtime[0],qt=qtime[1],
                                     hw=htime[0],ht=htime[1],third2=t,bend2=s,joint2=t+s,
                                     gain=np.sqrt(1+s/t),bend_fraction=s/(t+s)))
    assert len(rows)==2640
    save(Path('pairs.csv'),rows)
    # Nearest halo can change once the four bends are added.
    for rho in (0.,np.exp(-1.)):
        for c in 'ABCD':
            for mode,w,t in [('selected',*picks[c,'sphere'][0])]+[('paired',*a) for a in HISTORIES]:
                subset = [r for r in rows if (r['rho'],r['case'],r['mode'],r['qw'],r['qt'])==(rho,c,mode,w,t)]
                assert len(subset)==6
                closest = min(subset,key=lambda r:r['third2'])
                for ratio in (.5,1.,2.):
                    def joint(r):
                        return r['third2']+r['bend2']/ratio**2
                    winner = min(subset,key=joint)
                    d0,d1 = np.sqrt(closest['third2']),np.sqrt(joint(winner))
                    assert d1>=d0
                    summary.append(dict(rho=rho,case=c,mode=mode,w=w,t=t,noise_ratio=ratio,
                                        near3=closest['variant'],near_joint=winner['variant'],
                                        d3=d0,djoint=d1,gain=d1/d0))
    save(Path('nearest.csv'),summary)
    reports = []
    for rho in (0.,np.exp(-1.)):
        for ratio in (.5,1.,2.):
            for group in ('selected','paired_at_q','paired_all'):
                sub = [r for r in summary if r['rho']==rho and r['noise_ratio']==ratio and
                       (r['mode']=='selected' if group=='selected' else
                        r['mode']=='paired' and (group=='paired_all' or (r['w'],r['t'])==picks[r['case'],'sphere'][0]))]
                assert len(sub)==(216 if group=='paired_all' else 4)
                gain = [r['gain'] for r in sub]
                reports.append(dict(rho=rho,ratio=ratio,group=group,n=len(sub),minimum=min(gain),
                                    median=np.median(gain),maximum=max(gain),
                                    changed=sum(r['near3']!=r['near_joint'] for r in sub)))
    save(Path('summary.csv'),reports)


if __name__=='__main__':
    main()
