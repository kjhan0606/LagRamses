"""Change only the halo library while holding C1 calibration and injections fixed."""
import csv
import sys
from pathlib import Path
import numpy as np
from scipy.spatial.distance import cdist


def features(c):
    assert np.min(c)>0 and np.isfinite(c).all()
    z = 2*np.log10(c)
    return np.concatenate([z.mean(-1,keepdims=True), (z@axis)[...,None],
                           -.5*np.diff(z,n=2,axis=-1)],axis=-1)


def predict(x,ref,L):
    def white(v):
        return np.linalg.solve(L,v.reshape(-1,L.shape[0]).T).T
    y = white(x)
    return np.stack([cdist(y,white(block)).min(1) for block in
                     (ref[:,0],ref[:,1:])],axis=1)


def save(name,rows):
    with (out/name).open('x',newline='') as f:
        w = csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


src,prior,out = map(Path,sys.argv[1:4])
held = len(sys.argv)==7 and sys.argv[5]=='--held'
assert held or sys.argv[5:] in ([],['--joint'],['--midpoints'])
midpoints = held or sys.argv[5:]==['--midpoints']
joint = bool(sys.argv[5:])
out.mkdir()
with prior.open() as f:
    old = list(csv.DictReader(f))
assert len(old)==4608
axis = np.arange(6)-2.5
axis /= axis@axis
assert np.linalg.matrix_rank(features(10**np.eye(6)))==6
sets = dict(bend=[2,3,4,5],shape=[1,2,3,4,5],full=list(range(6)),trend=[0,1])
if joint:
    sets.update(m3=list(range(6,18)),bend_m3=list(range(2,18)),full_m3=list(range(18)))


def extract(a):
    first = features(a[...,1])
    if not joint:
        return first
    third = a[...,3:5].reshape(*first.shape[:-1],12)
    return np.concatenate([first,third],axis=-1)


width = 18 if joint else 6
names = ['q','sphere','one','four']
ages = (35,85)
grid = [f'a{a}_s{s}' for a in (-30,15,60,105) for s in (-30,0,30)]
paired = {}
if held:
    with np.load(sys.argv[6]) as h:
        assert list(h['names']) in (['q','sphere','two','twist'], names+['two']+grid)
        assert list(h['ages'])==[32.5,87.5]
        ages = tuple(h['ages'])
        injections = {k:h[k] for k in h.files if k.endswith('_trials')}
        assert len(injections)==4 and len(h.files)==6
        test_names = list(h['names'])
else:
    test_names = names
libraries = dict(base=[0,1,2],expanded=[0,1,2,3],swap=[0,1,3])
if midpoints:
    libraries.update(mid_base=[0,1,2],mid_expanded=[0,1,2,3])
folds = []
with np.load(src) as z:
    assert list(z['names'])==names and list(z['ages'])==[35,60,85]
    for tag in ('NA','R'):
        raw = np.stack([z[f'{tag}_{k}_ref'] for k in (0,9)])
        ref = extract(raw)
        if midpoints:
            # Interpolate velocity coefficients before taking logarithms.
            dense = np.concatenate([ref,extract((raw[:,:,1:]+raw[:,:,:-1])*.5)],axis=2)
            assert dense.shape==(2,4,23,width)
        obs = extract(np.stack([z[f'{tag}_{k}_trials'] for k in (0,9)]))
        assert ref.shape==(2,4,12,width) and obs.shape==(2,4,3,144,width)
        trials = obs[:,:,[0,2]]
        if held:
            trials = extract(np.stack([injections[f'{tag}_{k}_trials'] for k in (0,9)]))
            assert trials.shape==(2,len(test_names),2,144,width)
        for fold in range(4):
            test = np.arange(144)//36==fold
            cal = obs[:,:3,1][:,:,~test]
            e = (cal-cal.mean(2,keepdims=True)).reshape(-1,width)
            C = e.T@e/(6*107)
            C = .9*C+.1*np.diag(np.diag(C))
            x = trials[:,:,:,test].reshape(-1,width)
            for label,use in sets.items():
                L = np.linalg.cholesky(C[np.ix_(use,use)])
                dc = predict(cal[...,use],ref[:,:3][...,use],L).reshape(2,3,108,2)
                lim = np.sort(dc,axis=2)[:,:,103]
                th = np.array([lim[:,0,0].max(),lim[:,1:,1].max()])
                for lib,indices in libraries.items():
                    templates = dense if lib.startswith('mid_') else ref
                    d = predict(x[:,use],templates[:,indices][...,use],L).reshape(2,len(test_names),2,36,2)
                    assert np.isfinite(d).all()
                    ok = d<=th
                    # 0 neither, 1 q only, 2 halo only, 3 both.
                    state = ok[...,0].astype(int)+2*ok[...,1]
                    if lib=='base':
                        orig,dist = state,d
                    elif lib.startswith('mid_'):
                        reference = dist if lib=='mid_base' else expanded_dist
                        assert (d<=reference+1e-10).all()
                        assert ((d<=th) | (reference>th)).all()
                    else:
                        np.testing.assert_array_equal(d[...,0],dist[...,0])
                    if lib=='expanded':
                        expanded_dist = d
                        assert (d[...,1]<=dist[...,1]+1e-12).all()
                        assert np.isin(state-orig,[0,2]).all()
                    if len(test_names)>4 and lib=='mid_expanded':
                        for j,age in enumerate(ages):
                            for i,name in enumerate(test_names):
                                paired.setdefault((label,age,name),[]).append(state[:,i,j].ravel())
                    for c,i,j in np.ndindex(2,len(test_names),2):
                        key = dict(tag=tag,centre=(0,9)[c],fold=fold,source=test_names[i],age=ages[j])
                        a,b = state[c,i,j],orig[c,i,j]
                        if lib.startswith('mid_'):
                            q,h = (reference[c,i,j]<=th).T
                            b = q.astype(int)+2*h
                        counts = np.bincount(a,minlength=4)
                        folds.append(dict(**key,metric=label,library=lib,correct=counts[1+int(i!=0)],
                                          wrong=counts[2-int(i!=0)],both=counts[3],neither=counts[0],
                                          q_to_both=sum((b==1)&(a==3)),neither_to_halo=sum((b==0)&(a==2))))
                        if not held and label=='bend' and lib=='base':
                            start = (((int(tag=='R')*4+fold)*2+c)*4+i)*72+j*36
                            block = old[start:start+36]
                            assert all(all(str(v)==r[k] for k,v in key.items()) for r in block)
                            np.testing.assert_allclose(d[c,i,j],[[float(r['dq']),float(r['dh'])] for r in block],atol=1e-9,rtol=0)
                            np.testing.assert_array_equal(a,[int(r['q'])+2*int(r['halo']) for r in block])
with Path(sys.argv[4]).open() as f:
    baseline = {(r['metric'],int(r['age']),r['source']):r for r in csv.DictReader(f)}
summary = []
for label in sets:
    for age in ages:
        for source in test_names:
            for lib in libraries:
                sub = [r for r in folds if (r['metric'],r['age'],r['source'],r['library'])==(label,age,source,lib)]
                count = {k:sum(r[k] for r in sub) for k in ('correct','wrong','both','neither')}
                assert len(sub)==16 and sum(count.values())==576
                if not held and lib=='base' and 'm3' not in label:
                    assert all(int(baseline[label,age,source][k])==v for k,v in count.items())
                row = dict(metric=label,age=age,source=source,library=lib,**count,
                           q_to_both=sum(r['q_to_both'] for r in sub),
                           neither_to_halo=sum(r['neither_to_halo'] for r in sub),
                           passed=int(count['correct']>=461 and count['wrong']<=28))
                summary.append(row)
                if held and label=='full_m3' and lib=='mid_expanded':
                    print(age,source,lib,*count.values())
                elif not held and label=='full' and age==85:
                    print(source,lib,*count.values(),row['q_to_both'],row['neither_to_halo'])
save('summary.csv',summary)
save('folds.csv',folds)
if paired:
    contrasts = []
    for label in sets:
        for age in ages:
            for angle in (-30,15,60,105):
                for step in (-30,30):
                    fixed = np.concatenate(paired[label,age,f'a{angle}_s0'])
                    twisted = np.concatenate(paired[label,age,f'a{angle}_s{step}'])
                    assert fixed.shape==twisted.shape==(576,)
                    transitions = np.bincount(4*fixed+twisted,minlength=16).reshape(4,4)
                    assert transitions.sum()==576
                    row = dict(metric=label,age=age,angle=angle,step=step,
                               gained=sum((fixed!=2)&(twisted==2)),
                               lost=sum((fixed==2)&(twisted!=2)))
                    assert row['gained']-row['lost']==sum(twisted==2)-sum(fixed==2)
                    for i,j in np.ndindex(4,4):
                        row[f'n{i}{j}'] = transitions[i,j]
                    contrasts.append(row)
    save('paired.csv',contrasts)
for label in sets:
    print(label,[sum(r['passed'] for r in summary if r['metric']==label and r['library']==lib) for lib in libraries])
