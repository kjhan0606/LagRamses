"""Classify NGC 1744 mock coefficients at omitted halo orientations and amplitudes."""
from pathlib import Path
import sys
import numpy as np
from scipy.special import logsumexp
from ngc1744_histories import R,read,save
from ngc1744_omitted import encode,margin

N = 4096
RATES = (0.,5.,10.)
CASES = 'ABCD'


def templates(base,C):
    by = {}
    for folder in ('ngc1744_inertial_1759139','ngc1744_offset_1759196','ngc1744_memory_1759145'):
        q = folder.startswith('ngc1744_memory')
        for r in read(base/folder/'products'/('qumond.csv' if q else 'rings.csv')):
            if int(r['resolution'])!=96:
                continue
            if not q and float(r['contrast'])==0:
                continue
            key = (r['case'],) if q else (r['case'],float(r['omega']),float(r['contrast']),float(r['angle']))
            by.setdefault(key,[]).append([float(r[k]) for k in ('r','live1','live3c','live3s')])
    assert len(by)==4+288+192
    def get(k):
        a = np.asarray(by[k])
        np.testing.assert_array_equal(a[:,0],R)
        return encode(a[:,1:],C)
    def halo(amplitudes,offset):
        return np.array([[[get((c,w,a,i*22.5+offset)) for a in amplitudes for i in range(8)]
                          for w in RATES] for c in CASES])
    return np.array([get((c,)) for c in CASES]),halo((.1,.2,.3),0.),halo((.15,.25),11.25)


def scores(y,q,h):
    # Equal total weights per law, then equal weights per stellar case,
    # orientation, contrast and (if unknown) rate. No velocity fitting.
    def likelihood(z,lib):
        return z@lib.T-.5*np.sum(lib*lib,axis=1)
    def pool(a):
        return logsumexp(a,axis=-1)-np.log(a.shape[-1])
    assert q.shape==(3,16) and h.shape==(3,72,16)
    lib = np.vstack([q,h.reshape(-1,16)])
    p = likelihood(y[:,:12],lib[:,:12])
    b = likelihood(y[:,12:],lib[:,12:])
    out = []
    for mat in (p,p+b):
        qlog = pool(mat[:,:3])
        hlog = pool(mat[:,3:].reshape(len(y),3,72))
        out.append(qlog[:,None]-np.column_stack([hlog,pool(hlog)]))
    out = np.stack(out,axis=-1)
    np.testing.assert_allclose(out[:3,3,1],margin(y[:3],q,h.reshape(-1,16)),atol=1.e-10)
    return out>0


def run(base,out):
    out.mkdir()
    rows,summary = [],[]
    for rho in (0.,np.exp(-1.)):
        C = rho**np.abs(np.subtract.outer(np.arange(6),np.arange(6)))
        q,h,test = templates(base,C)
        for sigma in (.005,.01,.02):
            rng = np.random.default_rng(1759196)
            # Axes: case, injected rate, shape, candidate family, statistic.
            ok = np.zeros((4,3,16,4,2),dtype=float)
            qok = np.zeros((4,4,2),dtype=float)
            for i,c in enumerate(CASES):
                keep = np.arange(4)!=i
                qlib = q[keep]/sigma
                hlib = h[keep].transpose(1,0,2,3).reshape(3,72,16)/sigma
                for j,target in enumerate(np.vstack([q[i],test[i].reshape(-1,16)])):
                    y = target/sigma+rng.standard_normal((N,16))
                    result = scores(y,qlib,hlib)
                    if j==0:
                        qok[i] = result.mean(axis=0)
                        rate,amp,ang = 'q','',''
                    else:
                        result = ~result
                        k,l = divmod(j-1,16)
                        ok[i,k,l] = result.mean(axis=0)
                        rate,amp,ang = RATES[k],(.15,.25)[l//8],(l%8)*22.5+11.25
                    for col,choice in enumerate((*RATES,'mixture')):
                        a,b = result[:,col].T
                        rows.append(dict(rho=rho,sigma=sigma,case=c,true_rate=rate,contrast=amp,
                                         angle=ang,assumed=choice,n=N,third=int(a.sum()),joint=int(b.sum()),
                                         fixed=int((~a&b).sum()),lost=int((a&~b).sum())))
            for policy in ('known','mixture','assume_static','assume_corotating'):
                collect = []
                for k,w in enumerate(RATES):
                    col = dict(known=k,mixture=3,assume_static=0,assume_corotating=2)[policy]
                    a = qok[:,col].mean(axis=0)
                    b = ok[:,k,:,col].mean(axis=(0,1))
                    worst = ok[:,k,:,col].mean(axis=0).min(axis=0)
                    collect.append([a,b,worst])
                for rate,values in zip((*RATES,'all'),collect+[np.mean(collect,axis=0)],strict=True):
                    a,b,worst = values
                    s,t = .5*(a+b)
                    summary.append(dict(rho=rho,sigma=sigma,policy=policy,rate=rate,
                                        third=s,joint=t,change=t-s,third_q=a[0],joint_q=a[1],
                                        third_h=b[0],joint_h=b[1],weakest_third_h=worst[0],
                                        weakest_joint_h=worst[1]))
    assert len(rows)==4704 and len(summary)==96
    save(out/'decisions.csv',rows)
    save(out/'summary.csv',summary)


if __name__=='__main__':
    run(*map(Path,sys.argv[1:]))
