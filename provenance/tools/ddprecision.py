"""Propagate noisy ancillary estimates through the DDO 154 slope decision."""
import csv
from pathlib import Path
import sys
import numpy as np
from scipy.special import ndtr
from ddcappower import TAGS, CAPS, HEIGHTS, extend, write
from ddmock import simulations
from ddslope import features


def channel(x,width):
    # Rows are true templates, columns the reported nearest template.
    x = np.array(x)
    if width is None:
        return np.ones((len(x),1))
    if width==0:
        return np.eye(len(x))
    order = np.argsort(x)
    y = x[order]
    edges = np.r_[-np.inf,(y[:-1]+y[1:])/2,np.inf]
    probs = np.diff(ndtr((edges[None,:]-x[:,None])/width),axis=1)
    return probs[:,np.argsort(order)]


def channels():
    with open('masses.csv') as f:
        m = {row['anchor']:float(row['mstar']) for row in csv.DictReader(f)}
    scale = (4.04/3.7)**2
    np.testing.assert_allclose(m['zhang_photometry'],.835e7*scale,rtol=1e-10)
    mass = [m[tag] for tag in TAGS]
    out = {}
    rows = []
    for label,sigma in [('unknown',None),('exact',0),('quoted',.2e7*scale),('double',.4e7*scale)]:
        for height in (None,0,.05,.10,.20,.30):
            key = label,'unknown' if height is None else str(height)
            mat = np.kron(channel(HEIGHTS,height),channel(mass,sigma))
            np.testing.assert_allclose(mat.sum(1),1,atol=1e-14,rtol=0)
            assert np.min(mat)>=0 and np.min(mat.sum(0))>0
            out[key] = mat
            for i,j in np.ndindex(mat.shape):
                rows.append([*key,i,j,mat[i,j]])
    write('channels','mass height_sigma_kpc true_index reported_index probability',rows)
    return out


def ordered(draws):
    ids = np.repeat(np.arange(len(draws)),draws.shape[1])
    order = np.argsort(draws.ravel())
    return draws.ravel()[order],ids[order]


def quantile(sample,weights,p):
    values,ids = sample
    w = weights[ids]
    keep = w>0
    values,w = values[keep],w[keep]
    if np.all(w==w[0]):
        return np.quantile(values,p)
    mid = np.cumsum(w)-.5*w
    return np.interp(p*mid[-1]+(1-p)*mid[0],mid,values)


def rates(training,testing,mat):
    q,n = training
    means = np.array([q.mean(1),n.mean(1)])
    a,b = ordered(q),ordered(n)
    out = np.zeros((6,4))
    for weights in mat.T:
        mu,nu = means@(weights/weights.sum())
        sign = 1 if mu>nu else -1
        center = sign*(mu+nu)/2
        upper = max(center,sign*quantile(b,weights,.96 if sign>0 else .04))
        lower = min(center,sign*quantile(a,weights,.04 if sign>0 else .96))
        u,v = testing*sign
        r = np.stack([u>upper,u<lower,v<lower,v>upper],axis=1).mean(2)
        out += weights[:,None]*r
    return out


def run(folder):
    modes = {('unknown','unknown'):'pooled',('exact','unknown'):'mass_known',
             ('unknown','0'):'height_known',('exact','0'):'matched'}
    with open('control.csv') as f:
        old = {tuple(row[:9]):list(map(float,row[9:13])) for row in list(csv.reader(f))[1:] if row[6]=='slope'}
    assert len(old)==1440
    matrices = channels()
    rows = []
    discs = [(h,t) for h in HEIGHTS for t in TAGS]
    for half,block,w,data in simulations(folder,extend):
        p = features(w)['slope']
        projected = {k:(v[:,0]@p.T).ravel() for k,v in data.items()}
        for train,test in [('low','high'),('high','low')]:
            for cap in CAPS:
                a,b = [np.array([[projected[h,(tag,k),side] for h,tag in discs]
                                 for k in (0,cap)]) for side in (train,test)]
                for key,mat in matrices.items():
                    for (h,t),r in zip(discs,rates(a,b,mat),strict=True):
                        ids = [half,block,train,test,h,t]
                        if key in modes:
                            row = tuple(map(str,ids+['slope',modes[key],cap]))
                            np.testing.assert_array_equal(r,old.pop(row))
                        passed = int(min(r[0],r[2])>=.8 and max(r[1],r[3])<=.05)
                        rows.append([*ids,cap,*key,*r,passed])
    assert not old and len(rows)==8640
    write('cases','half block train test height anchor cap mass height_sigma_kpc Q_correct Q_wrong H_correct H_wrong pass',rows)
    summary = []
    for cap in CAPS:
        for key in matrices:
            subset = [row for row in rows if row[6:9]==[cap,*key]]
            a = np.array([x[9:] for x in subset])
            assert a.shape==(72,5)
            summary.append([cap,*key,int(a[:,4].sum()),np.median(np.minimum(a[:,0],a[:,2])),
                            int((a[:,[1,3]].max(1)>.05).sum()),
                            *[sum(r[-1] for r in subset if r[5]==tag) for tag in TAGS]])
    write('summary','cap mass height_sigma_kpc pass median_recovery error_fail sparc zhang kingfish',summary)


if __name__=='__main__':
    run(Path(sys.argv[1]))
