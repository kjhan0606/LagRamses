"""Compare matched and pooled classification for work-constrained DDO 154 fits."""
import csv
from pathlib import Path
import sys
import numpy as np
from ddmock import simulations, classify, KPC, NODES
from ddslope import features, ANCHORS, HEIGHTS

TAGS = (*ANCHORS,'KINGFISH')
CAPS = (.01,.03,.05,.1,.2)


def extend(cases):
    with open('residuals.csv') as f:
        source = list(csv.DictReader(f))
    for h in HEIGHTS:
        grid = cases[h,64,1024]
        for tag in TAGS:
            for cap in CAPS:
                rows = [x for x in source if float(x['height'])==h and x['anchor']==tag
                        and float(x['cap'])==cap]
                r,q,v = np.array([[float(x[k]) for k in ('radius_kpc','qumond_kms','model_kms')]
                                  for x in rows]).T
                np.testing.assert_allclose(r,KPC*NODES,rtol=1e-13)
                if tag==TAGS[0]:
                    np.testing.assert_allclose(q**2,grid['qumond'],rtol=1e-9)
                if cap==CAPS[0]:
                    grid[tag,0] = q**2
                np.testing.assert_array_equal(q**2,grid[tag,0])
                grid[tag,cap] = v**2


def write(name,header,rows):
    with open(name+'.csv','w') as f:
        out = csv.writer(f,lineterminator='\n')
        out.writerow(header.split())
        out.writerows(rows)


def run(folder):
    rows,control = [],[]
    for half,block,w,data in simulations(folder,extend):
        p = features(w)['slope']
        for kind,proj in [('slope',p),('level_slope',np.vstack([np.ones(7)/7,p])),('full',np.eye(7))]:
            z = {key:raw[:,0]@proj.T for key,raw in data.items()}
            for train,test in [('low','high'),('high','low')]:
                if kind=='slope':
                    for h in HEIGHTS:
                        for anchor in ANCHORS:
                            rates = classify(*(z[h,k,s] for s in (train,test) for k in ('qumond',anchor)))
                            control.append([str(x) for x in [half,block,train,test,h,anchor,*rates]])
                pool = {k:np.concatenate([z[h,(tag,k),train] for h in HEIGHTS for tag in TAGS])
                        for k in (0,*CAPS)}
                for cap in CAPS:
                    for h in HEIGHTS:
                        for tag in TAGS:
                            for method in ('matched','pooled'):
                                teach = [pool[k] if method=='pooled' else z[h,(tag,k),train]
                                         for k in (0,cap)]
                                rates = classify(*teach,z[h,(tag,0),test],z[h,(tag,cap),test])
                                rows.append([half,block,train,test,h,tag,kind,method,cap,*rates])
    with open('previous.csv') as f:
        old = [r[:6]+r[10:] for r in list(csv.reader(f))[1:] if r[6:10]==['nominal','slope','0','0']]
    assert len(control)==48 and old==control and len(rows)==2160
    write('cases','half block train test height anchor feature training cap Q_correct Q_wrong H_correct H_wrong pass',rows)
    summary = []
    for key in sorted({tuple(row[6:9]) for row in rows}):
        a = np.array([row[9:] for row in rows if tuple(row[6:9])==key])
        assert a.shape==(72,5)
        power = np.minimum(a[:,0],a[:,2])
        summary.append([*key,int(a[:,4].sum()),np.median(power),power.max(),a[:,[1,3]].max()])
    write('summary','feature training cap pass median_recovery max_recovery max_error',summary)


if __name__=='__main__':
    run(Path(sys.argv[1]))
