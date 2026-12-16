"""Test the information in DDO 154 bends conditional on the other shape modes."""
from pathlib import Path
import csv
import sys
import numpy as np
from scipy.linalg import null_space
from ddmock import simulations, classify, N


def bases(w):
    level = np.ones((1,7))/7
    np.testing.assert_allclose(w.sum(1),0,atol=1e-12)
    complement = null_space(np.vstack([level,w])).T
    shape = np.vstack([complement,w])
    assert shape.shape==(6,7) and np.linalg.matrix_rank(shape)==6
    np.testing.assert_allclose(shape.sum(1),0,atol=1e-12)
    np.testing.assert_allclose(complement@w.T,0,atol=1e-12)
    return dict(bends=w,remaining=complement,shape=shape,level=level,full=np.eye(7))


def run(folder):
    rows = []
    anchors = ('sparc_m_l_0p5','zhang_photometry')
    modes = {'NA':slice(0,1),'R':slice(1,2),'paired':slice(2)}
    shifts = ['fixed','height','anchor','both']
    for half,block,w,data in simulations(folder):
        for kind,basis in bases(w).items():
            z = {k:v@basis.T for k,v in data.items()}
            for train,test in [('low','high'),('high','low')]:
                for h,other in ((.2,.65),(.65,.2)):
                    for i,anchor in enumerate(anchors):
                        for mode,s in modes.items():
                            for shift in shifts:
                                ht = other if shift in ('height','both') else h
                                nt = anchors[1-i] if shift in ('anchor','both') else anchor
                                keys = [(h,'qumond',train),(h,anchor,train),
                                        (ht,'qumond',test),(ht,nt,test)]
                                rates = classify(*(z[k][:,s].reshape(N,-1) for k in keys))
                                rows.append([half,block,train,test,h,anchor,mode,kind,shift,*rates])
    assert len(rows)==2880
    with open('previous.csv') as f:
        old = list(csv.reader(f))[1:]
    replay = [[str(x) for x in r[:7]+r[9:]] for r in rows if r[7:9]==['bends','fixed']]
    assert len(replay)==144 and replay==old
    with open('cases.csv','w') as f:
        out = csv.writer(f,lineterminator='\n')
        out.writerow('half block train test height anchor mode feature shift Q_correct Q_wrong N_correct N_wrong pass'.split())
        out.writerows(rows)
    with open('summary.csv','w') as f:
        out = csv.writer(f,lineterminator='\n')
        out.writerow('mode shift feature pass min_recovery median_recovery max_recovery max_wrong'.split())
        for mode in modes:
            for shift in shifts:
                for kind in bases(w):
                    a = np.array([r[9:] for r in rows if r[6:9]==[mode,kind,shift]])
                    assert a.shape==(48,5)
                    score = np.minimum(a[:,0],a[:,2])
                    out.writerow([mode,shift,kind,int(a[:,4].sum()),score.min(),np.median(score),
                                  score.max(),a[:,[1,3]].max()])
                def rates(kind):
                    return np.array([r[9:] for r in rows if r[6:9]==[mode,kind,shift]])
                a,b = rates('shape'),rates('remaining')
                delta = np.minimum(a[:,0],a[:,2])-np.minimum(b[:,0],b[:,2])
                print(mode,shift,'adding bends, delta min/median/max and gained/lost passes',
                      delta.min(),np.median(delta),delta.max(),sum(a[:,4]>b[:,4]),sum(a[:,4]<b[:,4]))


if __name__=='__main__':
    run(Path(sys.argv[1]))
