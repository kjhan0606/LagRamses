"""Transfer the DDO 154 projected-slope rule between radial stellar profiles."""
import csv
from pathlib import Path
import sys

import numpy as np
from ddflarenoise import read, run, write, CAPS, NODES, KPC, classify

TAG = 'zhang_photometry'


def main(folder):
    fields = [x for x in read('fields') if x['mesh']=='1024']
    models = read('radial')
    output = []
    extra = {}
    for label in ('sparc','broken'):
        np.testing.assert_allclose([float(x['radius_kpc']) for x in fields],NODES*KPC)
        q = np.array([float(x['Q_'+label]) for x in fields])
        b = np.array([float(x['B_'+label]) for x in fields])
        extra[label,0] = q*q
        for cap in CAPS:
            sub = [x for x in models if x['profile']==label and float(x['cap'])==cap]
            np.testing.assert_allclose([float(x['qumond_kms']) for x in sub],q,rtol=1e-12)
            np.testing.assert_allclose([float(x['radius_kpc']) for x in sub],NODES*KPC)
            halo = np.array([float(x['model_kms']) for x in sub])**2-b*b
            assert np.all(halo>0) and np.all(np.diff(NODES*halo)>0)
            extra[label,cap] = halo+b*b

    def collect(window,block,data):
        for cap in CAPS:
            for i,image in enumerate(('natural','robust')):
                for train,test in [('low','high'),('high','low')]:
                    def sample(label,side):
                        return [data[TAG,'flare',(label,c),side][:,i] for c in (0,cap)]
                    for a in ('sparc','broken'):
                        for b in ('sparc','broken'):
                            rates = classify(*sample(a,train),*sample(b,test))
                            output.append([window,block,cap,image,train,test,a,b,*rates])

    previous = run(folder,read('speeds'),collect,{(TAG,'flare'):extra})
    with open('control.csv') as f:
        assert list(csv.reader(f))[1:]==[list(map(str,r[:2]+r[3:])) for r in previous if r[2]=='refit']
    assert len(output)==480
    write('cases','window block cap image train test source target Q_correct Q_wrong H_correct H_wrong pass',output)
    totals = []
    for cap in CAPS:
        for image in ('natural','robust'):
            rows = [r for r in output if r[2:4]==[cap,image]]
            for a in ('sparc','broken'):
                for b in ('sparc','broken'):
                    pairs = [r for r in rows if r[6:8]==[a,b]]
                    assert len(pairs)==12
                    totals.append([cap,image,a,b,sum(r[-1] for r in pairs),
                                   sum(max(r[9],r[11])>.05 for r in pairs),
                                   *np.mean([r[8:12] for r in pairs],axis=0)])
    write('summary','cap image source target pass_of12 wrong_over_limit mean_Q_correct mean_Q_wrong mean_H_correct mean_H_wrong',totals)


if __name__=='__main__':
    assert __debug__
    main(Path(sys.argv[1]))
