"""Probe transfer from a cusp to cored halos on the DDO 154 sky grid."""
import csv
import json
from pathlib import Path
import sys
import numpy as np
from ddmock import simulations, classify, KPC, NODES
from ddslope import features, ANCHORS, HEIGHTS
from rar_halo_core import light

GRID = [(1,0),(1,.5),(1,1),(2,1),(3,1),(4,1)]


def extend(cases):
    rc = 1.75*light()['DDO154']
    r = KPC*NODES
    halos = json.loads(Path('halo.json').read_text())['observations']['SPARC']['anchors']
    for s in json.loads(Path('profile.json').read_text())['settings']:
        key = s['height_kpc'],s['box_kpc'],s['mesh']
        if key[1:]!=(64,1024):
            continue
        b = np.square(s['baryon_kms'])
        for label in ANCHORS:
            a, = [p for p in halos[label] if p['stellar_offset_dex']==p['concentration_offset_dex']==0]
            rv = a['r200c_kpc']
            dark = cases[key][label]-b
            for scale,n in GRID:
                f = (np.tanh(r/(rc*scale))/np.tanh(rv/(rc*scale)))**n
                assert np.all((f>0)&(f<=1)) and np.all(np.diff(r*dark*f)>0)
                if n==0:
                    np.testing.assert_allclose(b+dark*f,cases[key][label])
                else:
                    cases[key][label,scale,n] = b+dark*f


def run(folder):
    rows = []
    for half,block,w,data in simulations(folder,extend):
        projections = features(w)
        projections['full'] = np.eye(7)
        for kind in ('slope','no_slope','remaining','full'):
            z = {key:raw[:,0]@projections[kind].T for key,raw in data.items()}
            for train,test in [('low','high'),('high','low')]:
                for h in HEIGHTS:
                    for label in ANCHORS:
                        q,qt = z[h,'qumond',train],z[h,'qumond',test]
                        for scale,n in GRID:
                            core = (label,scale,n) if n else label
                            nt = z[h,core,test]
                            for mode,model in [('cusp',label),('matched',core)]:
                                rates = classify(q,z[h,model,train],qt,nt)
                                gap = qt.mean()-nt.mean() if kind=='slope' else ''
                                rows.append([half,block,train,test,h,label,kind,scale,n,mode,gap,*rates])
    assert len(rows)==2304
    with open('previous.csv') as f:
        old = [r[:6]+r[10:] for r in list(csv.reader(f))[1:] if r[6:10]==['nominal','slope','0','0']]
    replay = [[str(x) for x in r[:6]+r[11:]] for r in rows if r[6:10]==['slope',1,0,'cusp']]
    assert len(replay)==48 and replay==old
    summary = []
    for kind in ('slope','no_slope','remaining','full'):
        for scale,n in GRID:
            for mode in ('cusp','matched'):
                group = [r for r in rows if r[6:10]==[kind,scale,n,mode]]
                a = np.array([r[11:] for r in group])
                assert a.shape==(48,5)
                gaps = [r[10] for r in group]
                power = np.minimum(a[:,0],a[:,2])
                summary.append([kind,scale,n,mode,int(a[:,4].sum()),np.median(power),
                                np.max(a[:,1]),np.max(a[:,3]),min(gaps),max(gaps)])
    for name,header,values in [
        ('cases','half block train test height anchor feature scale exponent rule slope_gap Q_correct Q_wrong H_correct H_wrong pass',rows),
        ('summary','feature scale exponent rule pass median_recovery max_Q_wrong max_H_wrong min_slope_gap max_slope_gap',summary)]:
        with open(name+'.csv','w') as f:
            out = csv.writer(f,lineterminator='\n')
            out.writerow(header.split())
            out.writerows(values)


if __name__=='__main__':
    run(Path(sys.argv[1]))
