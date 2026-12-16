"""Remove the log-radius trend and test transfer to untrained NFW offsets."""
import csv
import json
from pathlib import Path
import sys
import numpy as np
from scipy.linalg import null_space
from ddshape import bases
from ddmock import simulations, classify, KPC, NODES
from ngc2403_external_halo import dm_v2

ANCHORS = ('sparc_m_l_0p5','zhang_photometry')
HEIGHTS = (.2,.65)


def extend(cases):
    archive = json.loads(Path('profile.json').read_text())
    groups = json.loads(Path('halo.json').read_text())['observations']['SPARC']['anchors']
    for s in archive['settings']:
        key = s['height_kpc'],s['box_kpc'],s['mesh']
        if key[1:]!=(64,1024):
            continue
        for label in ANCHORS:
            for a in groups[label]:
                dm = dm_v2(KPC*NODES,a['dmo_m200c_msun'],a['r200c_kpc'],a['c200c'])
                model = np.square(s['baryon_kms'])+dm
                m,c = a['stellar_offset_dex'],a['concentration_offset_dex']
                if m==c==0:
                    np.testing.assert_allclose(model,cases[key][label],rtol=1e-12)
                else:
                    cases[key][label,m,c] = model
        assert len(cases[key])==19


def features(w):
    rem = bases(w)['remaining']
    x = np.log10(NODES[2:9])
    x -= x.mean()
    slope = rem.T@rem@x
    weight = .5*slope/(slope@x)
    rest = null_space((rem@x)[None,:]).T@rem
    np.testing.assert_allclose(rest@x,0,atol=1e-12)
    np.testing.assert_allclose(weight@x,.5)
    assert np.linalg.matrix_rank(np.vstack([weight,rest]))==4
    quadratic = rest.T@rest@(x*x)
    quadratic /= np.linalg.norm(quadratic)
    return dict(remaining=rem,slope=weight[None,:],no_slope=rest,
                quadratic=quadratic[None,:],trend=np.vstack([weight,quadratic]))


def run(folder):
    rows,slopes = [],[]
    for half,block,w,data in simulations(folder,extend):
        for kind,b in features(w).items():
            z = {k:v[:,0]@b.T for k,v in data.items()}
            if kind=='slope':
                for (h,name,side),v in z.items():
                    label,m,c = name if isinstance(name,tuple) else (name,0,0)
                    slopes.append([half,block,side,h,label,m,c,v.mean(),v.std()])
            for train,test in [('low','high'),('high','low')]:
                for h in HEIGHTS:
                    for label in ANCHORS:
                        for mode in ('nominal','pooled'):
                            heights = HEIGHTS if mode=='pooled' else [h]
                            labels = ANCHORS if mode=='pooled' else [label]
                            q = np.concatenate([z[t,'qumond',train] for t in heights])
                            n = np.concatenate([z[t,l,train] for t in heights for l in labels])
                            for m in (-.15,0,.15):
                                for c in (-.11,0,.11):
                                    key = label if m==c==0 else (label,m,c)
                                    rates = classify(q,n,z[h,'qumond',test],z[h,key,test])
                                    rows.append([half,block,train,test,h,label,mode,kind,m,c,*rates])
    assert len(rows)==4320
    with open('previous.csv') as f:
        old = [r[:6]+r[9:] for r in list(csv.reader(f))[1:] if r[6:9]==['NA','remaining','fixed']]
    replay = [[str(x) for x in r[:6]+r[10:]] for r in rows if r[6:10]==['nominal','remaining',0,0]]
    assert len(replay)==48 and replay==old
    summary = []
    for mode in ('nominal','pooled'):
        for kind in features(w):
            for status in ('central','mass','concentration','both'):
                a = np.array([r[10:] for r in rows if r[6:8]==[mode,kind] and
                              (r[8]!=0)==(status in ('mass','both')) and
                              (r[9]!=0)==(status in ('concentration','both'))])
                recovery = np.minimum(a[:,0],a[:,2])
                summary.append([mode,kind,status,len(a),int(a[:,4].sum()),recovery.min(),
                                np.median(recovery),recovery.max(),a[:,[1,3]].max()])
    for file,header,values in [
        ('cases','half block train test height anchor mode feature stellar_offset concentration_offset Q_correct Q_wrong N_correct N_wrong pass',rows),
        ('slopes','half block wing height model stellar_offset concentration_offset mean sd',slopes),
        ('summary','mode feature offset n pass min_recovery median_recovery max_recovery max_wrong',summary)]:
        with open(file+'.csv','w') as f:
            out = csv.writer(f,lineterminator='\n')
            out.writerow(header.split())
            out.writerows(values)


if __name__=='__main__':
    run(Path(sys.argv[1]))
