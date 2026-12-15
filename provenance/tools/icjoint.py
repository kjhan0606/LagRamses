"""Distinguish necessary unconstrained acceleration matches from the two physical prescriptions."""
from pathlib import Path
import sys
import numpy as np
from n13bounds import optimum
from lvhis_na import save
from ngc2403_cpu512_radial_holdout import empirical_rar

def maxgap(g):
    return abs(np.diff(np.log10(g),axis=1)).max() if np.all(g>0) else np.inf

def main(dirs):
    rows,features = [],[]
    for path in dirs:
        with np.load(path/'fields.npz') as f:
            theta = f['rays'][0]*np.pi/32
            unit = np.column_stack([np.cos(theta),np.sin(theta)])
            for origin in ('LVHIS','S4G'):
                for ml in (.5,.7):
                    prefix = f'{origin}_{ml}_'
                    b,q,br,qr = [f[prefix+k] for k in ('b','q','br','qr')]
                    g = b.reshape(6,2,11)
                    raw = maxgap(g)
                    relative = maxgap(br.reshape(6,2,11))
                    dex,u,v = optimum(g,unit)
                    shift = unit@[u,v]
                    if np.isfinite(dex):
                        np.testing.assert_allclose(maxgap(g+np.array([shift,-shift])),dex,atol=1e-8)
                    z = dict(run=path.name,origin=origin,ml=ml)
                    rows.append(dict(**z,raw=raw,relative=relative,minimum=dex,ux=u,uy=v))
                    for j,r in enumerate(f['radius_arcsec']):
                        a,t,c = np.log(r)
                        w = np.array([(t-c)/(c-a),1,(a-t)/(c-a)])
                        def contrast(y):
                            return w@(y[:,0]-y[:,1])
                        d = contrast(q[j]-b[j])
                        np.testing.assert_allclose(d,contrast(qr[j]-br[j]),atol=1e-23)
                        assert np.isfinite(d).all()
                        rec = dict(**z,mid=r[1],raw=maxgap(b[j]),relative=maxgap(br[j]),
                                   minimum=optimum(b[j],unit)[0],gap=d.mean(),rms=np.mean(d*d)**.5,
                                   positive=int((d>0).sum()),local=None,excess=None)
                        if np.all(b[j]>0):
                            local = contrast(empirical_rar(b[j])-b[j]).mean()
                            rec.update(local=local,excess=d.mean()-local)
                        features.append(rec)
    save('joint.csv',rows)
    save('features.csv',features)
    for mid in (168,184):
        group = [v for v in features if v['mid']==mid]
        for key in ('raw','relative','minimum','gap','excess'):
            vals = [v[key] for v in group if v[key] is not None]
            if vals:
                print(mid,key,len(vals),min(vals),max(vals),sum(v<=.05 for v in vals) if key in ('raw','relative','minimum') else '')
    for key in ('raw','relative','minimum'):
        vals = [v[key] for v in rows]
        print('joint',key,len(vals),min(vals),max(vals),sum(v<=.05 for v in vals))

if __name__=='__main__':
    main(list(map(Path,sys.argv[1:])))
