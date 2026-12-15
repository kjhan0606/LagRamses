"""Compare NGC 1744 mock velocities at fixed final orientation and age."""
from pathlib import Path
import sys
import numpy as np
from ngc1744_pattern import run
from ngc1744_histories import distances, measure, read, save, R
from ngc1744_inertial import CASES, ANGLES, CONTRASTS, W
from ngc1744_increment import covariance, score


def velocities(rows):
    np.testing.assert_array_equal([float(k['r']) for k in rows],R)
    return np.array([[float(v[l]) for l in ('live1','live3c','live3s')] for v in rows])


def gap(a,b):
    return distances(measure(a,b,np.ones(6,bool)))


def rms(x):
    return np.mean(x*x)**.5


def main(base,beam,out):
    out.mkdir()
    source = base/'ngc1744_inertial_1759139/products'
    reference = read(base/'ngc1744_oval_1758197/products/rings.csv')
    tab = {}
    for r in read(source/'rings.csv'):
        key = (r['case'],int(r['resolution']),float(r['contrast']),float(r['angle']),float(r['omega']))
        tab.setdefault(key,[]).append(r)
    assert len(tab)==392
    checks = read(source/'checks.csv')
    assert len(checks)==392*6
    assert all(int(v['nominal'])==int(v['resolution'])*int(v['myr'])//10 for v in checks)
    print('conservation',*[max(float(v[k]) for v in checks) for k in ('mass_error','angular_error')])
    q = {}
    predictions = []
    grid = base/'ngc1744_centre_grids_1751504/products/fine'
    tracer = base/'ngc1744_disc_1751472/measured/r00_t00.npz'
    for c in CASES:
        for s in (48,96):
            if s==48:
                rows = [v for v in reference if v['variant']=='sphere' and v['case']==c and int(v['pattern'])==10]
            else:
                _,rows,_ = run(('fine',grid,W,tracer,beam,{},6),case=c,steps=s)
            def select(law):
                return [v for v in rows if v['law']==law and int(v['myr'])==60]
            np.testing.assert_allclose(velocities(tab[c,s,0.,0.,W]),velocities(select('h')),atol=1.e-10,rtol=0)
            q[c,s] = velocities(select('q'))
            for r in select('q'):
                predictions.append(dict(case=c,resolution=s,**{k:r[k] for k in
                    ('r','live1','live3c','live3s','obs_c','obs_s','model_c','model_s')}))
    save(out/'qumond.csv',predictions)
    scores = []
    history = []
    metric = covariance(0.)
    for key,rows in tab.items():
        c,s,contrast,angle,omega = key
        h = velocities(rows)
        shape,third = gap(q[c,s],h)
        d3,bend = score(q[c,s],h,*metric)
        density = np.sqrt(np.mean([float(r['error2']) for r in rows]))
        scores.append(dict(case=c,resolution=s,contrast=contrast,angle=angle,omega=omega,
                           density=density,shape=shape,third=third,d3=d3**.5,djoint=(d3+bend)**.5))
        if omega==0. and s==96:
            other = velocities(tab[c,s,contrast,angle,W])
            small = velocities(tab[c,48,contrast,angle,omega])
            small_other = velocities(tab[c,48,contrast,angle,W])
            history.append(dict(case=c,contrast=contrast,angle=angle,
                                third_change=rms((other-h)[:,1:]),first_change=rms((other-h)[:,0]),
                                third_dt=rms((other-h-small_other+small)[:,1:]),
                                first_dt=rms((other-h-small_other+small)[:,0])))
    save(out/'scores.csv',scores)
    save(out/'history.csv',history)
    summary = []
    for c in CASES:
        for s in (48,96):
            group = [v for v in scores if v['case']==c and v['resolution']==s]
            sphere, = [v for v in group if v['contrast']==0.]
            for w in (0.,W):
                part = [v for v in group if v['contrast'] and v['omega']==w]
                assert len(part)==24
                selected = min(part+[sphere],key=lambda v:v['density'])
                closest = min(part,key=lambda v:v['third'])
                summary.append(dict(case=c,resolution=s,omega=w,sphere_third=sphere['third'],
                    sphere_density=sphere['density'],contrast=selected['contrast'],angle=selected['angle'],
                    density=selected['density'],third=selected['third'],shape=selected['shape'],
                    min_third=closest['third'],min_angle=closest['angle'],min_contrast=closest['contrast'],
                    below_sphere=sum(v['third']<sphere['third'] for v in part),
                    below_one=sum(v['third']<1 for v in part),
                    better_both=sum(v['third']<sphere['third'] and v['density']<sphere['density'] for v in part)))
    save(out/'summary.csv',summary)
    for a in CONTRASTS:
        group = [v for v in history if v['contrast']==a]
        assert len(group)==32
        print('contrast',a,'min median max')
        for k in ('third_change','first_change','third_dt','first_dt'):
            print(k,*np.percentile([v[k] for v in group],[0,50,100]))
    for k in ('third','shape','density','d3','djoint'):
        d = {tuple(r[j] for j in ('case','contrast','angle','omega','resolution')):r[k] for r in scores}
        print('dt',k,max(abs(v-d[(*key[:-1],48)]) for key,v in d.items() if key[-1]==96))


if __name__=='__main__':
    main(*map(Path,sys.argv[1:]))
