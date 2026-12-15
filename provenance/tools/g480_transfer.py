"""Reconstruct angular response on all snapshots and compare matched gas grids."""
from pathlib import Path
import sys
import numpy as np
from lvhis_na import read,save

def rms(x):
    return np.sqrt(np.mean(x*x))

def high(x):
    p = np.arange(32)*np.pi/32
    design = np.stack([np.ones(32),np.cos(2*p),np.sin(2*p),np.cos(4*p),np.sin(4*p)]).T
    fit = np.linalg.lstsq(design,x.T,rcond=None)[0]
    return x-(design@fit).T

def run(root):
    data = {}
    for row in read(root/'responses.csv'):
        key = row['case'],int(row['pattern']),int(row['myr']),int(row['da']),row['view'],row['tag']
        assert key not in data
        v = np.array([float(row[f'v{i}']) for i in range(64)]).reshape(2,32)
        np.testing.assert_allclose([rms(v),rms(high(v))],[float(row[k]) for k in ('rms','high_rms')],atol=1e-12)
        data[key] = v
    assert len(data)==432
    details = []
    for case in 'AC':
        for w in (0,10,20):
            for age in range(10,61,10):
                def v(da,view,tag):
                    return data[case,w,age,da,view,tag]
                for da in (1,2):
                    for view in ('raw','beam'):
                        np.testing.assert_allclose(v(da,view,'full')-v(da,view,'low'),v(da,view,'increment'),atol=1e-12)
                for tag in ('full','low','increment'):
                    a,b,c = [high(v(d,t,tag)) for d,t in ((1,'raw'),(1,'beam'),(2,'beam'))]
                    details.append(dict(case=case,pattern=w,myr=age,tag=tag,
                        raw=rms(a),beam=rms(b),retained=rms(b)/rms(a),grid_change=rms(b-c),
                        relative=rms(b-c)/rms(b),cosine=np.mean(b*c)/rms(b)/rms(c),
                        radial152=rms(b[0]),radial168=rms(b[1])))
    save('transfer.csv',details)
    for t in range(10,61,10):
        rows = [r for r in details if r['myr']==t and r['tag']=='increment']
        print(t,*(k+'='+'/'.join(f'{x:.5g}' for x in np.percentile([r[k] for r in rows],[0,50,100]))
                  for k in ('raw','beam','retained','relative','cosine')))
    checks = read(root/'checks.csv')
    print('errors',*[max(abs(float(v[k])) for v in checks) for k in ('mass_error','angular_error')])

if __name__=='__main__':
    run(Path(sys.argv[1]))
