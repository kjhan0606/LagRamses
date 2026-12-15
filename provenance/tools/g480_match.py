"""Compare matched initial mass elements at equal expansion without extrapolation."""
from pathlib import Path
import json
import sys
import numpy as np
from g480_scale import vector, tensors, shear, restrict, write
from g480_torque import lattice, moment, angle


def interpolate(times,fields,a):
    assert len(times)==len(fields) and np.all(np.diff(times)>0)
    if not times[0]<=a<=times[-1]:
        raise ValueError('No force bracket')
    k = int(np.searchsorted(times,a))
    if times[k]==a:
        return fields[k],k,k,0.
    f = (a-times[k-1])/(times[k]-times[k-1])
    return fields[k-1]*(1-f)+fields[k]*f,k-1,k,f


def samples(root,level):
    history = json.loads((root/'evolution.json').read_text())['history']
    times,fields = [],[]
    for i in range(len(history)+1):
        raw = np.fromfile(root/f'forces_{i+1:04d}.bin',dtype='<f8')
        assert np.isfinite(raw).all()
        a = raw[0]
        if i:
            np.testing.assert_allclose(a,history[str(i)]['a'],atol=1e-15,rtol=0)
        else:
            assert abs(a-.02)<1.e-7
        d = raw[1:].reshape(2930,64,10)
        count = 8**(level-10)
        assert np.all(d[:,:,0]==count)
        times.append(a)
        fields.append(d[:,:,3:6]/count)
    assert len(times)==13 and np.all(np.diff(times)>0)
    return np.array(times),fields


def compare(x,y,pos,regions,**meta):
    for name,take in regions.items():
        a,b = x[take],y[take]
        tx,ty = moment(pos[take],a),moment(pos[take],b)
        sh = tensors(shear(a),shear(b))
        for block in (8,9,10):
            s = vector(restrict(a,block),restrict(b,block))
            yield dict(**meta,region=name,block=block,**s,
                       torque_angle_deg=angle(tx,ty),torque_relative=np.linalg.norm(tx-ty)/np.linalg.norm(tx),
                       shear_relative=sh['relative_rms'],shear_residual=sh['fitted_fractional_rms'])

def analytic():
    rng = np.random.default_rng(480)
    pos = lattice(np.array([[255,255,0],[0,0,0],[1,1,0]]))
    a,b = rng.normal(size=(2,*pos.shape))
    t = np.array([.02,.0203,.0217,.023])
    f = [a+v*b for v in t]
    for v in list(t)+[.0202,.022]:
        z,i,j,w = interpolate(t,f,v)
        np.testing.assert_allclose(z,a+v*b,atol=1e-15,rtol=1e-13)
        assert (i==j)==(v in t)
    for v in (.019,.024):
        try:
            interpolate(t,f,v)
        except ValueError:
            continue
        raise AssertionError('Extrapolation accepted')
    for r in compare(a,2*a+10,pos,{'all':np.ones(3,bool)}):
        np.testing.assert_allclose([r['gain'],r['internal_relative_rms'],r['shear_relative'],r['torque_relative']],
                                   [2.,1.,1.,1.],atol=1e-12)
        assert r['torque_angle_deg']<1e-9


def run(labels,low,high=None):
    with np.load(labels) as z:
        pos = lattice(z['xyz'])
        v,i = z['virial_votes'],z['inner_votes']
    regions = dict(virial_all=v==5,virial_any=v>0,inner_any=i>0,full=v>=0)
    histories = {11:samples(low,11)}
    if high:
        histories[12] = samples(high,12)
    rows = []
    for level,(times,fields) in histories.items():
        for k in range(1,len(times)-1):
            estimate,_,_,w = interpolate(times[[k-1,k+1]],[fields[k-1],fields[k+1]],times[k])
            rows.extend(compare(fields[k],estimate,pos,regions,level=level,step=k,a=times[k],
                                left=times[k-1],right=times[k+1],weight=w))
    write(Path('omitted.csv'),rows)
    if high:
        rows = []
        for anchor in (11,12):
            t,x = histories[anchor]
            s,y = histories[23-anchor]
            for k,a in enumerate(t):
                if a<s[0] or a>s[-1]:
                    continue
                z,i,j,w = interpolate(s,y,a)
                f,g = (x[k],z) if anchor==11 else (z,x[k])
                rows.extend(compare(f,g,pos,regions,anchor=anchor,step=k,a=a,left=s[i],right=s[j],weight=w))
        assert all(any(r['anchor']==l and r['step']>0 for r in rows) for l in (11,12))
        write(Path('paired.csv'),rows)


if __name__=='__main__':
    analytic()
    if sys.argv[1:]!=['--test']:
        run(*map(Path,sys.argv[1:]))
