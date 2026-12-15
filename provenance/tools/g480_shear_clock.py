"""Validate shear interpolation on held-out epochs and matched differences."""
from pathlib import Path
import sys
import numpy as np
from g480_octets import split, check
from g480_match import samples, interpolate, write

norm = np.linalg.norm


def estimate(t,f,a,power):
    # Bracket in a, allowing a common a**power amplitude trend.
    left = max(0,np.searchsorted(t,a)-1)
    idx = slice(left,left+2)
    y = [u*(a/b)**power for u,b in zip(f[idx],t[idx])]
    return interpolate(t[idx],y,a)[0]


def test():
    check()
    t = np.array([.02,.021,.023,.024])
    for p in (0,2):
        def func(a):
            return np.array([1+a,2-a])*a**p
        f = list(map(func,t))
        for a in [*t,.0207,.022]:
            np.testing.assert_allclose(estimate(t,f,a,p),func(a),rtol=1e-14,atol=0)
        for a in (.019,.025):
            try:
                estimate(t,f,a,p)
            except ValueError:
                continue
            raise AssertionError("Extrapolation")


def main(labels,low,control,high=None):
    with np.load(labels) as f:
        masks = dict(virial_all=f['virial_votes']==5,inner_any=f['inner_votes']>0)
    data = {}
    runs = [('base',low,11),('threshold',control,11)]
    if high:
        runs.append(('fine',high,12))
    omitted,comp = [],[]
    for name,root,level in runs:
        t,x = samples(root,level)
        for key,take in masks.items():
            fields = [split(v[take])['shear'] for v in x]
            data[name,key] = t,fields
            for k in range(1,len(t)-1):
                for p in (0,2):
                    pred = estimate(t[[k-1,k+1]],[fields[k-1],fields[k+1]],t[k],p)
                    ref = fields[k]
                    d = pred-ref
                    gain = (pred*ref).sum()/(ref*ref).sum()
                    omitted.append(dict(run=name,region=key,k=k,p=p,a=t[k],
                        relative=norm(d)/norm(ref),gain=gain,
                        after_gain=norm(pred-gain*ref)/norm(ref)))
        del x
    for key in masks:
        t,x = data['base',key]
        s,y = data['threshold',key]
        np.testing.assert_array_equal(t,s)
        for k in range(1,len(t)-1):
            for p in (0,2):
                def err(f):
                    return estimate(t[[k-1,k+1]],[f[k-1],f[k+1]],t[k],p)-f[k]
                u,v = err(x),err(y)
                d = y[k]-x[k]
                comp.append(dict(region=key,k=k,p=p,a=t[k],mode='threshold_omitted',
                    original=norm(d)/norm(x[k]),one_side=norm(d+v)/norm(x[k]),
                    both_sides=norm(d+v-u)/norm(x[k]),shift=norm(v-u)/norm(d),
                    correlation=(u*v).sum()/(norm(u)*norm(v))))
        if high:
            h,z = data['fine',key]
            for k,a in enumerate(t):
                if not k or not h[0]<=a<=h[-1]:
                    continue
                u,v = [estimate(h,z,a,p)-x[k] for p in (0,2)]
                comp.append(dict(region=key,k=k,p=2,a=a,mode='fine_linear_vs_scaled',
                    original=norm(u)/norm(x[k]),one_side=norm(v)/norm(x[k]),
                    both_sides=None,shift=norm(v-u)/norm(u),
                    correlation=(u*v).sum()/(norm(u)*norm(v))))
    assert len(omitted)==44*len(runs)
    if high:
        assert any(row['mode']=='fine_linear_vs_scaled' for row in comp)
    write(Path('omissions.csv'),omitted)
    write(Path('comparison.csv'),comp)


if __name__=='__main__':
    test()
    main(*map(Path,sys.argv[1:]))
