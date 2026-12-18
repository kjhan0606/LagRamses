"""Compare a fixed native density hierarchy with its conservative restriction."""
from pathlib import Path
import sys
import numpy as np

def read(p,step):
    x=np.loadtxt(p)
    assert np.isfinite(x).all() and x.shape[1]==10
    x=x[x[:,0]==step]
    assert np.ptp(x[:,2])==0
    assert len(np.unique(x[:,[1,3,4,5]],axis=0))==len(x)
    return x[np.lexsort(x[:,[5,4,3,1]].T)]

def keys(x):
    return [(int(l),*idx) for l,idx in zip(x[:,1],np.floor(x[:,3:6]*2**x[:,1,None]).astype(int))]

def prepare(src):
    all2=read('live/leaf.txt',2)
    smap=dict(zip(keys(all2),all2[:,6]))
    for step in range(5):
        rows=read('live/leaf.txt',step)
        assert set(keys(rows))<=smap.keys()
        bycell=dict(zip(keys(rows),rows))
        old=read(src/'128/leaf.txt',step)
        np.testing.assert_allclose([bycell[key] for key in keys(old)],old,atol=1e-13,rtol=1e-11)
    leaves=read(src/'128/leaf.txt',2)
    v=2.**(-3*leaves[:,1])
    assert v.sum()==1
    print('step2_leaf_mass',v@leaves[:,6])
    print('level cells covered rms_native_minus_restricted max_abs_difference')
    previous={}
    for l in (5,4,3):
        n=2**l
        native=np.full((n,)*3,np.nan)
        for (level,i,j,k),rho in smap.items():
            if level==l:native[i,j,k]=rho
        keep=np.isfinite(native)
        restricted=native.copy()
        if previous:
            child=previous['values'].reshape(n,2,n,2,n,2)
            count=np.isfinite(child).sum((1,3,5))
            assert np.isin(count,[0,8]).all() and np.all(keep[count==8])
            mask=count==8
            restricted[mask]=child.mean((1,3,5))[mask]
            diff=native[mask]-restricted[mask]
            print(l,keep.sum(),mask.sum(),np.sqrt(np.mean(diff**2)),abs(diff).max())
        previous={'values':restricted}
        if l==3:
            assert keep.all()
            np.testing.assert_allclose(restricted.mean(),v@leaves[:,6],rtol=1e-12)
            print('base_means',native.mean(),restricted.mean())
        for label,rho in [('native',native),('restricted',restricted)]:
            # The periodic Poisson solve excludes the zero mode on the full base.
            mean=rho.mean() if l==3 else 1.
            field=np.where(keep,rho-mean,0.)
            field.ravel(order='F').astype('<f8').tofile(f'{label}/delta{n}.bin')

def analyse(src):
    print('case step leaves normalized_mean_square force_diff_rel_live')
    power={}
    for step in (1,2):
        original=read(src/'128/leaf.txt',step)
        vol=2.**(-3*original[:,1])
        assert vol.sum()==1
        ref=original[:,7:]/original[:,2,None]
        for name in ('live','native','restricted'):
            x=original if name=='live' else read(f'{name}/run/leaf.txt',step)
            np.testing.assert_array_equal(x[:,[1,3,4,5]],original[:,[1,3,4,5]])
            g=x[:,7:]/x[:,2,None]
            value=vol@(g*g).sum(1)
            power[name,step]=value
            err=np.sqrt((vol@((g-ref)**2).sum(1))/power['live',step])
            print(name,step,len(x),value,err)
            if name=='native' and step==2:
                assert err<0.001, 'replay fails to reproduce the original step'
    for name in ('live','native','restricted'):
        print(name,'fractional_change',power[name,2]/power[name,1]-1)
    for step in (1,2):
        print('restriction_effect',step,power['restricted',step]/power['native',step]-1)

if __name__=='__main__':
    {'prepare':prepare,'analyse':analyse}[sys.argv[1]](Path(sys.argv[2]))
