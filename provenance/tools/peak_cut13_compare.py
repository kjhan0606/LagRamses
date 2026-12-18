"""Compare matched L13 accelerations with volume averages over L14 octets."""
import json
from pathlib import Path
import sys
import h5py
import numpy as np
from peak_common_increment import load_leaves,physical_units,M_PER_KPC


def restrict(f):
    x,y,z=f.shape[1:]
    assert not (x%2 or y%2 or z%2)
    return f.reshape(3,x//2,2,y//2,2,z//2,2).mean(axis=(2,4,6))


def read(branch,level,field="gravity",expected_epoch=.01007596192292711,*,dump=1,step=8,native=False):
    path=Path(f'{branch}{level}/output_{dump:05d}/data_{dump:05d}.h5')
    f,m,origin,a=load_leaves('l' if branch=='l' else 'q',path,field=field,level=level,expected_epoch=expected_epoch)
    with h5py.File(path) as h:
        def attr(k):
            return np.asarray(h['header'].attrs[k]).item()
        if branch=='l':
            assert attr('nlevelmax')==level+1
            assert attr('nstep_coarse')==json.loads(Path(f'l{level}/summary.json').read_text())['steps']
        else:
            assert attr('nstep_coarse')==step and attr('nlevelmax')==level
        u=physical_units(path,a,attr('boxlen_ini'),attr('h0'),attr('omega_m'))
    scale=2**(level-13)
    sl=tuple(slice(4064*scale-i,4160*scale-i) for i in origin)
    assert m[sl].shape==(96*scale,)*3 and m[sl].all()
    block=f[(slice(None),)+sl]
    assert np.isfinite(block).all()
    unit=u.box_kpc*M_PER_KPC/u.time_seconds**(2 if field=="gravity" else 1)
    return (restrict(block) if scale==2 and not native else block.copy())*unit


def compare(u,v):
    rms=lambda t:np.linalg.norm(t)/np.sqrt(t.size/3)
    return dict(coarse_rms=rms(u),fine_rms=rms(v),relative_l2=rms(u-v)/rms(v),
                cosine=np.vdot(u,v)/np.linalg.norm(u)/np.linalg.norm(v))


def increments(f,s,subtract=False):
    parts=[]
    for axis in (1,2,3):
        a=np.moveaxis(f,axis,1)
        y=(a[:,s:]-a[:,:-s]).reshape(3,-1)
        if subtract:
            y-=y.mean(axis=1,keepdims=True)
        parts.append(y)
    return np.hstack(parts)


def test():
    fine=(np.indices((32,)*3)+.5)/2
    low=np.indices((16,)*3)+.5
    np.testing.assert_allclose(restrict(fine),low)
    for s in (1,2,8):
        x=increments(low,s)
        y=increments(restrict(fine)+8,s)
        assert compare(x,y)['relative_l2']==0
        assert not increments(low,s,True).any()
        np.testing.assert_allclose(compare(1.1*x,y)['relative_l2'],.1)
    return dict(test=True)


def run():
    f={(b,k):read(b,k) for b in 'qn' for k in (13,14)}
    out={}
    for size in (48,96):
        j=48-size//2
        crop=(slice(None),)+(slice(j,j+size),)*3
        tab=out[size]={}
        for s in (1,2,4,8):
            for remove in (False,True):
                row=tab[f"{s}_{'residual' if remove else 'full'}"]={}
                for b in 'qn':
                    row[b]=compare(*(increments(f[b,k][crop],s,remove) for k in (13,14)))
                for level in ('coarse','fine'):
                    row[level+'_ratio']=row['q'][level+'_rms']/row['n'][level+'_rms']
                row['ratio_change']=row['coarse_ratio']/row['fine_ratio']-1
    return out


if __name__=='__main__':
    assert sys.argv[1] in ('test','pair')
    report=test()
    if sys.argv[1]=='pair':
        report=run()
    print(json.dumps(report,indent=2,allow_nan=False))
