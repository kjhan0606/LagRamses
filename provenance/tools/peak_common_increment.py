"""Compare acceleration increments along fully covered, common L14 line segments."""
import json
from pathlib import Path
import sys
import h5py
import numpy as np
from scipy.ndimage import distance_transform_cdt, minimum_filter1d
from peak_zoom_curl import load_leaves
from ramses_snapshot_units import physical_units, M_PER_KPC


def domain(f, mask):
    valid = np.isfinite(f).all(axis=0)
    d = distance_transform_cdt(np.pad(valid,1),metric='taxicab')[1:-1,1:-1,1:-1]
    d[~mask] = 0
    return d


def align(q,l):
    lo = np.maximum(q[2],l[2])
    hi = np.minimum(q[2]+q[1].shape,l[2]+l[1].shape)
    assert np.all(hi>lo)
    def crop(data):
        f,m,x = data
        sl = tuple(slice(a,b) for a,b in zip(lo-x,hi-x))
        return f[(slice(None),)+sl],domain(f,m)[sl]
    a,da = crop(q)
    b,db = crop(l)
    return a,b,np.minimum(da,db)


def measure(a,b,d,sep,reference='lcdm'):
    # Include both endpoints and every cell between them. At even filter
    # size scipy centres the window on its right middle entry.
    totals = np.zeros((3,4))
    for axis in range(3):
        windows = minimum_filter1d(d,sep+1,axis=axis,mode='constant',cval=0)
        n = d.shape[axis]-sep
        assert n>0
        def part(x,offset):
            return np.moveaxis(x,axis,0)[offset:offset+n]
        depth = part(windows,(sep+1)//2)
        for start in range(0,n,8):
            sl = slice(start,start+8)
            cuts = depth[sl]
            use = cuts>0
            if not use.any():
                continue
            def increment(f):
                return np.array([part(x,sep)[sl][use]-part(x,0)[sl][use] for x in f])
            u,v = increment(a),increment(b)
            assert np.isfinite(u).all() and np.isfinite(v).all()
            values = np.array([(u*u).sum(0),(v*v).sum(0),(u*v).sum(0)])
            for j,cut in enumerate((1,3,6)):
                ok = cuts[use]>=cut
                totals[j,0] += ok.sum()
                totals[j,1:] += values[:,ok].sum(axis=1)
    out = {}
    for k,(count,qq,ll,ql) in zip((1,3,6),totals):
        assert count>0 and min(qq,ll)>0
        out[str(k)] = dict(pairs=int(count),q_rms=float(np.sqrt(qq/count)),
            reference_rms=float(np.sqrt(ll/count)),reference=reference,ratio=float(np.sqrt(qq/ll)),
            cosine=float(ql/np.sqrt(qq*ll)))
    return out


def control():
    # Shifted origins, a missing cell in one grid and a uniform translation.
    x = np.indices((30,31,32),dtype=float)
    a,b = 2*x+5,x[:,:-1]+np.array([1,0,0])[:,None,None,None]
    b[:,12,13,14] = np.nan
    u,v,d = align((a,np.ones(a.shape[1:],bool),np.zeros(3,int)),
                  (b,np.ones(b.shape[1:],bool),np.array([1,0,0])))
    for s in (1,4,16):
        tab=measure(u,v,d,s)
        for k,row in tab.items():
            expected=0
            for axis in range(3):
                t = np.moveaxis(d,axis,0)
                expected += np.logical_and.reduce([t[j:j+len(t)-s]>=int(k) for j in range(s+1)]).sum()
            assert expected==row['pairs']
            np.testing.assert_allclose([row['q_rms'],row['reference_rms'],row['ratio'],row['cosine']],[2*s,s,2,1])
    return dict(control=True)


def run(control_only, field="gravity"):
    assert field in ("gravity", "velocity")
    data=[]
    info={}
    for branch in ('q','n' if control_only else 'l'):
        path=Path(branch,'output_00001/data_00001.h5')
        f,m,x,a=load_leaves('q' if branch=='n' else branch,path,field=field)
        with h5py.File(path) as h:
            def attr(k):
                return np.asarray(h['header'].attrs[k]).item()
            units=physical_units(path,a,attr('boxlen_ini'),attr('h0'),attr('omega_m'))
        f *= units.box_kpc*M_PER_KPC/units.time_seconds
        if field == 'gravity':
            f /= units.time_seconds
        else:
            f /= 1000  # km/s
        data.append((f,m,x))
        info[branch]=dict(aexp=a,dx_kpc=units.box_kpc/16384,tagged=int(m.sum()),origin=x.tolist())
    np.testing.assert_allclose(info['q']['dx_kpc'],info[branch]['dx_kpc'],rtol=1e-8,atol=0)
    q,l,d=align(*data)
    info['common_cells']={str(k):int((d>=k).sum()) for k in (1,3,6)}
    info['increments_ms2' if field == 'gravity' else 'increments_kms']={str(s):measure(q,l,d,s,"baryonic_newton" if control_only else "lcdm") for s in (1,4,16)}
    return info


def dispatch(mode, runner=run):
    if mode == 'test':
        return control()
    if mode == "reference":
        gravity = runner(False)
        velocity = runner(False, "velocity")
        for key in ("q", "l", "common_cells"):
            assert gravity[key] == velocity[key]
        for sep, cuts in gravity["increments_ms2"].items():
            for cut, row in cuts.items():
                assert row["pairs"] == velocity["increments_kms"][sep][cut]["pairs"]
        gravity["increments_kms"] = velocity["increments_kms"]
        return gravity
    if mode not in ('pair','newton'):
        raise ValueError(mode)
    return runner(mode == 'newton')


if __name__ == '__main__':
    assert dispatch('pair',lambda x:x) is False
    assert dispatch('newton',lambda x:x) is True
    mode=sys.argv[1]
    if mode!='test':
        control()
    print(json.dumps(dispatch(mode),indent=2,allow_nan=False))
