"""Locate the Lagrangian cells of the CDM that reaches a fixed parent aperture."""
from pathlib import Path
import json
import sys
import numpy as np
from peak_idtrace import CENTRE, N, d2, grid
from peak_r2_capacity import smooth


def load(name):
    return json.loads(Path(name).read_text())


def table(flags,off,i):
    # A flag is one complete set of eight descendants on the next level.
    a = np.argwhere(flags)[:,::-1]+off
    assert (a>=0).all() and (a<2**i).all()
    p = (a//2**(i-8)-shift)%N
    key = np.ravel_multi_index(p.T,(N,)*3)
    ids,n = np.unique(key,return_counts=True)
    assert n.max()<=8**(i-8)
    return dict(zip(ids.tolist(),(8*n).tolist()))


def count():
    cfg = load("tier/l/matched.json")
    nested = None
    result = {}
    for i in range(13,7,-1):
        tag,off = grid(Path(f"tier/l/ic{i}/ic_pvar_00013"),99,i,box_mpc_h=100.)
        assert np.count_nonzero(tag)==cfg[str(i)]["marked_cells"]
        link = np.zeros_like(tag,dtype=bool)
        if nested is not None:
            p = (np.argwhere(nested)+prev[::-1])//2-off[::-1]
            assert (p>=0).all() and (p<np.array(link.shape)).all()
            link[tuple(p.T)] = True
        nested = smooth(smooth(link)|(tag>.5))
        assert np.count_nonzero(nested)==meta["budget"]["grids"][str(i+1)]
        prev = off
        if i>=10:
            result[i+1] = dict(raw=table(tag,off,i),buffered=table(nested,off,i))
    fine,o = grid(Path("tier/l/ic14/ic_refmap"),99,14,box_mpc_h=100.)
    assert table(fine,o,14)=={k:8*n for k,n in result[14]["raw"].items()}
    return result


def assess(idx,levels):
    rows = {}
    keys = np.ravel_multi_index(idx.T,(N,)*3)
    assert len(keys)>0 and len(np.unique(keys))==len(keys)
    for label in ("raw","buffered"):
        prev = np.ones(len(keys))
        parts = {}
        for level in range(11,15):
            n = np.array([levels[level][label].get(k,0) for k in keys])
            f = n/8**(level-8)
            assert (f<=prev).all()
            prev = f
            parts[level] = dict(full=int((f==1).sum()),partial=int(((f>0)&(f<1)).sum()),
                                outside=int((f==0).sum()),fraction_of_volume=float(f.mean()),
                                missing_sites=int((8**(level-8)-n).sum()))
        rows[label] = parts
    far = d2(idx)
    j = np.argmax(far)
    return dict(cells=len(idx),max_radius=float(np.sqrt(far[j])),farthest=idx[j].tolist(),
                parents_in_seven=int((far<=1).sum()),**rows)


def initial(levels):
    a = np.indices((25,)*3).reshape(3,-1).T-12+CENTRE
    out = {}
    for r,n in ((0,1),(1,7),(2,33),(4,257),(12,7153)):
        row = assess(a[d2(a)<=r*r],levels)
        assert row["cells"]==row["raw"][11]["full"]==n
        if r<=1:
            assert row["raw"][14]["full"]==n
        out[r] = row
    return out


mode = sys.argv[1]
meta = load("tier/coverage.json")
shift = np.array(meta["shift"])
assert mode in ("geometry","parent") and meta["mode"]=="pilot"
levels = count()
base = initial(levels)
output = dict(mode=mode,reference=base)
if mode=="parent":
    assert load("reference.json")==json.loads(json.dumps(dict(mode="geometry",reference=base)))
    ref = load("trace/summary.json")
    assert ref["mode"]=="parent"
    arr = np.loadtxt("trace/origins.csv",skiprows=1,delimiter=",",dtype=np.int64,ndmin=2)
    assert arr.shape[1]==10 and (np.diff(arr[:,0])>0).all()
    start = arr[:,1:4]
    end = arr[:,4:7]
    np.testing.assert_array_equal(d2(start),arr[:,8])
    np.testing.assert_array_equal(d2(end),arr[:,7])
    assert (arr[:,7]<=144).all()
    out = {}
    for r in (0,1,2,4,12):
        use = arr[:,7]<=r*r
        if str(r) in ref["aperture"]:
            prior = ref["aperture"][str(r)]
            assert int(use.sum())==prior["particles"]
            assert int((arr[use,8]<=144).sum())==prior["from_tag"]
        out[r] = assess(start[use],levels) if use.any() else dict(cells=0)
    output.update(endpoint=ref["endpoint"],arrival=out)
print(json.dumps(output,indent=2,allow_nan=False))
