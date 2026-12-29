"""Compare G451 tracer distributions after undoing only their measured bulk motions."""
import itertools
import json
from pathlib import Path
import sys

import numpy as np

from g451_tracer import BOX, initial, evolved

LEVEL = 10
N = 2**LEVEL
WIDTH = 320
BITS = list(itertools.product((0, 1), repeat=3))


def deposit(out, pos, level, weight, shift):
    """Integrate shifted uniform leaves by Cartesian overlap, with no regridding in between."""
    if level < LEVEL:
        return sum(deposit(out, 2*pos+bit, level+1, weight*.125, shift) for bit in BITS)
    scale = 2**(level-LEVEL)
    lower = pos/scale + shift + (len(out)-N)//2
    base = np.floor(lower).astype(np.int32)
    frac = np.clip((lower-base)*scale + 1-scale, 0, 1)
    # Each side is at most one bin wide. A leaf can hit up to eight bins.
    # Record omitted mass at the edges of the crop.
    use = np.all((base >= 0) & (base+1 < len(out)), axis=1)
    dropped = np.abs(weight[~use]).sum()
    if not use.all():
        base, frac, weight = base[use], frac[use], weight[use]
    # Expose any loss even on coarse levels that were split into children.
    if not weight.size:
        return dropped
    key = (base[:,0]*len(out)+base[:,1])*len(out)+base[:,2]
    if not frac.any():
        np.add.at(out.ravel(), key, weight)
        return dropped
    parts = [(1-f, f) for f in frac.T]
    flat = out.ravel()
    for i, j, k in BITS:
        w = weight*parts[0][i]*parts[1][j]*parts[2][k]
        mask = w != 0
        np.add.at(flat, key[mask] + (i*len(out)+j)*len(out)+k, w[mask])
    return dropped


class Projection:
    def __init__(self, displacement):
        self.shift = displacement*N/BOX
        self.arrays = [np.zeros((WIDTH,)*3) for _ in range(2)]
        self.lost = np.zeros(2)
        self.total = 0.
        self.xyz = np.zeros(3)
        self.negative = 0.

    def add(self, pos, level, tag, delta):
        w = tag/8.**level
        self.total += w.sum()
        self.xyz += w @ ((pos+.5)*(BOX/2**level))
        self.negative -= w[w<0].sum()
        for n, shift in enumerate((np.zeros(3), self.shift)):
            self.lost[n] += deposit(self.arrays[n], pos, level, w, shift)

    def finish(self, m, a, expected):
        np.testing.assert_allclose(self.total, expected, rtol=1.e-10, atol=0)
        assert max(self.lost.max(), self.negative) < self.total*1.e-12
        for field in self.arrays:
            np.testing.assert_allclose(field.sum(), self.total, rtol=2.e-12, atol=0)
            field /= self.total
        self.a = a
        return self


def block(field, factor, phase):
    if factor == 1:
        return field
    # Zero padding shifts the origin without wrapping the cropped subvolume.
    pads = [(p*factor//2, p*factor//2) for p in phase]
    x = np.pad(field, pads) if any(phase) else field
    shape = tuple(v for d in x.shape for v in (d//factor, factor))
    return x.reshape(shape).sum(axis=(1,3,5))


def compare(pair):
    result = {}
    for factor in (4,2,1):
        vals = []
        for phase in BITS if factor>1 else [BITS[0]]:
            overlaps = []
            for l,q in zip(pair["l"].arrays,pair["q"].arrays,strict=True):
                x,y = (block(f,factor,phase) for f in (l,q))
                np.testing.assert_allclose([x.sum(),y.sum()],1,rtol=0,atol=3.e-12)
                overlaps.append(float(np.minimum(x,y).sum()))
            vals.append(overlaps)
        result[N//factor] = vals
    return result


def tests():
    # One oct split over eight cells by a known fractional translation.
    arr = np.zeros((16,)*3)
    pos = np.full((1,3),N//2)
    delta = np.array([.25,-.125,.75])
    assert deposit(arr,pos,LEVEL,np.array([1.]),delta)==0
    assert np.count_nonzero(arr)==8 and arr[8,8,8]==.75*.875*.25
    np.testing.assert_allclose(np.indices(arr.shape).reshape(3,-1)@arr.ravel(),8+delta)
    # Coarse and refined representations of one cube give the same result.
    for power in (-2,-1,0,1,2):
        first,second = np.zeros_like(arr),np.zeros_like(arr)
        p = np.full((1,3),2**(LEVEL+power-1))
        assert deposit(first,p,LEVEL+power,np.ones(1),delta)==0
        assert deposit(second,2*p+BITS,LEVEL+power+1,np.full(8,.125),delta)==0
        np.testing.assert_array_equal(first,second)
        np.testing.assert_allclose(first.sum(),1)
        for phase in BITS:
            np.testing.assert_allclose(block(first,4,phase).sum(),1)
    # A rigid displacement by one fine cell is undone exactly.
    a,b = np.zeros_like(arr),np.zeros_like(arr)
    deposit(a,4*pos,LEVEL+2,np.ones(1),np.zeros(3))
    deposit(b,4*pos+1,LEVEL+2,np.ones(1),np.full(3,-.25))
    np.testing.assert_array_equal(a,b)
    print("PASS fractional shifts, mass conservation, AMR subdivision and phase checks",flush=True)


def main(stage):
    tests()
    history = json.loads(Path("history.json").read_text())
    pairs = {n:dict(l=l,q=q) for n,l,q in (s.split() for s in Path("snapshots.txt").read_text().splitlines())
             if l!="q_only"}
    assert list(pairs)==["epoch","resume","extend"]

    def centre(name,m):
        return np.array(history[name]["models"][m]["centre_cMpc_h"])

    results = {}
    for name in ("initial",*pairs):
        maps = {}
        shifts = {}
        for m in "lq":
            known = history[name]["models"][m]
            shift = centre("extend" if name=="initial" else name,m)-centre("initial",m)
            shifts[m] = shift
            if name=="initial":
                # Translate the unevolved fields by the final measured displacements.
                data, mask, offset = initial(stage,m,lambda:Projection(shift))
                if m=="l":
                    mask0, offset0 = mask, offset
                else:
                    np.testing.assert_array_equal(offset,offset0)
                    assert all(np.array_equal(x,y) for x,y in zip(mask,mask0,strict=True))
                    del mask0
                del mask
                data.finish(m,.01,known["tracer_mass_code"])
            else:
                data = evolved(Path(pairs[name][m]),m,lambda:Projection(-shift))
            np.testing.assert_allclose(data.xyz/data.total,centre(name,m),atol=1.e-10,rtol=0)
            np.testing.assert_allclose(data.a,known["aexp"],rtol=1.e-12,atol=0)
            maps[m] = data
        vals = compare(maps)
        np.testing.assert_allclose(vals[256][0][0],history[name]["overlap"],rtol=0,atol=1.e-10)
        results[name] = dict(z=history[name]["models"]["l"]["redshift"],
                             shift_ckpc_h={m:(1000*x).tolist() for m,x in shifts.items()},
                             differential_ckpc_h=1000*np.linalg.norm(shifts["q"]-shifts["l"]),
                             excluded_fraction=max(max(x.lost)/x.total for x in maps.values()),
                             overlap=vals)
        print(name,results[name]["differential_ckpc_h"],[v[0] for v in vals.values()],flush=True)
        del maps,data
    # Compare like phases throughout. The initial second column is a forward control.
    for bins in (256,512,1024):
        start, rigid = np.array(results["initial"]["overlap"][bins]).T
        end, undone = np.array(results["extend"]["overlap"][bins]).T
        assert np.all(start>end)
        metrics = dict(loss=start-end,recovered=undone-end,remaining=start-undone,
                       recovery_fraction=(undone-end)/(start-end),rigid_loss=start-rigid)
        results.setdefault("changes",{})[bins] = {k:dict(native=v[0],low=v.min(),high=v.max())
                                                   for k,v in metrics.items()}
        print(bins,results["changes"][bins],flush=True)
    Path("drift.json").write_text(json.dumps(results,allow_nan=False,indent=2)+"\n")


if __name__=="__main__":
    main(Path(sys.argv[1]))
