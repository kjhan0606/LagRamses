"""Pre-collapse gas peaks at fixed comoving coordinates, without a halo finder.

The two lists use identical rules. A positional match is not a common origin.
The translation reference preserves each map, not the common primordial phases.
"""
import csv
import gzip
import json
from pathlib import Path

import numpy as np
from scipy.fft import rfftn, irfftn
from scipy.ndimage import maximum_filter
from scipy.spatial import cKDTree

from g451_box_expansion import census, selftest, OFFSETS
from g451_expansion import N, SHAPE, dilation, evolved_grid, initial_grid, read, regions


def sphere(r):
    xyz = np.mgrid[-r:r+1, -r:r+1, -r:r+1].reshape(3, -1).T
    return xyz[(xyz**2).sum(axis=1) <= r*r]


def peaks(density, rate, offsets):
    """Test strict maxima within the closed sphere, prior to the kinematic cut."""
    possible = np.argwhere((density > 1) &
                           (density == maximum_filter(density, size=3, mode="wrap")))
    neighbours = offsets[np.any(offsets != 0, axis=1)]
    gap = np.empty(len(possible))
    for start in range(0, len(possible), 256):
        subset = possible[start:start+256]
        idx = (subset[:, None, :] + neighbours) % density.shape
        gap[start:start+len(subset)] = density[tuple(subset.T)] - density[
            tuple(idx.transpose(2, 0, 1))].max(axis=1)
    maximum = gap > 0
    accepted = maximum & (rate[tuple(possible.T)] < 1)
    xyz = possible[accepted]
    return xyz, dict(positive_maxima=int(maximum.sum()), selected=len(xyz),
                     tied=int((gap == 0).sum()),
                     selected_gap_lt_1e_minus12=int(((gap < 1.e-12) & accepted).sum()),
                     contracting=int((rate[tuple(xyz.T)] < 0).sum()))


def covered(points, offsets, shape):
    """Union of all target neighbourhoods. Multiple neighbours count once."""
    mask = np.zeros(shape, dtype=bool)
    for start in range(0, len(points), 256):
        ids = (points[start:start+256, None, :] + offsets) % shape
        mask[tuple(ids.transpose(2, 0, 1))] = True
    return mask


def translation_reference(points, mask, check_all=False):
    """At each periodic offset t count sources i with target coverage at i+t."""
    a = np.zeros(mask.shape)
    a[tuple(points.T)] = 1
    assert int(a.sum()) == len(points)
    fft = rfftn(a, overwrite_x=True)
    np.conjugate(fft, out=fft)
    fft *= rfftn(mask)
    overlap = irfftn(fft, s=mask.shape, overwrite_x=True)
    counts = np.rint(overlap).astype(np.int32)
    assert np.max(np.abs(counts-overlap)) < 1.e-5
    assert counts.min() >= 0 and counts.max() <= len(points)
    assert int(counts.sum()) == len(points)*int(mask.sum())
    shifts = np.ndindex(mask.shape) if check_all else [(0,0,0), (1,2,-3), (-9,5,2)]
    for t in shifts:
        actual = mask[tuple(((points + t) % mask.shape).T)].sum()
        assert counts[t] == actual
    hist = np.bincount(counts.ravel())
    cumulative = np.cumsum(hist)
    quantiles = [int(x) for x in np.searchsorted(cumulative, counts.size*np.array([.05,.5,.95]))]
    observed = int(counts[0,0,0])
    return dict(positions=len(points), covered_cells=int(mask.sum()), aligned=observed,
                translations=int(counts.size), mean=float(counts.mean()),
                min=int(counts.min()), q05_q50_q95=quantiles, max=int(counts.max()),
                shifts_ge_aligned=int(hist[observed:].sum()), histogram=hist.tolist())


def proximity(left, right, distance, shape):
    """Degrees on both sides of the bipartite graph with periodic distances."""
    trees = [cKDTree(p, boxsize=shape) for p in (left, right)]
    neighbours = trees[0].query_ball_tree(trees[1], distance+1.e-10)
    l = np.array([len(row) for row in neighbours], dtype=int)
    q = np.zeros(len(right), dtype=int)
    for row in neighbours:
        if row:
            q[row] += 1
    assert l.sum() == q.sum()
    isolated = sum(1 for row in neighbours if len(row) == 1 and q[row[0]] == 1)
    def classify(n):
        return dict(zero=int((n==0).sum()), one=int((n==1).sum()), several=int((n>1).sum()))
    return dict(edges=int(l.sum()), unique_pairs=isolated, l=classify(l), q=classify(q)), (l,q)


def tests():
    selftest()
    np.testing.assert_array_equal(sphere(4),OFFSETS)
    rng = np.random.default_rng(451)
    shape = (9,10,11)
    offsets = sphere(2)
    fields = rng.normal(size=(4,*shape))
    fields[0] = np.exp(fields[0])
    rho, rate = census(fields,.8,.5,offsets=offsets)
    expected = []
    for p in np.ndindex(shape):
        xyz = (p+offsets) % shape
        a = fields[(slice(None),*xyz.T)].T
        np.testing.assert_allclose([rho[p],rate[p]],
            [a[:,0].mean(),dilation(.8*offsets,a[:,1:],a[:,0],.5)["proper_over_H"]],
            atol=2.e-12,rtol=0)
        vals = rho[tuple(xyz.T)]
        if rho[p]>1 and rate[p]<1 and (vals>=rho[p]).sum()==1:
            expected.append(p)
    np.testing.assert_array_equal(peaks(rho,rate,offsets)[0],np.array(expected).reshape(-1,3))
    # A pair across the boundary, a one-to-many association, and two isolated sites.
    a = np.array([[0,3,4],[5,4,4],[4,9,9]])
    b = np.array([[8,3,4],[4,4,4],[6,4,4],[0,0,0]])
    stat,(l,q) = proximity(a,b,1,shape)
    np.testing.assert_array_equal(l,[1,2,0])
    np.testing.assert_array_equal(q,[1,1,1,0])
    assert stat["unique_pairs"] == 1
    for x,y in ((a,b),(b,a),(a,b[:0]),(a[:0],b)):
        summary = translation_reference(x,covered(y,sphere(1),shape),check_all=True)
        assert summary["aligned"] == len(x)-proximity(x,y,1,shape)[0]["l"]["zero"]
    flat = np.ones(shape)
    flat[0,1,2] = flat[-1,1,2] = 2
    assert not len(peaks(flat,flat*0,offsets)[0])


def maps(grid, stage, model, radius, prior, coords, ref):
    a, data, dx, hubble = grid
    assert a == ref["aexp"]
    offsets = sphere(radius)
    assert len(offsets) == {2:33,4:257,8:2109}[radius]
    rho,rate = census(data,dx,hubble,offsets=offsets)
    for name,p in coords.items():
        base = ref["sites"][name+"_"+str(radius)]
        np.testing.assert_allclose([rho[tuple(p)],rate[tuple(p)]],
            [base["mean_over_cosmic"],base["proper_over_H"]],atol=2.e-12,rtol=0)
    selected = (rho > 1) & (rate < 1)
    xyz, stats = peaks(rho,rate,offsets)
    stats.update(cells=int(selected.sum()), negative_D=int((rate < 0).sum()),
                 D_min=float(rate.min()), densest=np.unravel_index(rho.argmax(), SHAPE),
                 cells_near_boundary=int(((abs(rho-1) < 1.e-12) | (abs(rate-1)<1.e-12)).sum()))
    stats["densest"] = [int(i) for i in stats["densest"]]
    if radius == 4:
        old = prior["epochs"][stage][model]
        assert stats["cells"] == old["slower_and_dense"]
        assert stats["negative_D"] == old["contracting"]
        assert stats["densest"] == old["extrema"]["densest"]
        np.testing.assert_allclose(rate.min(),old["D"]["minimum"],rtol=0,atol=2.e-12)
    return (rho,rate,selected,xyz,stats)


def joint_distribution(l,q,stage):
    # Identical linear bins in Lambda CDM. The QUMOND width changes with epoch.
    span = .00015 if stage=="seed" else .08
    x = np.linspace(.85,1.15,241)
    y = 1+np.linspace(-span,span,241)
    hist = np.zeros((240,240),dtype=np.int64)
    for i in range(0,N,8):
        h = np.histogram2d(l[i:i+8].ravel(),q[i:i+8].ravel(),bins=(x,y))[0]
        hist += h.astype(np.int64)
    assert hist.sum()==N**3
    c = (l<1).astype(np.uint8) + 2*(q<1).astype(np.uint8)
    return dict(x=x.tolist(),y=y.tolist(),hist=hist.tolist(),
                neither_l_q_both=np.bincount(c.ravel(),minlength=4).tolist())

def state_table(left, right):
    code = left.astype(np.uint8)+2*right.astype(np.uint8)
    return code, np.bincount(code.ravel(),minlength=4).tolist()


def main():
    tests()
    coords,sites = regions()
    histories = read("region_history.json")
    coverage = read("coverage.json")
    reference = read("expansion.json")
    prior = read("census.json")
    assert coords == reference["centres"]
    stage1,lpath,qpath = Path("snapshots.txt").read_text().split()
    assert stage1 == "extend"
    results = dict(box_cMpc_h=25,side=N,anchors=coords,epochs={},transitions={})
    start_masks = {}
    initial_peaks = {}
    joint = {}
    with gzip.open("peaks.csv.gz","wt",newline="") as stream:
        out = csv.writer(stream)
        out.writerow(["epoch","radius","selected_in","x","y","z","opposite_neighbours",
                      "rho_l","D_l","rho_q","D_q"])
        for stage in ("seed",stage1):
            grids = {}
            for m,path in (("l",lpath),("q",qpath)):
                grids[m] = (initial_grid(m,sites) if stage=="seed" else
                            evolved_grid(Path(path),m,coverage[stage][m],histories[stage]["models"][m]))
            np.testing.assert_allclose(grids["l"][0],grids["q"][0],atol=1.e-13,rtol=0)
            epoch = dict(redshift=1/grids["q"][0]-1,scales={})
            for r in (2,4,8):
                fields = {m:maps(grids[m],stage,m,r,prior,coords,reference["epochs"][stage][m])
                          for m in ("l","q")}
                a,b = fields["l"],fields["q"]
                volume, counts = state_table(a[2],b[2])
                record = dict(l=a[4],q=b[4],neither_l_q_both=counts,matches={},
                              shifts={},anchor_fields={})
                for name,xyz in coords.items():
                    record["anchor_fields"][name] = [float(z[tuple(xyz)]) for z in (*a[:2],*b[:2])]
                if r==4:
                    earlier = prior["epochs"][stage]["paired"]
                    assert counts[-1] == earlier["both_slower_and_dense"]
                    joint[stage] = joint_distribution(a[1],b[1],stage)
                    assert sum(joint[stage]["neither_l_q_both"][1:3]) == earlier["opposite_sides_of_H"]
                if stage=="seed":
                    start_masks[r] = volume
                    initial_peaks[r] = (a[3],b[3])
                else:
                    t = np.bincount((4*start_masks[r]+volume).ravel(),minlength=16).reshape(4,4)
                    np.testing.assert_array_equal(t.sum(axis=1),
                        results["epochs"]["seed"]["scales"][r]["neither_l_q_both"])
                    np.testing.assert_array_equal(t.sum(axis=0),counts)
                    results["transitions"][r] = t.tolist()
                    record["at_initial_peaks"] = {}
                    for m,xyz in zip(("l","q"),initial_peaks[r]):
                        record["at_initial_peaks"][m] = np.bincount(
                            volume[tuple(xyz.T)],minlength=4).tolist()
                for distance in (r//2,2*r,r):
                    graph,degrees = proximity(a[3],b[3],distance,SHAPE)
                    record["matches"][distance] = graph
                    if distance!=r:
                        continue
                    for model,x,y,n in (("l",a[3],b[3],degrees[0]),("q",b[3],a[3],degrees[1])):
                        ref = translation_reference(x,covered(y,sphere(r),SHAPE))
                        assert ref["aligned"] == int((n>0).sum())
                        record["shifts"][model] = ref
                        for p,k in zip(x,n):
                            out.writerow([stage,r,model,*p,k,*[u[tuple(p)] for u in (*a[:2],*b[:2])]])
                print(stage,r,counts,graph,flush=True)
                epoch["scales"][r] = record
                del a,b,fields
            results["epochs"][stage] = epoch
            del grids
    Path("catalogue.json").write_text(json.dumps(results,indent=2,allow_nan=False)+"\n")
    with gzip.open("joint.json.gz","wt") as stream:
        json.dump(joint,stream,allow_nan=False)


if __name__=="__main__":
    main()
