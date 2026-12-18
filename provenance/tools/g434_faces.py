"""Localize changes of gas contrast across actual L8-L9 faces at fixed positions."""
import json
from pathlib import Path
import sys

import h5py
import numpy as np

from g434_matched_density import snapshot_density
from g434_matched_thermal import N, refmap, CHILD_BITS, grid_parent_coordinates


def hierarchy(path):
    with h5py.File(path) as h:
        child = h["amr/level_9"]
        xyz = np.column_stack([child[f"xg_{i}"][:] for i in (1,2,3)])
        refined = np.zeros((N,)*3, dtype=bool)
        refined[tuple(grid_parent_coordinates(xyz,9).T)] = True
        assert refined.sum() == len(xyz)
        # Cross-check child grid centres with independently stored parent flags.
        parent = h["amr/level_8"]
        xyz = np.column_stack([parent[f"xg_{i}"][:] for i in (1,2,3)])
        centres = grid_parent_coordinates(xyz,8)
        flags = parent["son_flag"][:].reshape(-1,8)
        assert len(centres) == len(flags) == N**3//8
        assert np.all(np.isin(flags, (0,1))) and flags.sum() == refined.sum()
        for col, offset in enumerate(CHILD_BITS):
            np.testing.assert_array_equal(refined[tuple((2*centres+offset).T)], flags[:,col])
        return refined


def stencils(refined):
    # Position 0 is the refined cell, position 1 the unrefined neighbour.
    groups = []
    total = 0
    for axis in range(3):
        for direction in (-1,1):
            hit = refined & ~np.roll(refined,-direction,axis=axis)
            total += int(hit.sum())
            hit &= np.roll(refined,direction,axis=axis)
            hit &= ~np.roll(refined,-2*direction,axis=axis)
            origin = np.argwhere(hit)
            step = direction*np.eye(3,dtype=int)[axis]
            groups.append((origin[:,None,:]+np.arange(-1,3)[None,:,None]*step)%N)
    points = np.concatenate(groups)
    assert len(points) and (refined[tuple(points.transpose(2,0,1))] == [1,1,0,0]).all()
    return points, total


def profile(x):
    d = np.diff(x,axis=1)
    excess = d[:,1] - .5*(d[:,0]+d[:,2])
    rms = np.sqrt(np.mean(d**2,axis=0))
    return dict(mean_step=d.mean(axis=0).tolist(), rms_step=rms.tolist(),
                boundary_over_flanks=rms[1]/np.sqrt(np.mean(rms[[0,2]]**2)),
                excess_rms=np.sqrt(np.mean(excess**2)), mean_excess=excess.mean())


def run():
    ref = json.loads(Path("baseline.json").read_text())
    region = refmap(Path("mask"))[0].astype(bool)
    refined = hierarchy(sys.argv[1])
    coords, count = stencils(refined)
    report = dict(refined_cells=int(refined.sum()), mask_cells=int(region.sum()),
                  common_cells=int((refined & region).sum()), faces=count, stencils=len(coords))
    sample = {}
    for i, model in enumerate(("Q","N")):
        for j, epoch in enumerate(("start","end")):
            path = sys.argv[1+2*i+j]
            if i or j:
                np.testing.assert_array_equal(hierarchy(path), refined)
            field, h = snapshot_density(path)
            for key, value in ref[model][epoch].items():
                np.testing.assert_allclose(h[key], value, atol=0, rtol=1e-10)
            sample[model+epoch] = field[tuple(coords.transpose(2,0,1))]
    q = sample["Qend"]-sample["Qstart"]
    n = sample["Nend"]-sample["Nstart"]
    report.update(Q=profile(q), N=profile(n), difference=profile(q-n))
    np.savez_compressed("stencils.npz", xyz=coords.astype(np.uint8), Q=q, N=n)
    print(json.dumps(report,indent=2,allow_nan=False))


if __name__ == "__main__":
    run()
