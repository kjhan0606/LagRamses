"""Check owner-only AMR coverage and velocity jumps across every coarse/fine face."""
import json
from pathlib import Path
import h5py
import numpy as np
from astra_velocity_swap import header, data, leaves, topology, names
from lcdm_g205_spatial_refinement_z49 import read_grid_keys, verify_nested_mesh, CHILD_BITS

info = json.loads(Path("matched/swap.json").read_text())
shift = np.array(info["shift_kms"])


def load(f, lev):
    root = Path("matched", f"ic{lev}")
    _, h = header(root / "ic_deltab")
    origin = np.rint(np.array(h[4:7])/h[3]).astype(int)
    keep = leaves(f, lev, h)
    assert topology(keep) == info["levels"][str(lev)]["leaf_hash"]
    fields = [[data(Path(d, f"ic{lev}", k), h).T for k in names] for d in ("raw", "matched")]
    return origin, keep.T, fields


def index(x, grid):
    local = x-grid[0]
    assert (local >= 0).all() and (local < grid[1].shape).all()
    return tuple(local.T)


def jumps(parent, fine, keys, lev):
    size = 2**(lev-1)
    count = 0
    sums = np.zeros(3)
    largest = 0.
    for start in range(0,len(keys),65536):
        p = np.column_stack(np.unravel_index(keys[start:start+65536], (size,)*3))
        assert not parent[1][index(p,parent)].any()
        for axis in range(3):
            for sign in (-1,1):
                neighbor = p.copy()
                neighbor[:,axis] = (neighbor[:,axis]+sign)%size
                use = parent[1][index(neighbor,parent)]
                if not use.any():
                    continue
                bits = CHILD_BITS[CHILD_BITS[:,axis] == int(sign>0)]
                inside = (2*p[use,None,:]+bits).reshape(-1,3)
                fi = index(inside,fine)
                ci = index(neighbor[use],parent)
                assert fine[1][fi].all(), "unbalanced face"
                count += len(inside)
                for j in range(3):
                    coarse,child = [[arr[j][idx].astype(float) for arr in grid[2]]
                                    for grid,idx in ((parent,ci),(fine,fi))]
                    before,after = [v-np.repeat(c,4) for c,v in zip(coarse,child)]
                    change = after-before
                    # A common boost cancels except for independent float32 rounding.
                    for old,new in (coarse,child):
                        np.testing.assert_array_equal(new,(old+shift[j]).astype("<f4"))
                    bound = (np.spacing(abs(child[1]).astype("<f4")).astype(float)
                             + np.repeat(np.spacing(abs(coarse[1]).astype("<f4")).astype(float),4))/2
                    assert (abs(change) <= bound+1e-13).all()
                    largest = max(largest,float(abs(change).max()))
                    sums += [before@before,after@after,change@change]
    assert count>0 and count%4==0 and sums[0]>0
    return dict(subfaces=count,raw_rms_kms=np.sqrt(sums[0]/count),
                matched_rms_kms=np.sqrt(sums[1]/count),change_rms_kms=np.sqrt(sums[2]/count),
                relative_change_norm=np.sqrt(sums[2]/sums[0]),max_component_change_kms=largest)


report = {}
with h5py.File("mesh.h5") as f:
    keys,_ = read_grid_keys(f,8)
    assert len(keys)==128**3
    parent = load(f,8)
    volume = parent[1].sum()/8**8
    for lev in range(9,15):
        keys,_ = read_grid_keys(f,lev)
        verify_nested_mesh(f,lev,keys)
        fine = load(f,lev)
        volume += fine[1].sum()/8**lev
        report[lev] = jumps(parent,fine,keys,lev)
        parent = fine
    assert volume==1 and not f["amr/level_14/son_flag"][:].any()
print(json.dumps(dict(volume=volume, interfaces=report,shift_kms=shift.tolist(),
    scope="GRAFIC velocities on the specified snapshot topology. No evolution or force accuracy test."),
    indent=2,allow_nan=False))
