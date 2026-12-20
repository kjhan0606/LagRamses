"""Static lagRamses composite gravity for the two baryon maps from the matched m11b test."""
import csv
import subprocess
import sys

import numpy as np
from scipy import fft
from scipy.ndimage import fourier_gaussian
sys.path.insert(0, ".")
from uniform import A0, G, SI, assign, frame, unit, write


def read(name):
    with open(name+".csv") as f:
        return list(csv.DictReader(f))


def mesh():
    # Construct integer leaf coordinates. Radial buffers exceed one coarse
    # cell diagonal at every interface and the annulus is inside the level-8 ball.
    cells = np.indices((32,)*3).reshape(3,-1).T
    offsets = np.indices((2,)*3).reshape(3,-1).T
    groups = {}
    for lev in range(5, last+1):
        coord = ((cells+.5)/2**lev-.5)*box
        r = np.linalg.norm(coord, axis=1)
        z = coord @ normal
        if lev == last:
            refine = np.zeros(len(cells), bool)
        elif lev < 8:
            refine = r < {5:24., 6:17., 7:12.}[lev]
        else:
            cyl = np.linalg.norm(coord-z[:,None]*normal, axis=1)
            refine = (cyl >= 7.) & (cyl <= 11.) & (abs(z) < .875)
        groups[lev] = cells[~refine]
        cells = (2*cells[refine,None,:] + offsets).reshape(-1,3)
    assert len(cells) == 0
    return groups


def newton_source(mode):
    # Identical 512^3 input to the uniform-grid calculations. Only the
    # subsequent volume averaging and the field operator change.
    if mode == "disc":
        initial = assign(pieces, 512, dx)
    else:
        initial = np.empty((512,)*3)
        shells = read("shells")
        values = np.r_[[float(t["fitted"])/int(t["count"]) for t in shells],0.]*(4*np.pi*G/dx**3)
        edges = np.array([float(t["end"]) for t in shells])
        x2 = ((np.arange(512)-255.5)*dx)**2
        yz = x2[:,None]+x2[None,:]
        for j in range(512):
            initial[j] = values[np.searchsorted(edges**2, yz+x2[j])]
    np.testing.assert_allclose(initial.sum()*dx**3/(4*np.pi*G), mass, rtol=1.e-9)
    freq = fft.rfftn(initial, workers=1)
    del initial
    fourier_gaussian(freq, .25/dx, n=512, axis=-1, output=freq)
    density = fft.irfftn(freq, workers=1, overwrite_x=True)
    del freq
    # Dimensionless coordinates x/L, potential in (km/s)^2, coeff=1.
    # Source is L^2 times the physical Poisson RHS, acceleration is L times g.
    avg = {}
    for level in range(9,4,-1):
        if level in groups:
            avg[level] = density[tuple(groups[level].T)]
        if level > 5:
            k = 2**(level-1)
            density = density.reshape(k,2,k,2,k,2).mean(axis=(1,3,5))
    rhs = np.concatenate([avg[j] for j in groups])*box**2
    np.testing.assert_allclose(rhs @ volume, 4*np.pi*G*mass/box, rtol=1.e-9)
    return rhs


def sample(radius, field):
    grid = (radius*rays/box+.5)*n-.5
    index = np.floor(grid).astype(int)
    f = grid-index
    vectors = np.zeros_like(grid)
    for b in np.ndindex(2,2,2):
        key = np.ravel_multi_index(tuple((index+b).T), (n,)*3)
        chosen = order[np.searchsorted(ids, key)]
        np.testing.assert_array_equal(leaf_keys[chosen], key)
        vectors += field[chosen]*np.where(b, f, 1-f).prod(axis=1)[:,None]
    return -(vectors*rays).sum(axis=1).mean()*SI/box


last = int(sys.argv[1])
assert last in (8,9)
box, dx, n = 64., .125, 2**last
with np.load("m11b_native.npz", allow_pickle=False) as src:
    normal = frame(src["gas"], 10.)
    pieces = [src[k][:,:4] for k in ("gas","star")]
mass = sum(p[:,3].sum() for p in pieces)
e1 = unit(np.cross(normal,np.eye(3)[np.argmin(abs(normal))]))
e2 = np.cross(normal,e1)
theta = np.arange(256)*(2*np.pi/256)
rays = np.cos(theta[:,None])*e1+np.sin(theta[:,None])*e2
groups = mesh()
xyz = np.vstack([(v+.5)/2**k for k,v in groups.items()])
levels = np.concatenate([np.full(len(v),k,np.int32) for k,v in groups.items()])
volume = .125**levels
assert volume.sum() == 1. and 512 <= len(levels) <= 1000000
print("levels", [(k,len(v)) for k,v in groups.items()], "leaves", len(levels), flush=True)
leaf_keys = np.ravel_multi_index(tuple(groups[last].T), (n,)*3)
order = np.argsort(leaf_keys)
ids = leaf_keys[order]
radii = np.arange(7.5,10.501,.125)
for r in radii:
    sample(r, np.zeros_like(groups[last], dtype=float))
with open("leaves.bin","xb") as f:
    np.array([len(levels),last],np.int32).tofile(f)
    np.array([A0*box,1.]).tofile(f)
    levels.tofile(f)
    xyz.tofile(f)
    for mode in ("sphere","disc"):
        newton_source(mode).tofile(f)
        print(mode, "input ready", flush=True)
subprocess.run(["srun","--mpi=pmi2","-n1","./native"],check=True)
data = np.fromfile("forces.bin").reshape(2,2,len(levels),3)
assert np.isfinite(data).all()
reference = {(float(t["fraction"]),float(t["radius"])):t for t in read("curves")}
values = []
for j, mode in enumerate(("sphere","disc")):
    for r in radii:
        ref = reference[j,r]
        record = dict(mode=mode, level=last, radius=r, leaves=len(levels))
        for k,key in enumerate(("bar","Q")):
            g = sample(r,data[j,k,-len(ids):])
            assert g > 0
            record[key] = g
            record[key+"_ref"] = float(ref[key])
            record[key+"_error"] = g/float(ref[key])-1.
        values.append(record)
write("measure",values)
print("FIRE_COMPOSITE_VERIFIED")
