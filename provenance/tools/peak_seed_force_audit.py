"""Independent shell quadrature, cell integration and final GRAFIC rounding bounds."""
from itertools import product
import json
from pathlib import Path
import struct
import numpy as np

a = .01007596192292711
mpc = 3.08e22
dx = a*100*mpc/.6736/16384
pc = 3.085677581491367e16
unit = 1.5*.0493017*(67360/mpc)**2*dx/a**3
radii = [365, 729, 1000]
outer = 1458*pc/dx
idx = np.array(list(product(range(-16, 16), repeat=3)))
idx = idx[(idx[:, 0] >= 0) & (np.linalg.norm(idx+.5, axis=1) <= outer+np.sqrt(3)/2)]
assert outer < 16
norm = np.linalg.norm


def read(model, root=".", centre=(8224,8224,8224), *, field="ic_deltab", padding=0):
    assert field in ("ic_deltab", "ic_velbx", "ic_velby", "ic_velbz")
    path = Path(root, model, "ic14", field)
    with path.open("rb") as f:
        marker, nx, ny, nz, cell, x, y, z, ai, om, ol, hub, ob, end = struct.unpack("<4i9fi", f.read(56))
    assert marker == end == 48
    np.testing.assert_allclose(om+ol, 1., rtol=1e-6)
    np.testing.assert_allclose([ai, om, hub, ob], [.01, .315 if model=="l" else .0493017, 67.36, .0493017],
                               rtol=1e-6)
    offset = np.array([x,y,z])/cell
    np.testing.assert_allclose(offset, offset.round(), atol=.002, rtol=0)
    centre = np.asarray(centre)
    assert centre.shape==(3,) and np.issubdtype(centre.dtype,np.integer)
    start = centre-offset.round().astype(int)
    assert isinstance(padding, int) and padding >= 0
    radius = 64 + padding
    assert np.all(start>=radius) and np.all(start+radius <= [nx,ny,nz])
    planes = np.memmap(path, mode="r", dtype="<f4", offset=56, shape=(nz, nx*ny+2))
    assert np.all(planes[:, [0,-1]].view("<i4") == nx*ny*4)
    grid = planes[:,1:-1].reshape(nz,ny,nx).transpose(2,1,0)
    return grid[tuple(slice(i-radius,i+radius) for i in start)].copy()


def weights(order):
    # Five radial nodes integrate r^2(1-r^2)^3 exactly within the support.
    nodes, radial = np.polynomial.legendre.leggauss(5)
    t = (nodes+1)/2
    def integral(s):
        u = s[:,None]*t
        return s*((u*u*(1-u*u)**3)@radial)
    normalization = integral(np.ones(1))[0]
    nodes, w = np.polynomial.legendre.leggauss(order)
    result = np.zeros((len(idx), 3, 3))
    for j in product(range(order), repeat=3):
        p = idx+.5+nodes[list(j)]/2
        d = norm(p,axis=1)
        def mass(r):
            return integral(np.minimum(d/r,1.))/normalization
        m = mass(outer)
        for i, r in enumerate(radii):
            result[:,i,:] += (np.prod(w[list(j)])/8)*p*((mass(r*pc/dx)-m)/d**3)[:,None]
    return result.reshape(len(idx),9)*unit/(4*np.pi)


def evaluate(grid, mat):
    err = .5*np.maximum(np.nextafter(grid,np.float32(np.inf))-grid,
                        grid-np.nextafter(grid,np.float32(-np.inf))).astype(float)
    v, bound = [], []
    for pos in product(range(16,113,16), repeat=3):
        lo, hi = tuple((np.array(pos)-1-idx).T), tuple((pos+idx).T)
        v.append((grid[hi].astype(float)-grid[lo])@mat)
        bound.append((err[hi]+err[lo])@abs(mat))
    return [np.array(x).reshape(343,3,3) for x in (v,bound)]


if __name__ == "__main__":
    ref = json.loads(Path("reference.json").read_text())
    grids = {b:read(b) for b in "ql"}
    out = {}
    prev = {}
    for order in (1, 2, 4, 6):
        mat = weights(order)
        row = out[order] = {}
        values = {b:evaluate(grid,mat) for b,grid in grids.items()}
        for i, r in enumerate(radii):
            rec = row[r] = {}
            for b, (v, bound) in values.items():
                x = v[:,i]
                rms = norm(x)/np.sqrt(len(x))
                if order == 1:
                    np.testing.assert_allclose(rms,ref[str(r)][b]["initial_rms"],rtol=2e-6,atol=0)
                rec[b] = dict(rms=rms, rounding_bound=norm(bound[:,i])/norm(x),
                              change=None if order==1 else norm(x-prev[b,r])/norm(x))
                prev[b,r] = x
            rec["ratio"] = rec["q"]["rms"]/rec["l"]["rms"]
    print(json.dumps(out,indent=2,allow_nan=False))
