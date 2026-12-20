"""Probe a uniform Newtonian external acceleration in the m11b QUMOND source."""
import csv
import sys
import numpy as np

sys.path.insert(0, ".")
from native import A0, SI, assign, check, field_at, frame, poisson, unit, write
from reference import discrete_reference
from stencil import force_on_slab


def source(phi, dx, external):
    # Add the same vector to all three components before applying nu.
    # The constant external flux drops out of the periodic divergence.
    n = len(phi)
    assert n % 8 == 0
    rhs = np.zeros_like(phi)
    yz = np.arange(-3, n+3) % n
    for j in range(0, n, 8):
        tile = phi[np.ix_(np.arange(j-3, j+11) % n, yz, yz)]
        g = [force_on_slab(tile, k, dx=dx)+external[k] for k in range(3)]
        norm = np.sqrt(sum(v*v for v in g))
        excess = 0.5*(np.sqrt(1.+4./np.maximum(norm/A0, 1.e-30))-1.)
        for k, v in enumerate(g):
            v *= excess
            low = [slice(1, -1)]*3
            high = low.copy()
            low[k], high[k] = slice(None, -2), slice(2, None)
            rhs[j:j+8] += (v[tuple(low)]-v[tuple(high)])/(2*dx)
    assert abs(rhs.sum()) < 1.e-11*np.abs(rhs).sum()
    return rhs


def regression():
    check()
    n, dx = 32, .25
    rho = np.random.default_rng(2403).random((n, n, n))*1.e3
    ext = A0*np.array([-.03, .01, .003])
    base = poisson(4*np.pi*rho, dx)
    pos = (np.indices(rho.shape).reshape(3, -1).T-(n-1)/2)*dx
    target = discrete_reference(rho, dx, A0, ext)[1].reshape(3, -1).T
    q = base+poisson(source(base, dx, ext), dx)
    error = np.linalg.norm(field_at(q, dx, pos)-target)/np.linalg.norm(target)
    assert error < 1.e-11, error
    print("external relative error", error, flush=True)


def radial(vec, directions):
    assert vec.shape[1:] == directions.shape
    return -(vec*directions).sum(axis=-1).mean(axis=-1)


if __name__ == "__main__":
    regression()
    n, length = [(256, 64.), (384, 96.), (512, 64.)][int(sys.argv[1])]
    dx = length/n
    with np.load("m11b_native.npz", allow_pickle=False) as z:
        gas, star = z["gas"], z["star"]
    with open("extended.csv") as f:
        ref = {float(r["radius"]): r for r in csv.DictReader(f)
               if r["halo"] == "m11b" and int(r["n"]) == n}
    pairs = [(7.75, 9.75), (7.75, 10.25), (8.25, 10.25)]
    radii = sorted(set(sum(pairs, ())))
    normal = frame(gas, 10.)
    e1 = unit(np.cross(normal, np.eye(3)[np.argmin(abs(normal))]))
    e2 = np.cross(normal, e1)
    theta = np.arange(512)*2*np.pi/512
    rays = np.cos(theta[:, None])*e1+np.sin(theta[:, None])*e2
    tangents = np.cross(normal, rays)
    points = (np.array(radii)[:, None, None]*rays).reshape(-1, 3)
    parts = np.vstack([gas[:, :4], star[:, :4]])
    base = poisson(assign([parts], n, dx), dx, .25)
    bar = field_at(base, dx, points).reshape(len(radii), -1, 3)
    np.testing.assert_allclose(radial(bar[:, ::2], rays[::2])*SI, [float(ref[r]["bar"]) for r in radii], rtol=1.e-8, atol=0.)
    cases = [("none", 0., np.zeros(3))]
    for strength in (.003, .03, .1):
        for label, axis in [("normal", normal), ("x", e1), ("y", e2)]:
            for sign in (1, -1):
                cases.append((label, sign*strength, sign*strength*A0*axis))
    profiles, contrasts = [], []
    for label, strength, ext in cases:
        q = base+poisson(source(base, dx, ext), dx)
        # Work in the accelerating frame of the particles sourcing gravity.
        bulk = parts[:, 3]@field_at(q, dx, parts[:, :3])/parts[:, 3].sum()
        vec = field_at(q, dx, points).reshape(len(radii), -1, 3)-bulk
        del q
        mean = radial(vec, rays)
        half = radial(vec[:, ::2], rays[::2])
        assert np.all(mean > 0) and np.all(half > 0)
        if label == "none":
            np.testing.assert_allclose(half*SI, [float(ref[r]["Q"]) for r in radii], rtol=1.e-8, atol=0.)
        tang = np.sqrt(np.mean(((vec*tangents).sum(axis=-1))**2, axis=1))/mean
        spread = (vec*rays).sum(axis=-1).std(axis=1)/mean
        tags = dict(n=n, length=length, axis=label, external=strength)
        for i, r in enumerate(radii):
            profiles.append(dict(**tags, radius=r, bar=radial(bar, rays)[i]*SI, Q=mean[i]*SI,
                                 bulk=np.linalg.norm(bulk)*SI, tangential_rms=tang[i],
                                 radial_rms=spread[i], external_x=ext[0]/A0, external_y=ext[1]/A0,
                                 external_z=ext[2]/A0))
        for a, b in pairs:
            i, j = radii.index(a), radii.index(b)
            total = np.log10(float(ref[b]["total"])/float(ref[a]["total"]))
            dbar = np.log10(radial(bar, rays)[j]/radial(bar, rays)[i])
            assert abs(dbar) <= .03 and total < 0.
            contrasts.append(dict(**tags, a=a, b=b, bar=dbar, total_256angles=total,
                                  Q=np.log10(mean[j]/mean[i]), Q_256angles=np.log10(half[j]/half[i]),
                                  max_tangential_rms=max(tang[i], tang[j]), max_radial_rms=max(spread[i], spread[j])))
        print(n, label, strength, flush=True)
    write("profiles", profiles)
    write("contrasts", contrasts)
    print("FIRE_ENV_VERIFIED")
