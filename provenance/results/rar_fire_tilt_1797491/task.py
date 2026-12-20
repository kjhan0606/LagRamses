"""How much of the apparent vertical motion is consistent with a tilted gas disc?"""
import sys
import numpy as np
from scipy.ndimage import gaussian_filter

sys.path.insert(0, ".")
from motion import (read, frame, unit, write, evaluate, ell,
                    ri, ro, radii, ix, law, rms)

# Spherical shell assignments are invariant to the choice of normal.
# Use neutral mass and the same fixed centre and systemic velocity throughout.
def planes(gas, w, normal, width, host):
    p, v = gas[:, :3], gas[:, 4:7]
    bins = (np.linalg.norm(p, axis=1)/width).astype(int)
    nshell = bins.max()+1
    angmom = np.cross(p, v)
    def total(z):
        return np.bincount(bins, weights=w*z, minlength=nshell)
    count = total(w)
    mass = total(1.)
    neff = np.divide(mass**2, count, out=np.zeros_like(count), where=count>0.)
    cov = np.stack([total(p[:, i]*p[:, j]) for i in range(3) for j in range(3)], axis=1).reshape(-1, 3, 3)
    eig, axes = np.linalg.eigh(cov)
    spin = np.stack([total(t) for t in angmom.T], axis=1)
    good = (neff >= 100) & (np.linalg.norm(spin, axis=1) > 0) & (eig[:, 1] > 0)
    spin[~good] = normal
    spin = unit(spin)
    shape = axes[:, :, 0].copy()
    shape[shape@normal < 0] *= -1.
    shape[~good] = normal
    def tilt(z):
        return np.rad2deg(np.arccos(np.clip(z, -1, 1)))
    for i in range(nshell):
        shells.append(dict(host=host, width=width, rlo=width*i, rhi=width*(i+1),
                           neff=neff[i], weight=mass[i], used=int(good[i]),
                           minor_to_middle=np.sqrt(max(0., eig[i, 0])/eig[i, 1]) if good[i] else "",
                           spin=tilt(spin[i]@normal) if good[i] else "",
                           shape=tilt(shape[i]@normal) if good[i] else "",
                           axis_gap=tilt(abs(spin[i]@shape[i])) if good[i] else ""))
    return {"shape": shape[bins], "spin": spin[bins]}, good[bins]


def kernel(gas, w, normal, deg, beam, dx):
    pa, inc = np.deg2rad([deg, 60.])
    s, c = np.sin(inc), np.cos(inc)
    e = unit(np.cross(normal, np.eye(3)[np.argmin(abs(normal))]))
    X = np.cos(pa)*e+np.sin(pa)*np.cross(normal, e)
    Y = np.cross(normal, X)
    los = s*Y+c*normal
    n = round(44/dx)
    axis = dx*(np.arange(n)-(n-1)/2)
    R = np.hypot(axis[:, None], axis[None, :]/c)
    f = s*axis[:, None]/R
    p = gas[:, :3]
    ii, jj = [np.floor(t/dx+n/2).astype(int) for t in (p@X, p@(c*Y-s*normal))]
    assert min(ii.min(), jj.min())>=0 and max(ii.max(), jj.max()) < n
    def blur(x):
        return gaussian_filter(x, (0., beam/(dx*2.354820045), beam/(dx*2.354820045)),
                               mode="constant", truncate=4.)
    masks = (np.floor(R*2).astype(int)[None]-1) == ix[:, None, None]
    factors = blur(np.concatenate([masks*f, masks*f*f]))[:, ii, jj]*w
    return los, factors[:4]/factors[4:].sum(axis=1)[:, None]


def split(gas, axis):
    p, v = gas[:, :3], gas[:, 4:7]
    h = np.sum(p*axis, axis=1)
    radial = unit(p-axis*h[:, None])
    tangent = np.cross(axis, radial)
    pieces = [vec*np.sum(vec*v, axis=1)[:, None] for vec in (tangent, radial, axis)]
    np.testing.assert_allclose(sum(pieces), v, rtol=0, atol=1.e-8)
    return pieces


def slope_change(vel, L, g):
    factor = np.divide(np.log1p((g-L)/L), g-L, out=1./L, where=g != L)*(2/np.log(10.))
    z = vel*factor
    return (z[..., ro]-z[..., ri])@ell/(ell@ell)


shells, out, slopes = [], [], []
for host in ("m11c", "m11v"):
    with np.load(host+".npz", allow_pickle=False) as raw:
        gas = raw["gas"]
    w = gas[:, 3]*gas[:, 7]
    normal = frame(gas, 10.)
    original = split(gas, normal)
    refs = {(int(t["angle"]), float(t["beam"])): t for t in read("slopes")
            if t["host"] == host and float(t["dx"]) == .1}
    # Keep the original sky rings and estimator. Change only the velocity decomposition.
    angles = range(0, 360, 45)
    for width in (1., .5, 2.):
        axes, use = planes(gas, w, normal, width, host)
        axes["fixed"] = normal
        pieces = {k: split(gas, axis) if k != "fixed" else original for k, axis in axes.items()}
        for deg in angles:
            if width != 1. and (host != "m11c" or deg != 45):
                continue
            for beam in (1., 2.):
                ref = refs[deg, beam]
                prior = [t for t in read("rings") if t["host"] == host and float(t["dx"]) == .1
                         and int(t["angle"]) == deg and float(t["beam"]) == beam]
                np.testing.assert_array_equal([float(t["radius"]) for t in prior], radii[ix])
                L, Q, g = [np.array([float(t[k]) for t in prior]) for k in law]
                los, fit = kernel(gas, w, normal, deg, beam, .1)
                np.testing.assert_allclose(fit@(gas[:, 4:7]@los), g, atol=1.e-9, rtol=0)
                missing = np.max(np.abs(fit[:, ~use]).sum(axis=1)/np.abs(fit).sum(axis=1))
                d, beta = evaluate(np.stack([L,Q,g]))
                for name, group in pieces.items():
                    dv = np.stack([fit@(vec@los) for vec in group])
                    np.testing.assert_allclose(dv.sum(axis=0), g, atol=1.e-9, rtol=0)
                    terms = dv.copy()
                    terms[0] -= L
                    effects = slope_change(terms, L, g)
                    # Split the component vertical in the original disc frame
                    # according to which local velocity component supplies it.
                    vert = np.stack([(los@normal)*(fit@(vec@normal)) for vec in group])
                    apparent = slope_change(vert, L, g)
                    np.testing.assert_allclose(apparent.sum(), float(ref["vertical"]), atol=1.e-10, rtol=0)
                    np.testing.assert_allclose(effects.sum(), beta[2]-beta[0], atol=1.e-10, rtol=0)
                    if name == "fixed":
                        np.testing.assert_allclose(effects, [float(ref[k]) for k in ("azimuthal","radial","vertical")],
                                                   atol=1.e-10, rtol=0)
                    key = dict(host=host, width=width, angle=deg, beam=beam, axis=name, regular=ref["regular"])
                    out.append(dict(**key, fallback_weight=missing, gas=beta[2], total=beta[0], Q=beta[1],
                                    az=effects[0], rad=effects[1], vert=effects[2],
                                    fixed_z_from_az=apparent[0], fixed_z_from_rad=apparent[1],
                                    fixed_z_from_vert=apparent[2]))
                    for tag, val in (("all",g), ("rotation",dv[0]), ("in_plane",dv[0]+dv[1]),
                                     ("no_radial",dv[0]+dv[2])):
                        row = dict(**key, motions=tag, positive=int(val.min()>0), slope="", err_total="", err_Q="")
                        if row["positive"]:
                            measured, slope = evaluate(val)
                            row.update(slope=slope, err_total=rms(measured-d[0]), err_Q=rms(measured-d[1]))
                        slopes.append(row)
        print(host, width, flush=True)
assert len(out) == 3*(2*8*2+2*2) and len(slopes) == 4*len(out)
write("shells", shells)
write("components", out)
write("curves", slopes)
print("FIRE_TILT_VERIFIED")
