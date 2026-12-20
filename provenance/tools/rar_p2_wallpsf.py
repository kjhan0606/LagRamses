"""At fixed density and masks, isolate the angular response of the J124433 contrast."""
import sys
import numpy as np
from scipy.signal import fftconvolve

sys.path.insert(0, ".")
from fixed import PRIORS, read, write
from radial import setup, ins

name = "WALLABY J124433-021916"
entry, = [r for r in read("rings") if r["name"] == name]
row, = [r for r in read("selection") if r["name"] == name and r["prior"] == PRIORS[0]]
field, data, _, radial, view, _, _ = setup(entry, float(row["strength"]))
geo, = [t for t in read("DR1_geo") if t["name"] == name and t["variant"] == "r_outer"]
distance, cosine, _ = ins.geometry(data["east"], data["north"], geo)
f = np.load("force.npz", allow_pickle=False)
op = np.load("operator.npz", allow_pickle=False)
idx = row["index"]
np.testing.assert_allclose(radial, op["radial"+idx], atol=1.e-10)
np.testing.assert_allclose(view, op["view"+idx], atol=1.e-10)
ny, nx = data["image"].shape
beam = field["beam"]
oldpsf, pad = ins.kernel(data)
m = ins.OVERSAMPLE
shape = ((ny+2*pad)*m, (nx+2*pad)*m)
original = [t for t in read("old") if t["name"] == name and float(t["inner"]) == 1.5 and float(t["outer"]) == 2.5]
assert len(original) == 4
support = []
rows = []
for fraction in (1., .8, .6, .5, .4, .3, .2, 0.):
    alt = data.copy()
    for key in ("beam_major", "beam_minor"):
        alt[key] *= fraction
    kernel = ins.kernel(alt)[0] if fraction else np.ones((1, 1))
    assert kernel.shape[0] <= oldpsf.shape[0]
    def image(values):
        # Use the original support, intrinsic intensity and pixel integration
        # for every PSF. Recover its positions from the original geometry.
        grid = np.zeros(shape)
        grid[take] = field["intensity"]*values
        arr = fftconvolve(grid, kernel, mode="same")
        crop = arr[pad*m:(ny+pad)*m, pad*m:(nx+pad)*m]
        return crop.reshape(ny, m, nx, m).mean(axis=(1, 3))

    if fraction == 1.:
        # The supplied convolution is a checked closure over the original
        # map. Rebuild the screen explicitly using the same gas profile.
        from transfer import image as source
        _, _, (src, _, gas, _) = source(entry)
        yy, xx = np.indices(shape)
        east, north = ins.offsets(data["wcs"], (xx+.5)/m-pad-.5, (yy+.5)/m-pad-.5,
                                  float(src["ra"]), float(src["dec"]))
        sr, _, _ = ins.geometry(east, north, geo)
        profile = gas[float(row["strength"])]
        r, density = np.array(sorted((float(p["radius_arcsec"]), float(p["sigma_hi_msun_pc2"]))
                                     for p in profile)).T
        take = (np.interp(sr, r, density, right=0.) > 0)&(sr < float(src["supported_radius_arcsec"])+beam)
        np.testing.assert_allclose(sr[take]/beam, radial, atol=1.e-10)
        for v in (np.ones_like(radial), view, radial*view):
            np.testing.assert_allclose(image(v), field["convolve_emission"](v), atol=1.e-10)

    light = image(np.ones_like(view))
    flat = image(view)
    for width in (1., .5):
        weights = []
        for j, center in enumerate((1.5, 2.5), 1):
            valid = data["valid"] & (distance >= (center-width/2)*beam) & (distance < (center+width/2)*beam)
            assert valid.sum() >= 4 and light[valid].min() > 0
            mid = np.average(cosine[valid], weights=light[valid])
            weight = np.where(valid, cosine-mid, 0.)
            norm = (weight*flat).sum()
            assert norm > 0
            weight /= norm
            np.testing.assert_allclose((weight*light).sum(), 0., atol=1.e-9)
            if fraction == width == 1.:
                ref = field["weights"][j]
                np.testing.assert_allclose(weight, ref/(ref*flat).sum(), atol=1.e-9)
            weights.append(weight)
            support.append(dict(psf=fraction, width=width, center=center, pixels=valid.sum(),
                                effective=(weight*image(radial*view)).sum()))
        for ref in original:
            key = idx+"_"+ref["prior"]+"_"+ref["mesh"]
            q = np.interp(radial, np.r_[0., f["radius"]], np.r_[0., f[key][1]])
            velocity = np.sqrt(q*radial)
            first = image(view*velocity)
            u, v = [(w*first).sum() for w in weights]
            delta = 2*np.log10(v/u)+np.log10(1.5/2.5)
            if fraction == width == 1.:
                np.testing.assert_allclose(delta, float(ref["smooth_light_Q"]), atol=1.e-10)
            rows.append(dict(psf=fraction, arcsec=fraction*beam, width=width, prior=ref["prior"],
                             mesh=ref["mesh"], D=delta, intrinsic=ref["Q"]))
write("predictions", rows)
write("support", support)
print("J124433_PSF_VERIFIED")
