"""Three-ring NGC 2403 diagnostic for the native composite force solver."""
import json
from pathlib import Path
import sys

import numpy as np
from scipy.interpolate import RegularGridInterpolator

KPC = 3.0856775814913673e21
r = np.array([1.77, 2.18, 2.57])
u = np.log(r[1]/r[0])/np.log(r[2]/r[0])
weights = np.array([u-1, 1, -u])
c = json.loads(Path("source_contract.json").read_text())
T = json.loads(Path("units.json").read_text())["newtonian_fields"][0]["unit_time_s"]
L, D = c["unit_length_cm"], c["unit_density_g_cm3"]
np.testing.assert_allclose([L/KPC, T*T*D*6.6743e-8], [64, 1], rtol=1e-6)
assert c["stellar_mass_to_light"] == .5
archive = json.loads(Path("uniform.json").read_text())


def prepare():
    # Each coarse cell integrates the same column mass as its children.
    x = (np.arange(1024)+.5)/2048
    radius = np.hypot(x[:, None], x[None, :])
    stars, gas = [np.loadtxt(f, skiprows=1) for f in ("star_profile_code.dat", "hi_profile_code.dat")]
    lo, hi = c["gas_taper_start_code"], c["gas_taper_end_code"]
    sigma = np.stack((np.interp(radius, *stars.T, right=0),
                      np.interp(radius, *gas.T)*np.clip((hi-radius)/(hi-lo), 0, 1)))
    hs = np.array([c["star_exp_scaleheight_code"], c["gas_exp_scaleheight_code"]])
    mass = 4*sigma.sum(axis=(1, 2))/2048**2 * (-np.expm1(-.5/hs))
    for entry in archive:
        if entry["dx_pc"] == 31.25:
            m = mass * [entry["ml"]/.5, 1] * (D*L**3/1.98847e33)
            np.testing.assert_allclose(m, entry["mass_msun"], rtol=1e-11)
    np.savetxt("source.txt", [[L, T, D, *hs, *mass]])
    with open("surface.bin", "xb") as stream:
        for level in range(4, 12):
            n = 2**(level-1)
            q = 1024//n
            mean = sigma.reshape(2, n, q, n, q).mean(axis=(2, 4))
            mean.transpose(0, 2, 1).astype("<f8").tofile(stream)


def measure(level, ml):
    dx = 2.**(-level)
    pc = 64000*dx
    ref = np.genfromtxt("uniform.csv", names=True, delimiter=",")
    halos = []
    for width in (125, 62.5, 31.25):
        rows = ref[(ref["ml"] == ml) & (ref["dx_pc"] == width) & np.isin(ref["radius_kpc"], r)]
        np.testing.assert_array_equal(rows["radius_kpc"], r)
        halos.append(rows["nfw_kms"]**2 - rows["baryon_kms"]**2)
        if width == pc:
            uniform = np.stack([rows[k] for k in ("baryon_kms", "qumond_kms", "nfw_kms")])
    assert np.all(np.array(halos) > 0)
    for h in halos[1:]:
        np.testing.assert_allclose(h, halos[0], rtol=1e-12)
    comparison, = [v for v in archive if v["ml"] == ml and v["dx_pc"] == pc]
    baseline = np.log10(uniform**2/r) @ weights
    np.testing.assert_allclose(baseline, [comparison[k] for k in ("bar","q","nfw")], atol=1e-13, rtol=0)

    a = np.loadtxt("plane.txt")
    assert np.isfinite(a).all() and a.shape[1] == 9
    x, y, z = [np.unique(a[:, i]) for i in range(3)]
    assert len(x)*len(y)*2 == len(a) == len(np.unique(a[:, :3], axis=0))
    np.testing.assert_array_equal(z, [-dx/2, dx/2])
    for axis in (x, y):
        np.testing.assert_array_equal(np.diff(axis), dx)
        assert axis[2]*L/KPC < -max(r) and axis[-3]*L/KPC > max(r)
    data = a[np.lexsort((a[:, 2], a[:, 1], a[:, 0])), 3:].reshape(len(x),len(y),2,6).mean(axis=2)
    potential = data[:, :, 4:]
    def difference(axis):
        def shift(n):
            return np.roll(potential, -n, axis=axis)
        return (8*(shift(1)-shift(-1)) - shift(2) + shift(-2))/(12*dx)
    fourth = np.stack([difference(0), difference(1)], axis=-1)
    native = data[:, :, :4].reshape(len(x),len(y),2,2)
    result = dict(ml=ml, dx_pc=pc, radii_kpc=r.tolist(), uniform_kms=uniform.tolist(),
                  uniform_gap_dex=baseline[1]-baseline[2], measurements=[])
    for label, field in (("native", native), ("fourth", fourth)):
        # Exclude every cell for which a fourth-order stencil would wrap.
        sample = RegularGridInterpolator((x[2:-2]*L/KPC,y[2:-2]*L/KPC), field[2:-2,2:-2])
        for n in (64, 1024):
            theta = np.arange(n)*2*np.pi/n
            direction = np.column_stack([np.cos(theta), np.sin(theta)])
            grad = sample(r[:, None, None]*direction)
            radial = np.einsum("raij,aj->rai", grad, direction)*L/T**2
            assert np.isfinite(radial).all() and (radial > 0).all()
            b, q = (np.sqrt(np.median(radial,axis=1)*r[:,None]*KPC)/1e5).T
            speed = np.stack((b, q, np.sqrt(b*b+halos[0])))
            contrast = np.log10(speed**2/r) @ weights
            gap = contrast[1]-contrast[2]
            row = dict(gradient=label, angles=n, kms=speed.tolist(), contrast_dex=contrast.tolist(),
                       gap_dex=gap, offset_dex=gap-result["uniform_gap_dex"],
                       max_offset_kms=abs(speed-uniform).max(axis=1).tolist())
            result["measurements"].append(row)
    with open("measurement.json", "x") as stream:
        json.dump(result, stream, indent=2, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    if sys.argv[1:] == ["prepare"]:
        prepare()
    else:
        measure(int(sys.argv[1]), float(sys.argv[2]))
