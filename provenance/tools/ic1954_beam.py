"""IC 1954. Compare angular velocities projected with and without H I beam weighting."""
import csv
import json
from pathlib import Path
import sys

import numpy as np
from scipy.ndimage import map_coordinates
from scipy.sparse import csr_matrix
from disc_linear_response import MYR, RATE, response

RINGS = np.arange(40., 105., 16.)
THETA = np.arange(-4, 5)*np.pi/32
POINTS = (RINGS[:, None, None]*np.stack((np.cos(THETA), np.sin(THETA)), -1)).reshape(-1, 2)
TARGET = np.concatenate([POINTS, -POINTS])
check = np.testing.assert_allclose


def axes(pa):
    a = np.deg2rad(pa)
    return np.array([[np.sin(a), np.cos(a)], [np.cos(a), -np.sin(a)]])


def weights(xy, intensity, rot, beam, *, return_mask=False, targets=TARGET):
    # Gaussian in sky coordinates. Trim beyond five restoring-beam sigmas.
    transform = (np.diag(np.sqrt(8*np.log(2))/beam[:2]) @ axes(beam[2]) @ np.linalg.inv(rot))
    offset = (xy[None]-targets[:, None])@transform.T
    radius2 = (offset**2).sum(axis=-1)
    w = np.where(radius2 <= 25., np.exp(-.5*radius2), 0.)*intensity
    assert np.min(w.sum(axis=1)) > 0
    w /= w.sum(axis=1, keepdims=True)
    keep = w.max(axis=0) > 0
    matrix = csr_matrix(w[:, keep])
    check(matrix@np.ones(keep.sum()), 1., atol=1.e-13)
    if return_mask:
        return matrix, xy[keep], keep
    return matrix, xy[keep]


def opposing(x):
    return (x[:45]-x[45:])/2


def design(xy):
    # Five radial nodes with linear interpolation and flat ends.
    radius = np.linalg.norm(xy, axis=1)
    t = np.arctan2(xy[:, 1], xy[:, 0])
    radial = np.maximum(0., 1.-abs(np.clip(radius, 40., 104.)[:, None]-RINGS)/16.)
    check(radial.sum(axis=1), 1.)
    return np.hstack([radial*f(m*t)[:, None] for m in (1, 3) for f in (np.cos, np.sin)])


def regress(d):
    result = {}
    for name, width in (("first", 10), ("first_third", 20)):
        basis = d[:, :width]
        q, s, _ = np.linalg.svd(basis, full_matrices=False)
        assert s[-1] > 1.e-7*s[0]
        p = np.eye(45)-q@q.T
        check(p@basis, 0., atol=1.e-13)
        result[name] = (p, s[0]/s[-1])
    return result


def polar_grid(fields, scale, step, angles, ref, *, extent=160., recenter=False):
    radius = np.arange(step, extent+step, step)
    phi = np.arange(angles)*2*np.pi/angles
    c, s = np.cos(phi), np.sin(phi)
    n = fields.shape[2]
    assert fields.shape == (2, 2, n, n)
    coords = (n-1)/2 + n*scale/64 * radius[:, None]*np.stack((c, s))[:, None]
    assert coords.min() >= 0 and coords.max() <= n-1
    def components(field):
        a = field-field[:, n//2-1:n//2+1, n//2-1:n//2+1].mean(axis=(1, 2))[:, None, None]
        x, y = [map_coordinates(f, coords, order=1) for f in a]
        return np.stack((x*c+y*s, y*c-x*s), axis=-1)
    newton, qumond = map(components, fields)
    # Verify signed, translated forces independently against the stored 3D samples.
    index = np.rint(np.r_[THETA, THETA+np.pi]*angles/(2*np.pi)).astype(int)%angles
    for force, model in ((newton, "newton"), (qumond, "qumond")):
        inward = -force[(RINGS/step).astype(int)-1, :, 0][:, index]
        check(inward, ref[model], atol=1.e-22, rtol=1.e-10)
    diff = qumond-newton
    # A centred spherical halo contributes only m=0 here. Prescribe the
    # same circular background for the two linearized velocity fields.
    diff -= diff.mean(axis=1, keepdims=True)
    if recenter:
        # A single-model monopole can exceed the contrast by orders of
        # magnitude. Remove roundoff in its mean before the same FFT test.
        diff -= diff.mean(axis=1, keepdims=True)
    f = np.fft.rfft(diff*MYR/1000, axis=1, norm="forward")
    check(f[:, 0], 0., atol=1.e-14)
    return radius, phi, f


def sample_los(velocity, xy, step):
    n = velocity.shape[1]
    radius = np.linalg.norm(xy, axis=1)/step-1
    assert radius.min() >= 0 and radius.max() < len(velocity)-1
    angle = np.arctan2(xy[:, 1], xy[:, 0])*n/(2*np.pi)%n
    return map_coordinates(velocity, [radius, angle], order=1, mode="grid-wrap")


def archive(path, *, count=8, require_coverage=True):
    records = {}
    with open(path) as f:
        for row in csv.DictReader(f):
            radius, pair = int(row["radius_arcsec"]), int(row["pair"])
            if radius > 104 or not 1 <= pair <= 9:
                continue
            assert radius in RINGS
            if require_coverage:
                assert int(row["covered"]) == 1
            label = (row["origin"], row["geometry"], int(row["mesh"]))
            case = records.setdefault(label, {m:np.full((5,18), np.nan) for m in ("newton","qumond")})
            a = case[row["model"]]
            i = (radius-40)//16
            assert np.isnan(a[i, pair-1])
            a[i, pair-1], a[i, pair+8] = float(row["plus_ms2"]), float(row["minus_ms2"])
    assert len(records) == count
    return records

def rms(x):
    return float(np.sqrt(np.mean(x*x)))


def experiment(label, data, maps, meta, step=.5, angles=512):
    origin, geometry, n = label
    with np.load(maps/f"{origin}_{geometry}.npz") as p:
        rot, xy, intensity, scale, beam = [p[k] for k in ("rotation","xy_arcsec","intensity","scale","beam")]
    q = meta["geometries"][geometry]["q"]
    sini = np.sqrt(1-q*q)
    check(rot, np.diag([1., 1/q]) @ axes(meta["geometries"][geometry]["pa_deg"]), atol=1.e-12)
    check(beam, [*meta["hi"]["restoring_beam_arcsec"], meta["hi"]["restoring_beam_pa_deg"]])
    assert np.all(intensity > 0)
    assert scale > 0 and 0 < q <= 1
    matrix, pixels = weights(xy.T, intensity, rot, beam)
    designs = [opposing(design(TARGET)), opposing(matrix@design(pixels))]
    projections = [regress(d) for d in designs]
    fields = np.load(maps/f"{origin}_{geometry}_{n}.npy")
    rad, phi, f = polar_grid(fields, scale, step, angles, data)
    # A centred radial halo vanishes after removal of the angular mean.
    # Check linear response to a known vector and the projection convention.
    injected = 3*np.cos(phi)[None, :]+np.ones((len(rad), 1))
    check(sample_los(injected, TARGET, step), 1+3*TARGET[:,0]/np.linalg.norm(TARGET, axis=1),
          atol=1.e-12, rtol=0.)
    check(opposing(matrix@design(pixels))@np.ones(20),
          opposing(matrix@(design(pixels)@np.ones(20))), atol=1.e-13)
    cases = {}
    for speed in (-120., 120.):
        omega = speed*RATE/(rad*scale)
        for t in (10, 25):
            uv = np.fft.irfft(response(f, omega, omega, t), n=angles, axis=1, norm="forward")
            los = sini*(uv[..., 0]*np.sin(phi)+uv[..., 1]*np.cos(phi))
            raw = opposing(sample_los(los, TARGET, step))
            convolved = opposing(matrix@sample_los(los, pixels, step))
            key = f"{speed:+.0f}_{t}"
            d = dict(beam_shift=rms(raw-convolved))
            for desc, y, ps in zip(("point", "beam"), (raw,convolved), projections):
                part = dict(rms=rms(y), values=y)
                for mode, (p, condition) in ps.items():
                    residual = p@y
                    part[mode] = dict(rms=rms(residual), residual=residual, condition=condition)
                d[desc] = part
            cases[key] = d
    return dict(label=label, n_pixels=int(len(pixels)), cases=cases)


def compare(d1, d2):
    out = {}
    for mode in ("first", "first_third"):
        out[mode] = max(rms(case["beam"][mode]["residual"] -
                             d2["cases"][key]["beam"][mode]["residual"])
                        for key, case in d1["cases"].items())
    return out


def main(folder, meta):
    bank = archive(folder/"radial_samples.csv")
    rows = {}
    shifts, sampling = [], []
    for label, data in sorted(bank.items()):
        name = "_".join(map(str, label[:2]))
        n = label[2]
        d = experiment(label, data, folder/"maps", meta)
        rows[name, n] = d
        if n == 512:
            shifts.append(compare(d, rows[name, 256]))
            dense = experiment(label, data, folder/"maps", meta, .25, 1024)
            sampling.append(compare(d, dense))
    for n in (256, 512):
        for t in (10, 25):
            group = [case for (_, mesh), d in rows.items() if mesh == n
                     for key, case in d["cases"].items() if key.endswith(f"_{t}")]
            assert len(group) == 8
            for mode in ("first","first_third"):
                records = [tuple(case[k][mode]["rms"] for k in ("point","beam")) for case in group]
                a, b = np.array(records).T
                print(n, t, mode, "point", min(a), max(a), "beam", min(b), max(b),
                      "ratio", min(b/a), max(b/a), "max_condition",
                      max(d["beam"][mode]["condition"] for d in group))
    for name, records in (("mesh", shifts), ("sampling", sampling)):
        for mode in ("first","first_third"):
            print(name, mode, max(row[mode] for row in records))
    Path("velocity.json").write_text(json.dumps(dict(
        cases=list(rows.values()), mesh=shifts, sampling=sampling,
        angles_rad=THETA, radii_arcsec=RINGS, units="km/s, projected on the sky",
        scope="QUMOND minus Newtonian angular response. Common flat circular background. "
              "Both senses of rotation. Fixed photometric mass maps and positive H I intensity. "
              "No measured velocities or independent halo population."),
        indent=2, default=lambda x:x.tolist(), allow_nan=False)+"\n")


if __name__ == "__main__":
    main(Path(sys.argv[1]), json.loads(Path("light.json").read_text())[0])
