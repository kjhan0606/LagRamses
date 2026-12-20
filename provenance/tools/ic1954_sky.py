"""Compare IC 1954 force predictions at identical observed sky pixels and beam weights."""
from pathlib import Path
import json
import sys

import numpy as np
from ic1954_beam import (MYR, RATE, archive, axes, check, design, opposing, polar_grid,
                         regress, response, rms, sample_los, weights)
from ic1954_joint import solve

ORIGINAL = ("hi_geometry", "infrared_geometry")
GRIDS = (256, 512)


def get(folder, origin, geometry):
    with np.load(folder/"maps"/f"{origin}_{geometry}.npz") as p:
        return {k:p[k].copy() for k in p.files}


def windows(base):
    result = {}
    for ref in ORIGINAL:
        p = get(base, "survey", ref)
        w, pixels, keep = weights(p["xy_arcsec"].T, p["intensity"], p["rotation"],
                                  p["beam"], return_mask=True)
        result[ref] = (w, keep, p, opposing(w@design(pixels)))
    return result


def measure(folder, key, samples, meta, sky, speed_list, times):
    origin, geometry, n = key
    p = get(folder, origin, geometry)
    q = meta["q"]
    check(p["rotation"], np.diag([1.,1/q])@axes(meta["pa_deg"]), atol=1.e-12)
    data = np.load(folder/"maps"/f"{origin}_{geometry}_{n}.npy")
    r, theta, f = polar_grid(data, p["scale"], .5, 512, samples, extent=200.)
    signals = {}
    for speed in speed_list:
        omega = speed*RATE/(r*p["scale"])
        for t in times:
            uv = np.fft.irfft(response(f, omega, omega, t), n=len(theta), axis=1, norm="forward")
            signals[f"{speed:+.0f}_{t}"] = np.sqrt(1-q*q)*(
                uv[..., 0]*np.sin(theta)+uv[..., 1]*np.cos(theta))
    result = []
    for ref, (w, keep, refdata, d0) in sky.items():
        np.testing.assert_array_equal(p["intensity"], refdata["intensity"])
        np.testing.assert_array_equal(p["beam"], refdata["beam"])
        # Each column corresponds to the same H I image pixel for all models.
        # Verify registration in tangent-plane coordinates up to a centre shift.
        xy = p["xy_arcsec"][:, keep].T
        delta = (xy@np.linalg.inv(p["rotation"]).T -
                 refdata["xy_arcsec"][:, keep].T@np.linalg.inv(refdata["rotation"]).T)
        check(np.linalg.norm(delta.mean(axis=0)), 0. if origin=="survey" else 1.6972734082,
              rtol=0., atol=.002)
        assert abs(delta-delta.mean(axis=0)).max() < .01
        # Use each hypothesis's own velocity harmonics at those same pixels.
        d = opposing(w@design(xy))
        filters = regress(d)
        for label, los in signals.items():
            y = opposing(w@sample_los(los, xy, .5))
            solutions = solve(d,y)
            # Also remove the harmonics in the reference window's fixed coordinates.
            fixed = regress(d0)["first_third"][0]@y
            result.append(dict(origin=origin, geometry=geometry, grid=n, window=ref, case=label,
                               velocity=y, raw=rms(y), first=rms(filters["first"][0]@y),
                               free=rms(filters["first_third"][0]@y), fixed_free=rms(fixed),
                               cap={str(x["limit"]):x["rms"] for x in solutions},
                               gap=max(x["rms"]-x["lower"] for x in solutions)))
    return result


def main(base, extra=None):
    ref = json.loads(Path("joint.json").read_text())["records"]
    sky = windows(base)
    rows = []
    for folder, name, count in [(base, "light.json", 8)]+(
            [(extra, "cross.json", 16)] if extra else []):
        meta = json.loads(Path(name).read_text())[0]["geometries"]
        cases = archive(folder/"radial_samples.csv", count=count, require_coverage=folder==base)
        assert set(k[1] for k in cases) == set(meta)
        for key, data in cases.items():
            rows.extend(measure(folder, key, data, meta[key[1]], sky, (-120.,120.), (25,)))
    checks = 0
    for row in rows:
        if row["origin"]=="survey" and row["geometry"]==row["window"]:
            case, = [item for item in ref if item["label"]==["survey",row["geometry"],row["grid"]]
                     and item["case"]==row["case"]]
            for fit in case["joint"]:
                check(row["cap"][str(fit["limit"])], fit["rms"], atol=1.e-7)
                checks += 1
    assert checks == 64
    print("replay", checks, "max gap", max(row["gap"] for row in rows))
    for window in ORIGINAL:
        for geometry in sorted(set(row["geometry"] for row in rows)):
            pick = [row for row in rows if row["window"]==window and row["geometry"]==geometry]
            coarse = {(x["origin"],x["case"]):x for x in pick if x["grid"]==256}
            fine = [x for x in pick if x["grid"]==512]
            assert len(coarse)==len(fine)==4
            def bounds(values):
                return "%.6f-%.6f"%(min(values),max(values))
            print(window,geometry,"cap1",bounds([x["cap"]["1.0"] for x in fine]),
                  "free",bounds([x["free"] for x in fine]),"fixed",bounds([x["fixed_free"] for x in fine]),
                  "max_mesh_shift",max(abs(x["cap"]["1.0"]-
                      coarse[x["origin"],x["case"]]["cap"]["1.0"]) for x in fine))
    Path("sky.json").write_text(json.dumps(dict(rows=rows, units="projected km/s",
        scope="Angular contrast only, 25 Myr. Two fixed footprints centred on the survey position."),
        default=lambda x:x.tolist(), allow_nan=False, indent=2)+"\n")


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))
