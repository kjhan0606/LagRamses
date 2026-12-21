"""Compare local acceleration contrasts in two reductions of the DDO 154 kinematics."""
import csv
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from ngc2403_radial_contrast import STRIDES, contrast_weights


def observed(angle, data):
    iorio = np.loadtxt("iorio.txt")
    iorio = iorio[np.isin(iorio[:, 0], angle)]
    np.testing.assert_array_equal(iorio[:, 0], angle)
    rotation, pressure, speed, err = iorio[:, [2, 4, 6, 7]].T
    np.testing.assert_array_equal(speed, data["observed_kms"])
    np.testing.assert_array_equal(err, data["uncertainty_kms"])
    np.testing.assert_allclose(np.hypot(rotation, pressure), speed, rtol=0, atol=.008)
    bands = {"Iorio_circular": (speed-err, speed, speed+err)}
    things = json.loads(Path("things.json").read_text())
    geometry = json.loads(Path("inclination.json").read_text())
    assert geometry["inputs_sha256"]["summary.json"] == sha256(Path("things.json").read_bytes()).hexdigest()
    assert things["inputs_sha256"]["ddo154_onlinetab.txt"] == sha256(Path("iorio.txt").read_bytes()).hexdigest()
    curve = things["things_rotation_curve"]
    native, vel, error = (np.array(curve[k]) for k in ("radius_arcsec", "speed_km_s", "plotted_error_km_s"))
    # Every resampled speed uses distinct native rings. The separate extrema
    # of the three speeds can therefore be achieved in the native error box.
    right = np.searchsorted(native, angle)
    assert np.all(np.diff(native)>0) and 0 < right.min() and right.max() < len(native)
    assert np.all(np.diff(right)>=2) and np.all(error>0)
    sl = slice(right.min()-1, right.max()+1)
    native, vel, error = native[sl], vel[sl], error[sl]
    trace = geometry["inclination_trace"]
    axis, inc = np.array(trace["radius_arcsec"]), np.array(trace["inclination_deg"])
    assert np.all(np.diff(axis)>0) and axis[0] <= native.min() <= native.max() <= axis[-1]
    ratio = np.sin(np.deg2rad(np.interp(native, axis, inc))) / np.sin(np.deg2rad(geometry["adopted_iorio_inclination_deg"]))
    assert np.all(vel>error) and np.all(ratio>0)
    for name, projection in (("THINGS", 1.), ("THINGS_common_inclination", ratio)):
        # Add the same Iorio pressure-support term after interpolating the
        # rotation speed. This is a conditional comparison at fixed pressure.
        bands[name] = [np.hypot(np.interp(angle,native,v*projection),pressure)
                       for v in (vel-error,vel,vel+error)]
    return bands


def main():
    table = np.genfromtxt("rings.csv", delimiter=",", names=True)
    data = np.sort(table[(table["box_kpc"] == 40) & (table["mesh"] == 128)], order="arcsec")
    angle = np.arange(120,301,15)
    np.testing.assert_array_equal(data["arcsec"], angle)
    fine = np.genfromtxt("curves.csv", delimiter=",", names=True)
    fine = np.sort(fine[fine["fraction"]==0], order="radius_kpc")
    np.testing.assert_allclose(fine["radius_kpc"], data["radius_kpc"], rtol=1e-12)
    models = {"QUMOND": fine["opposite_eh_kms"], "rational_BIMOND": fine["positive_eh_kms"]}
    for tag in ("sparc", "zhang"):
        halo = data[f"nfw_{tag}_kms"]**2 - data["baryon_kms"]**2
        for box, mesh in set(zip(table["box_kpc"],table["mesh"])):
            row = np.sort(table[(table["box_kpc"]==box)&(table["mesh"]==mesh)], order="arcsec")
            np.testing.assert_array_equal(row["arcsec"],angle)
            np.testing.assert_allclose(row[f"nfw_{tag}_kms"]**2-row["baryon_kms"]**2,halo,rtol=1e-12)
        assert np.all(halo>0)
        models["NFW_"+tag] = np.sqrt(fine["bar_kms"]**2 + halo)
    observations = observed(angle, data)
    rows = []
    for stride in STRIDES:
        tri, weights = contrast_weights(np.log10(angle), stride)
        def contrast(v):
            return (weights * (2*np.log10(v[tri]) - np.log10(angle[tri]))).sum(axis=1)
        np.testing.assert_allclose(contrast(angle**.4),0,atol=2e-15)
        predictions = {name:contrast(v) for name,v in models.items()}
        for name,(lo,mid,hi) in observations.items():
            assert np.all((lo>0)&(lo<=mid)&(mid<=hi))
            center = contrast(mid)
            # For each triplet, endpoints have negative weights and the centre positive.
            bounds = [np.sum(weights * (2*np.log10(np.where(weights>0, a[tri], b[tri]))
                                     -np.log10(angle[tri])),axis=1) for a,b in ((lo,hi),(hi,lo))]
            assert np.all((bounds[0]<=center)&(center<=bounds[1]))
            for idx,(left,middle,right) in enumerate(angle[tri]):
                rows.append(dict(reduction=name,left=left,middle=middle,right=right,
                                 observed_dex=center[idx],low_dex=bounds[0][idx],high_dex=bounds[1][idx],
                                 **{k:v[idx] for k,v in predictions.items()}))
    with Path("triplets.csv").open("x",newline="") as out:
        w=csv.DictWriter(out,fieldnames=rows[0],lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    main()
