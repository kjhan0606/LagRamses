"""Assemble existing fixed-source inputs for the stand-alone Paper I calculation."""
import json
import csv
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]/"results"
NGC = "rar_pilot_curvature_1758956"
DDO = "ddo154_force_grid_1749741"


def read(path):
    return json.loads((ROOT/path).read_text())


def key(row):
    return tuple(float(row.get(k) or 0) for k in ("height_kpc", "box_kpc", "mesh")) + (
        row["anchor"], row["covariance"], row.get("tracer","sparc"))


def collect():
    data = []
    reference = {key(row): row for row in read(NGC+"/curvature.json")
                 if row["tolerance_dex"] == .05}
    assert len(reference) == 68
    old = {}
    for folder in ("ngc7793_bend_data_1749720", "ddo154_force_grid_1749719"):
        with (ROOT/folder/"same_halo.csv").open() as f:
            for row in csv.DictReader(f):
                if float(row["tolerance_dex"]) == .05:
                    old[key(dict(row, tracer="cb1989" if folder.startswith("ddo") else "sparc"))] = float(row["sampled_max_bend_share"])
    assert len(old) == 36 and old.keys() < reference.keys()

    def append(name, tracer, spec, r, b, q, w, v, err, anchors):
        groups = {}
        for label, models in anchors.items():
            nominal, = [m for m in models if m["stellar_offset_dex"] == m["concentration_offset_dex"] == 0]
            masses = [m["dmo_m200c_msun"] for m in models]
            groups[label] = dict(mass_msun=[min(masses), nominal["dmo_m200c_msun"], max(masses)],
                                 nominal_c=nominal["c200c"], nominal_r_kpc=nominal["r200c_kpc"])
        data.append(dict(galaxy=name, tracer=tracer, setting=spec, r_kpc=r, baryon_kms2=b, qumond_kms=q,
                         rows=w, speed_kms=v, sigma_kms=err, photometry=groups))

    ng, = [s for s in read(NGC+"/profile.json")["scan"] if s["tolerance_dex"] == .05]
    append("NGC7793", "sparc", {}, ng["radii_kpc"], ng["baryon_v2"], ng["qumond_kms"], ng["weights"],
           ng["observations"]["sparc_speed_km_s"]["speed_kms"], ng["errors_kms"],
           read("ngc7793_photometric_halo_20261203/summary.json")["nfw_plus_baryons"])
    dd = read(DDO+"/profile.json")
    idx = dd["scored_indices"]
    for tracer in ("cb1989", "circular"):
        obs = dd["observations"][tracer]
        err = np.sqrt(np.diag(obs["cov_dex2"]["diagonal"]))*np.log(10)*obs["speed_kms"]/2
        r = np.array(dd["field_radii_kpc"])[idx]
        np.testing.assert_allclose(np.exp(-np.abs(r[:, None]-r))*np.sqrt(
            np.outer(np.diag(obs["cov_dex2"]["diagonal"]), np.diag(obs["cov_dex2"]["diagonal"]))),
            obs["cov_dex2"]["exponential_1kpc"], rtol=2e-13, atol=0)
        for setting in dd["settings"]:
            spec = {k: setting[k] for k in ("height_kpc", "box_kpc", "mesh")}
            append("DDO154", tracer, spec, r.tolist(), (np.array(setting["baryon_kms"])[idx]**2).tolist(),
                   np.array(setting["qumond_kms"])[idx].tolist(), dd["weights"], obs["speed_kms"],
                   err.tolist(), read("ddo154_photometric_halo_20261203/summary.json")["observations"]["SPARC"]["anchors"])
    with open("rings.json", "x") as f:
        json.dump(data, f, indent=2, allow_nan=False)
    return reference, old


def check(reference, old):
    results = json.loads(Path("distances.json").read_text())
    assert len(results) == 68
    for result in results:
        k = key(result)
        ref = reference.pop(k)
        if k[-1] != "circular":
            np.testing.assert_allclose(result["bend_in_shape"]["sample_max"], old.pop(k), rtol=2e-9)
        for field in ("bend_in_shape", "slope_in_shape", "nonquadratic_in_shape", "bend_in_nonquadratic"):
            for limit in ("sample_min", "sample_max"):
                np.testing.assert_allclose(result[field][limit], ref[field][limit], rtol=1e-8, atol=1.e-12)
        np.testing.assert_allclose(result["shape"]["sample_min"],
                                   ref["slope_in_shape"]["denominator_distance_min_bounds"][1], rtol=2e-9)
    assert not (reference or old)


if __name__ == "__main__":
    import sys
    if sys.argv[1:] == ["--prepare"]:
        collect()
    elif sys.argv[1:] == ["--check"]:
        # Rebuild the extraction independently before matching every condition.
        import tempfile
        import os
        here = Path.cwd()
        with tempfile.TemporaryDirectory(dir=here) as temp:
            os.chdir(temp)
            ref, old = collect()
            assert Path("rings.json").read_bytes() == (here/"rings.json").read_bytes()
            os.chdir(here)
        check(ref, old)
    else:
        raise ValueError("Choose --prepare or --check")
