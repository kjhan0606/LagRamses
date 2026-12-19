"""Compare H I emission on two sides of NGC 5088 without accessing velocities."""
import json
from pathlib import Path

import numpy as np
from rar_paper2_wallaby_hi_radial import SIGMA_COEFF, design, fit_profile, read_maps
from rar_paper2_wallaby_optical_geometry import read, write


def keyed(table):
    return {row["name"]:row for row in read(Path(table+".csv"))}


name = "WALLABY J132019-123420"
src = keyed("merged_audit")[name]
maps, counts = keyed("merged_manifest"), keyed("manifest")
assert maps[name]["file"].endswith("_mom0.fits") and counts[name]["file"].endswith("_chan.fits")
data = read_maps(src, maps, counts, Path(maps[name]["map_dir"]), Path("channel_count"))
meta, = [r for r in read(Path("source_metadata.csv")) if r["name"] == name and r["team_release"] == src["team_release"]]
ref = json.loads(Path("summary.json").read_text())
geometries = [ref["geometry"]] + [r for r in read(Path("optical.csv")) if r["name"] == name]
assert len(geometries) == 5
neighbor, = [m for m in read(Path("xsc_matches.csv")) if m["name"] == name and m["designation"]=="13202658-1233275"]
cx,cy = data["wcs"].world_to_pixel_values(float(neighbor["ra"]), float(neighbor["dec"]))
iy,ix = np.where(data["valid"])
dist = np.linalg.norm(data["matrix"] @ np.stack([ix-cx,iy-cy]), axis=0)
beam = data["beam_major"]
factor = SIGMA_COEFF*(1+float(src["redshift"]))**4/data["beam_area"]
observed = data["image"][data["valid"]]*factor*float(meta["f_sum_corr"])/float(meta["f_sum"])
rows, overview = [], []
# The fixed P3 light profile ends at 124 arcsec. Use only whole beam widths inside it.
n = int(ref["p3_profile_last_arcsec"]//beam)
assert n == 10
for g in geometries:
    pa = np.deg2rad(float(g["pa_deg"]))
    assert abs(np.cos(pa)) > .95
    along = ((data["east"]-float(g["east_arcsec"]))*np.sin(pa)
             + (data["north"]-float(g["north_arcsec"]))*np.cos(pa))
    north = (along[data["valid"]]*np.sign(np.cos(pa))) >= 0
    prep = design(src, data, g)
    nodes, matrix, curvature, radius, q = prep
    r = radius[data["valid"]]
    for mask in (0, 2):
        keep = dist >= beam * mask
        valid = data["valid"].copy()
        valid[iy[~keep], ix[~keep]] = False
        sub = (nodes, matrix[keep], curvature, radius, q)
        fit, profile = fit_profile(src, dict(data,valid=valid), meta, meta, g, sub, True, 1., "nominal")
        solution = np.array([p["sigma_hi_msun_pc2"] for p in profile])
        if mask == 0 and g["variant"] == "s4g_P3":
            prior = [float(p["sigma_hi_msun_pc2"]) for p in read(Path("gas_profiles.csv")) if p["variant"]=="nominal"]
            np.testing.assert_allclose(solution, prior, atol=1e-8, rtol=1e-8)
        model = matrix @ solution[:-1]
        pairs = []
        for j in range(n):
            ring = (r >= j*beam) & (r < (j+1)*beam) & keep
            area = .5*np.pi*q*(2*j+1)*beam**2
            record = dict(geometry=g["variant"],mask_beams=mask,ring=j+1)
            for part, side in (("north",north),("south",~north)):
                use = ring & side
                assert use.any()
                record[part+"_coverage"] = use.sum()*data["pixel_area"]/area
                record[part+"_data"] = float(observed[use].mean())
                record[part+"_fit"] = float(model[use].mean())
            mean = .5*(record["north_data"] + record["south_data"])
            assert mean > 0
            delta = record["north_data"]-record["south_data"]-(record["north_fit"]-record["south_fit"])
            record["fractional_difference"] = delta/mean
            rows.append(record)
            pairs.append(record)
        peak = max(pairs,key=lambda p:abs(p["fractional_difference"]))
        overview.append(dict(geometry=g["variant"], mask_beams=mask, removed_pixels=int((~keep).sum()),
                             removed_inner=int(((~keep)&(r<n*beam)).sum()),
                             minimum_coverage=min(min(p["north_coverage"],p["south_coverage"]) for p in pairs),
                             peak_ring=peak["ring"],peak_signed=peak["fractional_difference"],
                             median_abs=float(np.median([abs(p["fractional_difference"]) for p in pairs])),
                             supported=fit["supported_crossing"], crossings=fit["count_crossings"]))
write(Path("sides.csv"), rows)
write(Path("overview.csv"), overview)
