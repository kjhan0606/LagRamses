"""Refit starlight and H I about the same four centres and solve both fields."""
import argparse
import os
from pathlib import Path

import numpy as np

from rar_paper2_wallaby_force import main as solve
from rar_paper2_wallaby_hi_radial import design, fit_profile, read_maps
from rar_paper2_wallaby_optical_geometry import load_native, profiles, read, write
from rar_paper2_wallaby_sps import main as estimate_mass

NAME = "WALLABY J125956-192430"
ROOT = Path("provenance/results").resolve()
OPT = ROOT / "rar_p2_dr2h_profiles_1773173"
MAP = ROOT / "rar_p2_dr2h_optical_1769304"
LIVE = Path("/gpfs/kjhan/RAR_QUMOND/analysis")


def one(path, **fields):
    row, = (r for r in read(path) if all(r[k] == v for k, v in fields.items()))
    return row


def tangent(source, ra, dec):
    ra0, dec0 = np.deg2rad([float(source["ra"]), float(source["dec"])])
    ra, dec = np.deg2rad([float(ra), float(dec)])
    dra = ra-ra0
    denom = np.sin(dec0)*np.sin(dec) + np.cos(dec0)*np.cos(dec)*np.cos(dra)
    return np.rad2deg([np.cos(dec)*np.sin(dra)/denom,
                       (np.cos(dec0)*np.sin(dec)-np.sin(dec0)*np.cos(dec)*np.cos(dra))/denom])*3600.


def replay(rows, path, keys, values, **selection):
    ref = [r for r in read(path) if r["name"] == NAME and all(r[k] == v for k,v in selection.items())]
    def keyed(data):
        result = {tuple(str(r[k]) for k in keys): r for r in data}
        assert len(result) == len(data)
        return result
    actual, expected = keyed(rows), keyed(ref)
    assert actual.keys() == expected.keys()
    for k in actual:
        np.testing.assert_allclose([float(actual[k][c]) for c in values],
                                   [float(expected[k][c]) for c in values], rtol=1.e-7, atol=0.)


def main(optical_variants=False):
    site = one(ROOT/"rar_p2_dr2h_select_1773332/candidates.csv", name=NAME)
    source = one(MAP/"merged_audit.csv", name=NAME)
    original = one(OPT/"geometry_fits.csv", name=NAME, variant="r_outer")
    sky = [float(one(OPT/"geometry_fits.csv", name=NAME, variant=b+"_outer")["background_nmgy_arcsec2"])
           for b in "grz"]
    product = LIVE/"rar_p2_dr2h_profiles_1773173/products"
    assets = {(r["brick"],r["product"]):r for r in read(OPT/"ancillary_manifest.csv")}
    east, north, flux, var, _, _ = load_native(source, one(OPT/"native_manifest.csv",name=NAME),
                                               assets, product/"native", product/"ancillary")
    moments = {NAME:one(MAP/"merged_manifest.csv",name=NAME)}
    counts = {NAME:one(ROOT/"rar_p2_dr2h_chancount_1773200/manifest.csv",name=NAME)}
    assert moments[NAME]["plane"] == counts[NAME]["plane"]
    data = read_maps(source, moments, counts, Path(moments[NAME]["map_dir"]),
                     LIVE/"rar_p2_dr2h_chancount_1773200/channel_count")
    meta = one(ROOT/"wallaby_dr2h_paper2_frame/source_metadata.csv",name=NAME,team_release=site["team_release"])
    start = Path.cwd()
    summary = []
    catalogue_methods = ("optical", "HI_catalogue", "group_catalogue", "SIMBAD")
    methods = ("g_outer", "z_outer", "r_full_excluding_psf") if optical_variants else catalogue_methods
    for method in methods:
        if optical_variants:
            fit_centre = one(OPT/"geometry_fits.csv", name=NAME, variant=method)
            xy = [float(fit_centre[k]) for k in ("east_arcsec","north_arcsec")]
        else:
            centre = one(ROOT/"dr2h_centre_1804734/annuli.csv", target=NAME, centre=method,
                         subpixels_per_axis="8",inner_beams="0")
            xy = tangent(source, centre["ra_deg"], centre["dec_deg"])
            if method == "optical":
                fixed = [float(original[k]) for k in ("east_arcsec", "north_arcsec")]
                np.testing.assert_allclose(fixed, xy, rtol=0, atol=1.e-6)
                xy = fixed
        geometry = dict(original, q=float(original["q"]), pa_deg=float(original["pa_deg"]),
                        east_arcsec=xy[0], north_arcsec=xy[1])
        out = start/method
        out.mkdir()
        os.chdir(out)
        photo = profiles(source, east, north, flux, var, geometry, sky)
        write("stellar_light.csv", photo)
        write("candidate.csv", [site])
        estimate_mass(Path("candidate.csv"), Path("stellar_light.csv"), ROOT/"rar_p2_dr2h_sps_1773341/reddening.csv",
                      ROOT/"wallaby_dr1_paper2_sps_templates", expected=1)
        fit, hi = fit_profile(source, data, meta, meta, geometry, design(source, data, geometry),
                              correction=True, strength=1., variant="nominal")
        write("hi_fit.csv", [fit])
        write("hi_profile.csv", hi)
        assert fit["supported_crossing"] and fit["diameter_arcsec"]/2 > 1.5*float(site["beam_major_arcsec"])
        solve(Path("candidate.csv"), Path("stellar_mass_profiles.csv"), Path("hi_profile.csv"),
              Path("forces.csv"), int(os.environ["SLURM_CPUS_PER_TASK"]), expected=1)
        forces = read(Path("forces.csv"))
        if method == "optical":
            replay(photo, OPT/"stellar_profiles.csv", ["inner_arcsec"], ["coverage","r_mean_nmgy_arcsec2",
                   "g_mean_nmgy_arcsec2","z_mean_nmgy_arcsec2"])
            replay(hi, ROOT/"rar_p2_dr2h_hi_1773203/hi_profiles.csv", ["radius_arcsec"],
                   ["sigma_hi_msun_pc2"], variant="nominal")
            replay(read(Path("stellar_mass_profiles.csv")), ROOT/"rar_p2_dr2h_sps_1773341/stellar_mass_profiles.csv",
                   ["prior","template_lines","inner_arcsec"], ["sigma_star_p50"])
            replay(forces, ROOT/"rar_p2_dr2h_predict_1773349/accelerations.csv",
                   ["prior","full_nmesh","full_box_beams","taper_beams","radius_beams"],["g_baryon_m_s2","g_qumond_m_s2"])
        for row in forces:
            if float(row["radius_beams"]) <= 1.5:
                summary.append(dict(centre=method, **row))
        os.chdir(start)
    assert len(summary) == 16 * len(methods)
    write("central_forces.csv", summary)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--optical-variants", action="store_true")
    main(parser.parse_args().optical_variants)
