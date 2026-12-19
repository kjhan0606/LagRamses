"""Blind sensitivity experiment for WALLABY J132019-123420. No rotation data."""
import json
import os
from pathlib import Path

import numpy as np
from astropy.cosmology import FlatLambdaCDM

from rar_paper2_wallaby_force import solve
from rar_paper2_wallaby_hi_radial import design, fit_profile, read_maps
from rar_paper2_wallaby_nfw import (
    ARCSEC, DRAWS, H, KPC_M, OB, OM, distance_draws, halo_draws, nfw_speed_squared,
)
from rar_paper2_wallaby_optical_geometry import read, write

NAME = "WALLABY J132019-123420"
F10 = 280.9 * 10**(-.4*3.24)  # Solar 3.6 micron flux density at 10 pc in Jy.
N = 10


def target(table):
    return {r["name"]: r for r in read(Path(table + ".csv"))}


def gas_models(src):
    moments, counts = target("merged_manifest"), target("manifest")
    assert moments[NAME]["file"].endswith("_mom0.fits") and counts[NAME]["file"].endswith("_chan.fits")
    maps = read_maps(src, moments, counts, Path(moments[NAME]["map_dir"]), Path("channel_count"))
    meta, = [r for r in read(Path("source_metadata.csv"))
             if r["name"] == NAME and r["team_release"] == src["team_release"]]
    ref = json.loads(Path("summary.json").read_text())["geometry"]
    optical = [r for r in read(Path("optical.csv")) if r["name"] == NAME and r["variant"].endswith("_outer")]
    models = {}
    for g in [ref] + optical:
        prep = design(src, maps, g)
        for weight in ([3., 1.] if g is ref else [1.]):
            _, p = fit_profile(src, maps, meta, meta, g, prep, True, weight, "nominal")
            key = g["variant"]
            if g is ref:
                key = "strong" if weight == 3 else "nominal"
                old = [r for r in read(Path("gas_profiles.csv")) if r["variant"] == key]
                for col in ("radius_arcsec", "sigma_hi_msun_pc2"):
                    np.testing.assert_allclose([float(r[col]) for r in old],
                                               [float(r[col]) for r in p], atol=1e-8, rtol=1e-8)
            models[key] = (p, float(g["inclination_deg"]))
    assert set(models) == {"strong", "nominal", "g_outer", "z_outer"}
    write("hi.csv", [dict(r, model=k) for k, (prof, _) in models.items() for r in prof])
    return models


def annuli(beam, ml, bins):
    mag, a = np.genfromtxt("NGC5088.1fx2a_noclean_fin.dat", usecols=(47, 50),
                           missing_values="INDEF", filling_values=np.nan).T
    ok = (a > 0) & np.isfinite(mag)
    a, flux = np.r_[0., a[ok]], np.r_[0., 3631*10**(-.4*mag[ok])]
    assert (np.diff(a) > 0).all() and a[-1] > N*beam
    edges = np.linspace(0., N*beam, bins+1)
    cum = np.interp(edges**2, a**2, flux)
    area = np.pi*np.diff(edges**2)*(10/ARCSEC)**2
    sigma = ml*np.diff(cum)/F10/area
    assert (sigma > 0).all()
    np.testing.assert_allclose(sigma @ area, ml*cum[-1]/F10)
    return [dict(name=NAME, prior=str(ml), template_lines="1", bins=bins,
                 inner_arcsec=lo, outer_arcsec=hi, sigma_star_p50=s)
            for lo, hi, s in zip(edges[:-1], edges[1:], sigma, strict=True)]


def stats(key, x):
    assert np.isfinite(x).all()
    return {key+"_p"+str(q): np.percentile(x, q) for q in (16, 50, 84)}


def contrasts(r):
    log_r = np.log10(r)
    w = np.diff(log_r)[:-1]/(log_r[2:]-log_r[:-2])
    mat = np.zeros((len(w), len(r)))
    for i, t in enumerate(w):
        mat[i, i:i+3] = [t-1., 1., -t]
    np.testing.assert_allclose(mat @ np.stack([np.ones_like(r), log_r], axis=1), 0., atol=1.e-14)
    return mat


def main():
    src = target("merged_audit")[NAME]
    beam = float(src["beam_major_arcsec"])
    models = gas_models(src)
    cat, = [r for r in read(Path("s4g.csv")) if r["object"] == "NGC5088"]
    da, _, _ = distance_draws(src, {"group_pgc": ""}, {}, np.random.default_rng(5088),
                              FlatLambdaCDM(H0=100*H, Om0=OM, Ob0=OB), {})
    assert (da > 0).all()
    logm, _, abundance = np.loadtxt("hmf.csv", delimiter=",", skiprows=1).T
    angles = (np.arange(N)+.5)*beam
    radius = da[:, None]*1000*angles/ARCSEC
    mat = contrasts(angles)
    stars, fields, summary, local, speeds = [], [], [], [], []
    settings = dict(base=(256, .125, .2, .1, 12., 20),
                    small=(128, .125, .2, .1, 12., 20),
                    fine=(256, .0625, .2, .1, 12., 20),
                    thick=(256, .125, .4, .2, 12., 20),
                    short=(256, .125, .2, .1, 10., 20),
                    rebin=(256, .125, .2, .1, 12., 10))
    for ml in (.5, .7):
        # Paired variates across all gas, stellar M/L and numerical choices.
        rng = np.random.default_rng(50881)
        mstar = ml*3631*10**(-.4*float(cat["mag1"]))/F10*(da*1e5)**2
        halo, _ = halo_draws(mstar, logm, abundance, rng, .15)
        c = 10**(.905-.101*np.log10(halo*H/1.e12)+.11*rng.standard_normal(DRAWS))
        dark, _ = nfw_speed_squared(halo, c, radius)
        profiles = {bins: annuli(beam, ml, bins) for bins in (10, 20)}
        stars.extend(profiles[10]+profiles[20])
        for gas, (p, inc) in models.items():
            for case, (n, dx, hs, hg, cut, bins) in settings.items():
                if case != "base" and gas != "strong":
                    continue
                spec = dict(ml=ml, gas=gas, inclination_deg=inc, case=case, bins=bins, cutoff_beams=cut)
                print(spec, flush=True)
                source = dict(src, full_stellar_annuli=N, supported_radius_arcsec=cut*beam)
                rows = solve(profiles[bins], p, source, str(ml), (n, dx, hs, hg, 1.),
                             int(os.environ["SLURM_CPUS_PER_TASK"]))
                fields.extend(dict(row, **spec) for row in rows)
                gb, gq = np.array([[r["g_baryon_m_s2"], r["g_qumond_m_s2"]] for r in rows]).T
                gn = gb + dark*1e6/(radius*KPC_M)
                assert (gn > 0).all() and (gq > 0).all()
                vq, vn = [np.sqrt(g*radius*KPC_M/1e6) for g in (gq, gn)]
                for j, a in enumerate(angles):
                    speeds.append(dict(spec, ring=j+1, arcsec=a, **stats("vq", vq[:, j]),
                                       **stats("vn", vn[:, j]), **stats("dv", (vq-vn)[:, j])))
                cq, cn = mat @ np.log10(gq), np.log10(gn) @ mat.T
                delta = cq-cn
                # Error propagation under either truth for identical independent speed errors.
                error = np.maximum(*[2/np.log(10)*np.sqrt(v**-2 @ (mat**2).T) for v in (vq, vn)])
                for j in range(N-2):
                    local.append(dict(spec, ring=j+2, arcsec=angles[j+1], cq_dex=cq[j],
                                      **stats("cn_dex", cn[:, j]), **stats("gap_dex", delta[:, j]),
                                      positive_fraction=np.mean(delta[:, j] > 0),
                                      **stats("unit_snr_kms", abs(delta[:, j])/error[:, j])))
                row = dict(spec, **stats("da_mpc", da), **stats("mstar", mstar), **stats("m200c", halo))
                for start in (0, 2):
                    x = angles[start:]/angles[-1]
                    q, _ = np.linalg.qr(np.vander(x, 3))
                    residual = (vq-vn)[:, start:] @ (np.eye(len(x))-q @ q.T)
                    row.update(stats("shape_norm_kms_from"+str(start+1), np.linalg.norm(residual, axis=1)))
                summary.append(row)
    assert len(summary) == 18 and len(local) == 144
    for key, table in (("stars", stars), ("fields", fields), ("summary", summary),
                       ("local", local), ("speeds", speeds)):
        write(key+".csv", table)


if __name__ == "__main__":
    main()
