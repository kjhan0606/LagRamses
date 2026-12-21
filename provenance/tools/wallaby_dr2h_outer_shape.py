"""Shape of the outer three circular-speed predictions and their H I apertures."""
from pathlib import Path
import numpy as np
from astropy.cosmology import FlatLambdaCDM

from ngc2403_radial_contrast import contrast_weights
from rar_paper2_wallaby_mock_velocity import geometry, read_maps, spatial_setup
from rar_paper2_wallaby_nfw import (ARCSEC, DRAWS, H, KPC_M, OB, OM, PRIORS, distance_draws,
                                    halo_draws, nfw_speed_squared, read, write)
from wallaby_dr2h_centre_force import tangent

R = Path("provenance/results")
CAT = R/"dr2h_centre_force_1804743"
LIGHT = R/"dr2h_centre_force_1804753"
ORIGINAL = R/"rar_p2_dr2h_predict_1773349"
NAME = "WALLABY J125956-192430"


def selected(path, **keys):
    return [r for r in read(path) if r["name"] == NAME and all(r[k] == v for k,v in keys.items())]


def photometric_geometry(method, source):
    fits = R/"rar_p2_dr2h_profiles_1773173/geometry_fits.csv"
    base, = selected(fits, variant="r_outer")
    if method in ("g_outer", "z_outer", "r_full_excluding_psf"):
        alt, = selected(fits, variant=method)
        xy = alt["east_arcsec"], alt["north_arcsec"]
    elif method == "optical":
        xy = base["east_arcsec"], base["north_arcsec"]
    else:
        row, = [r for r in read(R/"dr2h_centre_1804734/annuli.csv") if r["target"]==NAME
                and r["centre"]==method and r["subpixels_per_axis"]=="8" and r["inner_beams"]=="0"]
        xy = tangent(source, row["ra_deg"], row["dec_deg"])
    return dict(base, east_arcsec=xy[0], north_arcsec=xy[1])


def beam_mixing(method, source, images, path):
    fit = photometric_geometry(method, source)
    field = spatial_setup(source, images, fit, read(path/"hi_profile.csv"))
    native_r = geometry(images["east"], images["north"], fit)[0]/field["beam"]
    origin_r = field["radius"]/field["beam"]
    unit = np.ones_like(origin_r)
    total = field["convolve_emission"](unit)
    rows = []
    for lo, hi in ((2.,5.), (2.5,4.5)):
        contributions = [field["convolve_emission"](part.astype(float))
                         for part in (origin_r < lo, (lo <= origin_r)&(origin_r < hi), hi <= origin_r)]
        np.testing.assert_allclose(sum(contributions),total,atol=1.e-10,rtol=1.e-11)
        for i in (2,3,4):
            mask = images["valid"] & (native_r >= i) & (native_r < i+1)
            fractions = [sub[mask].sum()/total[mask].sum() for sub in contributions]
            assert min(fractions) >= -1.e-10 and abs(sum(fractions)-1) < 1.e-10
            rows.append(dict(centre=method,aperture_mid_beams=i+.5,lower_beams=lo,upper_beams=hi,
                             flux_below=fractions[0],flux_inside=fractions[1],flux_above=fractions[2]))
    return rows


def percentiles(row, label, values):
    for key,value in zip(("p16","p50","p84"),np.percentile(values,[16,50,84])):
        row[f"{label}_{key}"] = value


def main():
    source, = selected(R/"rar_p2_dr2h_select_1773332/candidates.csv")
    group, = selected(R/"rar_p2_dr2h_groups_1773311/associations.csv")
    moment, = selected(R/"rar_p2_dr2h_optical_1769304/merged_manifest.csv")
    count, = selected(R/"rar_p2_dr2h_chancount_1773200/manifest.csv")
    assert moment["id"] == count["id"] and moment["plane"] == count["plane"]
    images = read_maps(source,{NAME:moment},{NAME:count},Path(moment["map_dir"]),
                       Path("/gpfs/kjhan/RAR_QUMOND/analysis/rar_p2_dr2h_chancount_1773200/channel_count"))
    hmf = np.genfromtxt(ORIGINAL/"hmf.csv", delimiter=",", names=True)
    radii = np.array([2.5,3.5,4.5])
    _, (w,) = contrast_weights(np.log10(radii),1)
    np.testing.assert_allclose([w.sum(),w@np.log10(radii)],0,atol=1.e-14)
    cosmology = FlatLambdaCDM(H0=100*H,Om0=OM,Ob0=OB)
    reference = np.load(ORIGINAL/"draws.npz")
    rows, mixing = [], []
    for method in ("optical","HI_catalogue","group_catalogue","SIMBAD","g_outer","z_outer","r_full_excluding_psf"):
        path = (CAT if (CAT/method).is_dir() else LIGHT)/method
        mixing.extend(beam_mixing(method,source,images,path))
        # Repeat the original candidate-0 sequence at each centre. The rank
        # in the halo mass posterior and the standard normal scatter are paired.
        rng = np.random.default_rng(20261218)
        da, _, mode = distance_draws(source,group,{},rng,cosmology,{})
        assert mode == "cmb_flow_300kms_conditional"
        radius = da[:,None]*1.e3/ARCSEC*radii*float(source["beam_major_arcsec"])
        for prior in PRIORS:
            key = f"candidate0_{prior}_"
            np.testing.assert_allclose(da,reference[key+"distance_mpc"],rtol=1.e-12)
            stars, = selected(path/"stellar_mass_summary.csv", prior=prior, template_lines="1")
            mstar = float(stars["enclosed_stellar_mass_per_DA_Mpc2"]) * da**2
            mass,_ = halo_draws(mstar,hmf["log10_M200c_solar"],hmf["dn_dlog10M_Mpc3"],rng,.15)
            conc = 10**(.905-.101*np.log10(mass*H/1.e12)+.11*rng.standard_normal(DRAWS))
            dark,_ = nfw_speed_squared(mass,conc,radius)
            table = selected(path/"forces.csv",prior=prior)
            settings = sorted({(r["full_nmesh"],r["full_box_beams"],r["taper_beams"]) for r in table})
            assert len(settings)==4
            for mesh,box,taper in settings:
                case = sorted([r for r in table if (r["full_nmesh"],r["full_box_beams"],r["taper_beams"])
                               == (mesh,box,taper) and float(r["radius_beams"])>=2.5], key=lambda r:float(r["radius_beams"]))
                np.testing.assert_array_equal([float(r["radius_beams"]) for r in case],radii)
                gb,gq = (np.array([float(r[k]) for r in case]) for k in ("g_baryon_m_s2","g_qumond_m_s2"))
                vq = np.sqrt(gq*radius*KPC_M/1.e6)
                vh = np.sqrt(gb*radius*KPC_M/1.e6+dark)
                if not (np.isfinite(vq).all() and np.isfinite(vh).all() and min(vq.min(),vh.min())>0):
                    raise ValueError("Invalid circular-speed prediction on an outer ring")
                if method=="optical" and (mesh,box)==("512","32.0"):
                    for item,current in (("radius_kpc",radius),("qumond_kms",vq),("nfw_kms",vh),
                                         ("halo_mass_msun",mass),("concentration",conc)):
                        np.testing.assert_allclose(current,reference[key+item],rtol=1.e-10)
                cq, ch = np.log10(vq)@w, np.log10(vh)@w
                diff = cq-ch
                assert np.ptp(cq)<1.e-12
                row = dict(centre=method,prior=prior,mesh=mesh,box_beams=box,taper_beams=taper,
                           qumond_shape_dex=cq[0], fraction_shape_gap_positive=(diff>0).mean(),
                           fraction_q_faster_middle=(vq[:,1]>vh[:,1]).mean())
                percentiles(row,"nfw_shape_dex",ch)
                percentiles(row,"shape_gap_dex",diff)
                percentiles(row,"middle_speed_gap_kms",vq[:,1]-vh[:,1])
                rows.append(row)
    assert len(rows)==56 and len(mixing)==42
    write(Path("shape.csv"),rows)
    write(Path("mixing.csv"),mixing)


if __name__ == "__main__":
    main()
