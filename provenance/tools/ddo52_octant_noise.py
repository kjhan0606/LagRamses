"""Natural DDO 52 pilot only. Fixed-window centroid noise with separable covariance."""
import csv
import json
from pathlib import Path

import numpy as np
from scipy.linalg import toeplitz


def pixels(xy, shape):
    """Bilinear sampling of the already beam-convolved sky. Positions are x,y."""
    lo = np.floor(xy).astype(int)
    offsets = np.array([[0,0],[1,0],[0,1],[1,1]])
    points = lo[:,None,:]+offsets
    if np.any(points<0) or np.any(points>=np.array(shape[::-1])):
        raise ValueError("Sky position outside crop")
    weights = np.prod(1-abs(xy[:,None,:]-points),axis=2)
    return points[:,:,1],points[:,:,0],weights


def sky_covariance(cube, channels, sample, rms):
    """Periodic, stationary autocovariance of the line-free maps at subpixel offsets."""
    y,x,w = sample
    power = 0.
    for channel in channels:
        plane = cube[channel].astype(float)
        power += abs(np.fft.rfft2(plane-plane.mean()))**2
    cov = np.fft.irfft2(power,s=cube.shape[1:])
    if not (np.isfinite(cov).all() and cov[0,0]>0 and rms>0):
        raise ValueError("Invalid off-line power")
    cov *= rms**2/cov[0,0]
    grid = cov[np.subtract.outer(y,y),np.subtract.outer(x,x)]
    return np.einsum("ia,iajb,jb->ij",w,grid,w)


def centroid_noise(lines, velocity, widths, centres, halfwidth, spatial, spectral, *, details=False):
    if lines.shape!=(24,len(velocity)) or not np.isfinite(lines).all():
        raise ValueError("Expected 24 finite spectra")
    if (min(centres)-halfwidth<min(velocity) or max(centres)+halfwidth>max(velocity)
            or np.any(widths<=0)):
        raise ValueError("Incomplete spectral coverage")
    np.linalg.cholesky(spectral)
    mask = abs(velocity[None,:]-centres[:,None])<=halfwidth
    window = widths*mask
    flux = (lines*window).sum(axis=1)
    noise = np.sqrt(np.diag(spatial)*np.diag(window@spectral@window.T))
    if not np.all(np.isfinite(noise)&(noise>0)):
        raise ValueError("Undefined flux errors")
    snr = flux/noise
    good = snr>=5.
    answer = dict(halfwidth_kms=halfwidth,flux_snr=snr.tolist(),rings=[])
    # Do not replace weak apertures with a velocity or a zero residual.
    gradient = np.zeros_like(window,dtype=float)
    centroid = (lines[good]*window[good])@velocity/flux[good]
    gradient[good] = window[good]*(velocity-centroid[:,None])/flux[good,None]
    covariance = spatial*(gradient@spectral@gradient.T)
    projection = np.kron(np.eye(3),(-1.)**np.arange(8)/8)
    ring_cov = projection@covariance@projection.T
    for i,r in enumerate((36,72,108)):
        sel = slice(8*i,8*i+8)
        row = dict(radius_arcsec=r,usable=int(good[sel].sum()))
        if row["usable"]==8:
            row["alternating_sigma_kms"] = float(np.sqrt(ring_cov[i,i]))
        answer["rings"].append(row)
    if good.all():
        t = np.log(2)/np.log(3)
        bend = np.array([t-1,1.,-t])
        answer.update(status="ok",ring_covariance_kms2=ring_cov.tolist(),
                      bend_sigma_kms=float(np.sqrt(bend@ring_cov@bend)))
    else:
        answer["status"] = "insufficient_flux"
    if details:
        # A missing aperture invalidates the ring. Never average the surviving subset.
        measured = np.full(24,np.nan)
        measured[good] = centroid
        alternating = measured.reshape(3,8)@((-1.)**np.arange(8)/8)
        return answer,alternating,gradient
    return answer


def window_shift(narrow,wide,spatial,spectral):
    """Propagate the wide-minus-narrow estimator on the same noisy spectra."""
    a,b = narrow[0],wide[0]
    if not a["halfwidth_kms"]<b["halfwidth_kms"]:
        raise ValueError("Expected increasing window widths")
    delta = wide[1]-narrow[1]
    gradient = wide[2]-narrow[2]
    projection = np.kron(np.eye(3),(-1.)**np.arange(8)/8)
    cov = projection@(spatial*(gradient@spectral@gradient.T))@projection.T
    rows = []
    for i,x in enumerate(delta):
        row = dict(radius_arcsec=(36,72,108)[i])
        if np.isfinite(x):
            row.update(shift_kms=float(x),sigma_kms=float(np.sqrt(cov[i,i])))
        rows.append(row)
    report = dict(rings=rows,status="insufficient_flux")
    if np.isfinite(delta).all():
        t = np.log(2)/np.log(3)
        bend = np.array([t-1,1.,-t])
        report.update(status="ok",covariance_kms2=cov.tolist(),
                      bend_shift_kms=float(bend@delta),bend_sigma_kms=float(np.sqrt(bend@cov@bend)))
    return report


def main():
    import argparse
    cli = argparse.ArgumentParser()
    cli.add_argument("--matched",action="store_true")
    cli.add_argument("--profiles",action="store_true")
    args = cli.parse_args()
    from astropy.io import fits
    from astropy.wcs import WCS
    from ddo52_hi_refit import PUBLISHED_ANGLES, SYSTEMIC_KMS
    from ddo52_fixed_field import RESULTS, sha256

    products = RESULTS/"ddo52_hi_refit_1746289/products"
    crop = Path("/gpfs/kjhan/RAR_QUMOND/analysis/ddo52_hi_refit_1746289/products/natural_crop.fits")
    meta_path,profile = products/"cube_input.json",products/"comparison.csv"
    if list(map(sha256,[crop,meta_path,profile])) != [
            "c986e1ecaff33ec290b9e020b5317809b6fbc5d3e0993f5a0de39ce9cbded8f7",
            "5e6ba8ce43d50ec5607224577f9da1230ec4849c4000560f5066183828a1d86b",
            "39f2a2406fcebabed02ba3d37c11c059617446d882724e52fe05037c5aae8e74"]:
        raise ValueError("Unexpected pilot inputs")
    meta = json.loads(meta_path.read_text())
    stats = meta["off_line_noise"]
    with profile.open() as f:
        speeds = {float(row["radius_arcsec"]):float(row["vrot_published_km_s"]) for row in csv.DictReader(f)}
    inc,pa = np.deg2rad(PUBLISHED_ANGLES)
    r = np.repeat([36,72,108],8)
    theta = np.tile(np.arange(8)*np.pi/4,3)
    offsets = np.column_stack([r*np.cos(theta),r*np.cos(inc)*np.sin(theta)])
    sky = offsets@np.array([[np.sin(pa),np.cos(pa)],[np.cos(pa),-np.sin(pa)]])
    centres = SYSTEMIC_KMS+np.sin(inc)*np.cos(theta)*np.array([speeds[x] for x in r])
    with fits.open(crop) as hdus:
        cube = hdus[0].data
        np.testing.assert_array_equal(cube.shape,meta["shape"])
        wcs = WCS(hdus[0].header)
        matrix = wcs.celestial.pixel_scale_matrix*3600
        xy = meta["centre_zero_based"]+np.linalg.solve(matrix,sky.T).T
        sample = pixels(xy,cube.shape[1:])
        y,x,w = sample
        lines = np.einsum("cia,ia->ic",cube[:,y,x],w)
        spatial = sky_covariance(cube,stats["channels_zero_based"],sample,stats["median_channel_rms_jy_beam"])
        n = len(cube)
        v = wcs.spectral.pixel_to_world(np.arange(n)).to_value("km/s")
        np.testing.assert_allclose(v,meta["channel_velocity_km_s"],atol=1.e-6,rtol=0)
        widths = abs(np.diff(wcs.spectral.pixel_to_world(np.arange(n+1)-.5).to_value("km/s")))
    lag = np.zeros(n)
    lag[0] = 1.
    lag[1:4] = [stats["spectral_noise_correlations"][str(i)]["median"] for i in (1,2,3)]
    spectral = toeplitz(lag)
    estimates = [centroid_noise(lines,v,widths,centres,h,spatial,spectral,details=True) for h in (16.,24.)]
    result = [entry[0] for entry in estimates]
    with Path("noise.json").open("x") as f:
        json.dump(result,f,indent=2,allow_nan=False)
    if args.profiles:
        from ddo52_profile_flow import experiment
        profiles = experiment(meta,matrix,sample,v,widths,centres,spatial,spectral,1746289)
        with Path("profiles.json").open("x") as f:
            json.dump(profiles,f,indent=2,allow_nan=False)
    if args.matched:
        from ddo52_octant_spectra import compare
        rows = compare(meta,matrix,sample,v,widths,centres,result)
        from ddo52_octant_spectra import observed_residuals
        paired = observed_residuals(rows,estimates,window_shift(*estimates,spatial,spectral))
        with Path("residuals.json").open("x") as f:
            json.dump(paired,f,indent=2,allow_nan=False)
        with Path("matched.json").open("x") as f:
            json.dump(rows,f,indent=2,allow_nan=False)


if __name__=="__main__":
    main()
