"""DDO 52 conditional forecast without fitting or selecting on the observed rotation curve."""
import json
from pathlib import Path

import numpy as np
from scipy.linalg import toeplitz

from ddo52_octant_noise import pixels, sky_covariance
from ddo52_profile_flow import profile_inputs, channel_model, joint_profiles
from ddo52_hi_refit import PUBLISHED_ANGLES, SYSTEMIC_KMS


def common_channels(velocity, off, lags):
    # Retain the central band, with no modeled covariance to the calibration planes.
    off = np.asarray(off)
    if (off.ndim != 1 or off.dtype.kind not in "iu" or not len(off)
            or off.min() < 0 or off.max() >= len(velocity) or not np.all(np.diff(off)>0)
            or not np.all(np.diff(velocity)<0) or not np.isfinite(velocity).all()):
        raise ValueError("Invalid channel grid")
    left = off[velocity[off] > SYSTEMIC_KMS]
    right = off[velocity[off] < SYSTEMIC_KMS]
    if not len(left) or not len(right) or lags < 0:
        raise ValueError("Require flanking calibration channels")
    use = np.arange(left.max()+lags+1,right.min()-lags)
    if not len(use) or not velocity[use[0]] > SYSTEMIC_KMS > velocity[use[-1]]:
        raise ValueError("Missing central band")
    return use


def forecast(meta, matrix, velocity, widths, cube):
    stats = meta["off_line_noise"]
    off = stats["channels_zero_based"]
    corr = stats["spectral_noise_correlations"]
    use = common_channels(velocity,off,len(corr))
    lag = np.zeros(len(use))
    lag[0] = 1.
    lag[1:len(corr)+1] = [corr[str(i)]["median"] for i in range(1,len(corr)+1)]
    spectral = toeplitz(lag)
    inc,pa = np.deg2rad(PUBLISHED_ANGLES)
    r = np.repeat([36.,72.,108.],8)
    theta = np.tile(np.arange(8)*np.pi/4,3)
    offsets = np.column_stack([r*np.cos(theta),r*np.cos(inc)*np.sin(theta)])
    sky = offsets@np.array([[np.sin(pa),np.cos(pa)],[np.cos(pa),-np.sin(pa)]])
    sample = pixels(meta["centre_zero_based"]+np.linalg.solve(matrix,sky.T).T,cube.shape[1:])
    spatial = sky_covariance(cube,off,sample,stats["median_channel_rms_jy_beam"])
    weights,flux,basis,base = profile_inputs(meta,matrix,sample)
    models = {}
    for name,los in base.items():
        models[name],chol,a,c = channel_model(weights,flux,los,basis,velocity[use],widths[use],
            np.full(len(r),SYSTEMIC_KMS),np.inf,spatial,spectral,False)
        if len(a) != len(r)*len(use):
            raise ValueError("Channel selection depends on aperture")
    return dict(calibration_channels=off,forecast_channels=use.tolist(),guard_lags=len(corr),
                velocity_range_kms=[float(velocity[use[-1]]),float(velocity[use[0]])],
                apertures=len(r),data_dimension=len(a),aligned=False,
                fixed_systemic_kms=SYSTEMIC_KMS,geometry_deg=list(PUBLISHED_ANGLES),
                spatial_covariance=spatial.tolist(),spectral_first_row=lag.tolist(),
                **joint_profiles(models,chol,basis))


if __name__ == "__main__":
    from astropy.io import fits
    from astropy.wcs import WCS
    from ddo52_fixed_field import RESULTS, sha256
    crop = Path("/gpfs/kjhan/RAR_QUMOND/analysis/ddo52_hi_refit_1746289/products/natural_crop.fits")
    metadata = RESULTS/"ddo52_hi_refit_1746289/products/cube_input.json"
    if (sha256(crop) != "c986e1ecaff33ec290b9e020b5317809b6fbc5d3e0993f5a0de39ce9cbded8f7"
            or sha256(metadata) != "5e6ba8ce43d50ec5607224577f9da1230ec4849c4000560f5066183828a1d86b"):
        raise ValueError("Unexpected pilot input")
    meta = json.loads(metadata.read_text())
    with fits.open(crop) as hdus:
        cube = hdus[0].data
        np.testing.assert_array_equal(cube.shape,meta["shape"])
        wcs = WCS(hdus[0].header)
        v = wcs.spectral.pixel_to_world(np.arange(len(cube))).to_value("km/s")
        np.testing.assert_allclose(v,meta["channel_velocity_km_s"],atol=1.e-6,rtol=0)
        widths = abs(np.diff(wcs.spectral.pixel_to_world(np.arange(len(cube)+1)-.5).to_value("km/s")))
        output = forecast(meta,wcs.celestial.pixel_scale_matrix*3600,v,widths,cube)
    with Path("forecast.json").open("x") as stream:
        json.dump(output,stream,indent=2,allow_nan=False)
