"""Opposite-sector linear acceleration contrasts for a centred spherical-halo null."""
import numpy as np

from ngc2403_radial_contrast import contrast_weights
from ngc2403_cpu512_radial_holdout import M_PER_KPC

MODELS = ("newton","nfw","local","qumond")


def sides(pair):
    """Identical angular apertures, positive major axis first. Use means for linearity."""
    radial = pair[0]
    if radial.ndim != 2 or radial.shape[1] != 64 or not np.isfinite(radial).all():
        raise ValueError("Require 64 finite radial accelerations per ring")
    offsets = np.arange(-5,6)
    return np.stack([radial[:,(offsets+axis)%64].mean(axis=1) for axis in (0,32)])


def velocity_proxies(radii, radial, inclination_deg=62.):
    """Derivative of side-differenced v^2/R per km/s of adopted minus true Vsys.

    Assume positive major axis recedes and a pressureless velocity proxy.
    Return NaN for a ring if any required sightline lacks an inward solution.
    """
    if radial.shape != (len(radii),64) or not np.all(np.isfinite(radii) & (radii > 0)):
        raise ValueError("Invalid radii or sample shape")
    if not 0 < inclination_deg < 90:
        raise ValueError("Invalid inclination")
    offsets = np.arange(-5,6)
    projection = np.sin(np.deg2rad(inclination_deg))*np.cos(2*np.pi*offsets/64)
    selected = np.stack([radial[:,(offsets+axis)%64] for axis in (0,32)])
    usable = np.all(np.isfinite(selected) & (selected>0),axis=(0,2))
    radius_m = radii[usable,None]*M_PER_KPC
    speed = np.sqrt(selected[:,usable,:]*radius_m)
    derivative = np.full(len(radii),np.nan)
    derivative[usable] = -2000*np.mean(speed.sum(axis=0)/projection,axis=1)/radius_m[:,0]
    # Mean of paired LOS sums. A common velocity zero point contributes
    # twice the offset, removed by the subsequent radial contrast.
    summed = np.full(len(radii),np.nan)
    summed[usable] = np.mean((speed[0]-speed[1])*projection,axis=1)/1000
    return derivative, summed


def odd_features(radii, fields):
    triplets, weights = contrast_weights(np.log10(radii),2)
    for morph in ("resolved","circular"):
        def sectors(suffix):
            return {m:sides(fields[f"{morph}_{m}{suffix}"]) for m in MODELS}

        raw, relative = sectors(""), sectors("_relative")
        # A spatially constant acceleration projects to a radius-independent
        # offset on each side. Only the weighted three-ring contrast removes it.
        def contrasts(values):
            return {m:np.sum((v[0]-v[1])[triplets]*weights,axis=1) for m,v in values.items()}

        signals, shifted = contrasts(raw), contrasts(relative)
        for model in MODELS:
            np.testing.assert_allclose(signals[model],shifted[model],rtol=1e-10,atol=1e-23)
        np.testing.assert_allclose(signals["nfw"],signals["newton"],rtol=1e-10,atol=1e-23)
        slopes, sums = {}, {}
        for model in ("nfw","local","qumond"):
            derivative, summed = velocity_proxies(radii,fields[f"{morph}_{model}"][0])
            sums[model] = np.sum(summed[triplets]*weights,axis=1)
            slopes[model] = np.sum(derivative[triplets]*weights,axis=1)
        for j,idx in enumerate(triplets):
            row = dict(morphology=morph,inner_kpc=radii[idx[0]],middle_kpc=radii[idx[1]],outer_kpc=radii[idx[2]])
            baryons = raw["newton"][:,idx]
            row["max_side_gbar_mismatch_dex"] = (float(np.max(np.abs(np.log10(baryons[0]/baryons[1]))))
                                                  if np.all(baryons>0) else None)
            for model in MODELS:
                row[model+"_m_s2"] = signals[model][j]
            for model,values in slopes.items():
                value = sums[model][j]
                row[model+"_los_sum_contrast_kms"] = value if np.isfinite(value) else None
                row[model+"_vsys_slope_m_s2_per_kms"] = values[j] if np.isfinite(values[j]) else None
            for control in ("nfw","local"):
                gap = signals["qumond"][j]-signals[control][j]
                row["excess_over_"+control+"_m_s2"] = gap
                slope = slopes[control][j]
                # A scale, not an inferred velocity error or a valid large-offset solution.
                row[control+"_equivalent_vsys_kms"] = (gap/slope if np.isfinite(slope)
                                                        and abs(slope)>1e-25 else None)
            yield row
