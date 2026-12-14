"""Opposite-sector linear acceleration contrasts for a centred spherical-halo null."""
import numpy as np

from ngc2403_radial_contrast import contrast_weights

MODELS = ("newton","nfw","local","qumond")


def sides(pair):
    """Identical angular apertures, positive major axis first. Use means for linearity."""
    radial = pair[0]
    if radial.ndim != 2 or radial.shape[1] != 64 or not np.isfinite(radial).all():
        raise ValueError("Require 64 finite radial accelerations per ring")
    offsets = np.arange(-5,6)
    return np.stack([radial[:,(offsets+axis)%64].mean(axis=1) for axis in (0,32)])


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
        for j,idx in enumerate(triplets):
            row = dict(morphology=morph,inner_kpc=radii[idx[0]],middle_kpc=radii[idx[1]],outer_kpc=radii[idx[2]])
            baryons = raw["newton"][:,idx]
            row["max_side_gbar_mismatch_dex"] = (float(np.max(np.abs(np.log10(baryons[0]/baryons[1]))))
                                                  if np.all(baryons>0) else None)
            for model in MODELS:
                row[model+"_m_s2"] = signals[model][j]
            for control in ("nfw","local"):
                row["excess_over_"+control+"_m_s2"] = signals["qumond"][j]-signals[control][j]
            yield row
