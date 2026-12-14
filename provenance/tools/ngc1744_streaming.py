"""Prescribed streaming sensitivity with a common annular H I pressure gradient."""
from dataclasses import dataclass

import numpy as np
from scipy.interpolate import PchipInterpolator

from ngc1744_source import KPC_PER_ARCSEC


def density_gradient(edges_arcsec, mass):
    """Return d log Sigma / d log R from the contiguous positive inner profile."""
    edges = np.asarray(edges_arcsec,dtype=float)*KPC_PER_ARCSEC
    mass = np.asarray(mass,dtype=float)
    if (edges.shape != (mass.size+1,) or mass.ndim!=1 or not np.isfinite(edges).all()
            or edges[0]!=0 or not np.all(np.diff(edges)>0) or not np.isfinite(mass).all()
            or np.any(mass<0)):
        raise ValueError("Invalid annular H I profile")
    stop = int(np.argmax(mass==0)) if np.any(mass==0) else mass.size
    if stop<3:
        raise ValueError("Insufficient contiguous inner profile")
    radius = (edges[1:]+edges[:-1])[:stop]/2
    log_density = np.log(mass[:stop]/np.diff(edges**2)[:stop])
    # Interpolating in R² imposes a finite, even continuation near the centre.
    slope = PchipInterpolator(radius**2,log_density,extrapolate=False).derivative()

    def evaluate(r):
        return 2*r**2*slope(np.maximum(r,radius[0])**2)

    return evaluate


@dataclass(frozen=True)
class Streaming:
    sigma_kms: float
    radial_kms: float
    gradient: object

    def __post_init__(self):
        if not np.isfinite([self.sigma_kms,self.radial_kms]).all() or self.sigma_kms<0:
            raise ValueError("Invalid streaming parameters")

    def project(self, radius, circular_squared, x, y):
        # Constant dispersion and thickness. Radial flow is a projection perturbation.
        squared = circular_squared.copy()
        if self.sigma_kms:
            squared += self.sigma_kms**2*self.gradient(radius)
        radial = self.radial_kms*np.minimum(radius/(32*KPC_PER_ARCSEC),1.)
        ok = (circular_squared>0) & (squared>0) & np.isfinite(squared)
        los = np.full_like(radius,np.nan)
        los[ok] = np.sin(np.deg2rad(62))*(np.sqrt(squared[ok])*x[ok]+radial[ok]*y[ok])
        los[radius==0] = 0.
        return los
