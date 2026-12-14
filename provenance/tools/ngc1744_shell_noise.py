"""Velocity-blind simultaneous sensitivity of the forward halo test to LOS noise."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.special import erfc

from ngc1744_beam_transfer import apertures, beam_weights, covariance, sha256
from ngc1744_beam_null import RADII
from ngc1744_noise import beam_covariance


def union_radius(sd, alpha):
    """Upper quantile of the maximum absolute Gaussian error by a union bound."""
    sd = sd[sd>0]
    if not len(sd):
        return 0.
    low, high = 0.,float(sd.max()*np.sqrt(2*np.log(2*len(sd)/alpha)))
    for _ in range(60):
        mid = (low+high)/2
        if erfc(mid/(np.sqrt(2)*sd)).sum()>alpha:
            low = mid
        else:
            high = mid
    return high


def sensitivity(cov, alpha=.05):
    """Both minimax residuals ignore a common shift and are 1-Lipschitz in sup norm."""
    if (cov.ndim!=2 or not len(cov) or cov.shape[0]!=cov.shape[1] or not 0<alpha<1
            or not np.isfinite(cov).all() or not np.allclose(cov,cov.T,atol=1e-14,rtol=1e-12)
            or np.linalg.eigvalsh(cov)[0] < -1e-12):
        raise ValueError("Invalid noise covariance or tail probability")
    diag = np.diag(cov)
    i,j = np.triu_indices(len(cov),1)
    diff = np.maximum(0.,diag[i]+diag[j]-2*cov[i,j])
    pair = .5*union_radius(np.sqrt(diff),alpha)
    centered = np.maximum(0.,diag-2*cov.mean(axis=1)+cov.mean())
    mean = union_radius(np.sqrt(centered),alpha)
    radius = min(pair,mean)
    return dict(half_range_bound=pair,mean_centered_bound=mean,
                residual_change=radius,ordering_cost_change=2*radius)


def forecast(points, flux, fine, coarse):
    targets = apertures()
    weights,valid = beam_weights(points,flux,targets,coarse-fine)
    shape = targets.shape[:-1]
    complete = valid.reshape(shape).all(axis=(0,2))
    if not complete.any():
        raise ValueError("No complete opposite sectors")
    keep = np.broadcast_to(complete[None,:,None],shape).ravel()
    weights = weights[keep]
    weights.eliminate_zeros()
    np.testing.assert_allclose(np.asarray(weights.sum(axis=1)).ravel(),1.,rtol=0,atol=1.e-12)
    cov = dict(independent=(weights@weights.T).toarray(),beam=beam_covariance(points,fine,weights))
    cases = {k:sensitivity(v) for k,v in cov.items()}
    return dict(radii_kpc=RADII[complete].tolist(),apertures=int(keep.sum()),
                contributing_pixels=int(np.unique(weights.indices).size),
                probability_at_least=.95,per_unit_pixel_sd=cases,
                worst_ordering_cost_change_per_unit_pixel_sd=max(v["ordering_cost_change"] for v in cases.values()))


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("gas",type=Path)
    cli.add_argument("beams",type=Path)
    cli.add_argument("output",type=Path)
    args = cli.parse_args()
    maps = {m["configuration"]:covariance(m) for m in json.loads(args.beams.read_text())["maps"]}
    with np.load(args.gas) as data:
        points = np.column_stack([data[k+"_arcsec"] for k in ("major","minor")])
        report = forecast(points,data["hi_msun"],maps["r00_t00"],maps["r10_t00"])
    report.update(gas_sha256=sha256(args.gas),beam_metadata_sha256=sha256(args.beams))
    with args.output.open("x") as stream:
        json.dump(report,stream,allow_nan=False,indent=2)
