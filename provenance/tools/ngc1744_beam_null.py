"""Differential beam smearing of a symmetric velocity field on masked H I light."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

from ddo154_hi_force import write_csv
from ngc1744_disc import disc_offsets
from ngc1744_odd import M_PER_KPC, contrast_weights
from ngc1744_rar import RADII, KPC_PER_ARCSEC

ANGLE = np.arange(-5,6)*2*np.pi/64
PROJECTION = np.sin(np.deg2rad(62))*np.cos(ANGLE)


def covariance(beam):
    """Gaussian covariance in disc arcseconds from sky FWHM and PA east of north."""
    pa = np.deg2rad(beam["restoring_beam_pa_deg"])+np.array([0.,np.pi/2])
    axes = np.array(disc_offsets(np.sin(pa),np.cos(pa)))
    scale = np.asarray(beam["restoring_beam_arcsec"])**2/(8*np.log(2))
    return (axes*scale)@axes.T


def beam_weights(points, flux, targets, cov, *, cutoff=5.):
    """Flux-weight the centroid with an elliptical kernel truncated in sigma units."""
    if not np.all(np.isfinite(flux) & (flux>=0)):
        raise ValueError("Invalid light or projected speed")
    if np.linalg.eigvalsh(cov).min() <= 0:
        raise ValueError("Target beam cannot be reached by additional smoothing")
    transform = np.linalg.inv(np.linalg.cholesky(cov)).T
    samples = cKDTree(points@transform)
    queries = cKDTree(targets.reshape(-1,2)@transform)
    if not np.isfinite(cutoff) or cutoff <= 0:
        raise ValueError("Invalid beam cutoff")
    kernel = queries.sparse_distance_matrix(samples,cutoff,output_type="coo_matrix")
    kernel.data = np.exp(-.5*kernel.data**2)
    norm = kernel@flux
    kernel.data *= flux[kernel.col]
    kernel.data /= np.where(norm>0,norm,1.)[kernel.row]
    return kernel.tocsr(), norm>0


def smooth(points, flux, velocity, targets, cov):
    if not np.isfinite(velocity).all():
        raise ValueError("Invalid projected speed")
    weights, valid = beam_weights(points, flux, targets, cov)
    result = weights@velocity
    result[~valid] = np.nan
    return result.reshape(targets.shape[:-1])


def contrasts(los, delta):
    # Each triplet uses all eleven pairs. Never reweight incomplete sectors silently.
    plus,minus = los-delta
    diff = np.mean((plus**2-minus**2)/PROJECTION**2,axis=1)*1.e6/(RADII*M_PER_KPC)
    summed = np.mean(plus+minus,axis=1)
    indices, weights = contrast_weights(np.log10(RADII),2)
    for idx,w in zip(indices,weights,strict=True):
        valid = np.isfinite(diff[idx]).all()
        centered = None
        if valid:
            # Remove one common zero point per triplet before squaring.
            pair = los[:,idx]
            a,b = pair-pair.mean()
            radial = np.mean((a-b)*(a+b)/PROJECTION**2,axis=1)
            centered = float(w@(radial*1.e6/(RADII[idx]*M_PER_KPC)))
        yield dict(centered_accel_m_s2=centered,inner_kpc=RADII[idx[0]],middle_kpc=RADII[idx[1]],outer_kpc=RADII[idx[2]],
                   vsys_offset_kms=delta,complete=bool(valid),
                   false_accel_m_s2=float(w@diff[idx]) if valid else None,
                   los_sum_kms=float(w@summed[idx]) if valid else None)


def geometry(points,offset,vflat,turn):
    # The velocity field is centred on H I. Only the assumed sampling centre moves.
    targets = (RADII[:,None,None]/KPC_PER_ARCSEC)*np.stack((np.cos(ANGLE),np.sin(ANGLE)),axis=1)
    targets = np.stack((targets,-targets))+offset
    x,y = points.T
    velocity = vflat*np.sin(np.deg2rad(62))*x/np.sqrt(x*x+y*y+turn**2)
    return targets,velocity


def experiment(points,flux,cov,offset,vflat,turn):
    targets,velocity = geometry(points,offset,vflat,turn)
    measured = smooth(points,flux,velocity,targets,cov)
    symmetric = smooth(np.vstack((points,-points)),np.tile(flux,2),np.r_[velocity,-velocity],targets,cov)
    for label,los in (("masked",measured),("symmetrized",symmetric)):
        for delta in (0.,-1.,1.):
            for row in contrasts(los,delta):
                yield dict(light=label,**row)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("disc",type=Path)
    parser.add_argument("light",type=Path)
    parser.add_argument("output",type=Path)
    parser.add_argument("--vflat",required=True,type=float)
    parser.add_argument("--turn",required=True,type=float)
    args = parser.parse_args()
    if not np.isfinite([args.vflat,args.turn]).all() or min(args.vflat,args.turn)<=0:
        raise ValueError("Require positive speed and turnover radius")
    archive = Path(__file__).resolve().parents[1]/"results/ngc1744_hi_1737671/measured/summary.json"
    beams = {m["configuration"]:covariance(m) for m in json.loads(archive.read_text())["maps"]}
    cov = beams["r10_t00"]-beams["r00_t00"]
    with np.load(args.disc/"r00_t00.npz") as gas:
        points = np.column_stack((gas["major_arcsec"],gas["minor_arcsec"]))
        flux = gas["hi_msun"]
    with np.load(args.light/"P3_light.npz") as stars:
        offset = stars["origin_in_hi_disc_arcsec"]
    from ngc1744_noise import propagate, beam_covariance
    noise = {}
    rows = []
    for centre,shift in (("HI",np.zeros(2)),("P3",offset)):
        targets,velocity = geometry(points,shift,args.vflat,args.turn)
        weights, valid = beam_weights(points,flux,targets,cov)
        response = propagate(weights@velocity,valid,(weights@weights.T).toarray())
        noise.update({centre+"_"+name:value for name,value in response.items()})
        correlated = beam_covariance(points,beams["r00_t00"],weights)
        response = propagate(weights@velocity,valid,correlated)
        noise.update({centre+"_beam_"+name:value for name,value in response.items()})
        del weights
        for row in experiment(points,flux,cov,shift,args.vflat,args.turn):
            rows.append(dict(centre=centre,dx_arcsec=shift[0],dy_arcsec=shift[1],
                             vflat_kms=args.vflat,turn_arcsec=args.turn,**row))
    write_csv(args.output,rows)
    with args.output.with_suffix(".npz").open("xb") as stream:
        np.savez_compressed(stream,**noise)


if __name__ == "__main__":
    main()
