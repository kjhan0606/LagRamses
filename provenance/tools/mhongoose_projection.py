"""Intrinsic and projected radial changes of opposite-side differences, without velocities from data."""
import json
import sys
from pathlib import Path

import numpy as np
from scipy.spatial.distance import cdist

from ddo52_fixed_field import (contrast_weights, halo_parameters, dm_v2, dc14_dm_v2, M_PER_KPC,
                               write_csv)
from eso_pair_sources import axes
from mhongoose_odd import CASES, CONFIGS, MESHES, NORMS, RADII, RAYS, path_to
from ngc1744_beam_null import beam_weights
from ngc1744_halo_transfer import OFFSETS
from ngc1744_rar import empirical_rar

INDEX,BEND = contrast_weights(np.log10(RADII),2)
FILTER = np.stack([np.tile([-1.,0.,1.],(len(BEND),1)),BEND])
ANGLE = RAYS*2*np.pi/64
DIRECTIONS = np.stack((np.cos(ANGLE),np.sin(ANGLE)),axis=-1)
SHAPE = (len(RADII),2,11)
TAGS = ("step","bend")
PROFILES = ("nfw","dc14")


def contrast(field,side=-1):
    if field.shape!=SHAPE or side not in (-1,1):
        raise ValueError("Expected all 11 pairs on 13 rings")
    diff = np.mean(field[:,0]+side*field[:,1],axis=-1)
    return (FILTER*diff[INDEX]).sum(axis=-1)


def vector_offset(xy,acceleration):
    return xy@acceleration/np.linalg.norm(xy,axis=-1)


def beam(meta,cfg):
    entry = meta["radio"][cfg]
    p = np.deg2rad(entry["restoring_beam_pa_deg"])+np.array([0.,np.pi/2])
    matrix = axes(meta["inc_deg"],meta["pa_deg"])@np.stack((np.sin(p),np.cos(p)))
    widths = meta["kpc_arcsec"]*np.array(entry["restoring_beam_arcsec"])
    return (matrix*(widths**2/(8*np.log(2))))@matrix.T


def noise(targets,cov):
    # Covariance of centroid errors from white noise smoothed by one target beam.
    coords = targets.reshape(-1,2)@np.linalg.inv(np.linalg.cholesky(cov)).T
    corr = np.exp(-cdist(coords,coords,metric="sqeuclidean")/4)
    weights = np.zeros((2,9,len(RADII)))
    weights[:,np.arange(9)[:,None],INDEX] = FILTER
    linear = np.broadcast_to(weights[:,:,:,None,None]/11,(2,9,*SHAPE)).reshape(18,-1)
    np.testing.assert_allclose(linear.sum(axis=1),0,atol=1e-14)
    return linear@corr@linear.T


def put_los(weights,valid,speeds):
    bad = ~np.isfinite(speeds)
    result = weights@np.where(bad,0.,speeds)
    result[~valid | ((weights@bad.astype(float))>0)] = np.nan
    return result.reshape(SHAPE)


def los_speed(g,r,projection):
    return np.sqrt(np.where(g>0,g,np.nan)*r*M_PER_KPC/1.e6)*projection


def halo_family(radii,mass):
    for ds,dc in OFFSETS:
        params = halo_parameters(mass,ds,dc)
        yield f"nfw_{ds:.2f}_{dc:.2f}",dm_v2(radii,*params)*1.e6/(M_PER_KPC*radii)
        try:
            v2,_ = dc14_dm_v2(radii,mass,*params)
        except ValueError as exc:
            if not str(exc).startswith("Stellar-to-dark mass ratio outside DC14 calibration"):
                raise
            yield f"dc14_{ds:.2f}_{dc:.2f}",None
        else:
            yield f"dc14_{ds:.2f}_{dc:.2f}",v2*1.e6/(M_PER_KPC*radii)


def scenario(meta,archive,points,flux,cfg,mesh,ml):
    """Return all models for identical light, origin, gas, and mass normalization."""
    name = f"{cfg}_{mesh}_{ml:.1f}_"
    radii = archive["radii_kpc"]
    r = np.linalg.norm(points,axis=-1)
    targets = radii[:,None,None,None]*DIRECTIONS[None]
    sini = np.sin(np.deg2rad(meta["inc_deg"]))
    pj = sini*points[:,0]/r
    proj = sini*np.broadcast_to(DIRECTIONS[:,:,0],SHAPE)
    other, = [x for x in CONFIGS if x!=cfg]
    kernel = beam(meta,other)
    weights,valid = beam_weights(points,flux,targets,kernel)
    support = archive[cfg+"_paired"][INDEX].all(axis=(1,2))
    noise_cov = noise(targets,kernel+beam(meta,cfg))
    speed = 80*sini*points[:,0]/np.sqrt(r*r+2.**2)
    null = put_los(weights,valid,speed)
    np.testing.assert_allclose(contrast(null+321.,1),contrast(null,1),rtol=0,atol=1.e-10,equal_nan=True)
    base = dict(map=cfg,mesh=mesh,ml=ml)
    mass = meta["photometry"]["star_mass_msun"]*ml/.5
    halos = dict(halo_family(np.r_[radii,r],mass))
    if len(halos)!=18:
        raise ValueError("Incomplete halo grid")

    samples = {}
    for label in ("g","q"):
        rays = archive[name+label+"_rays"]
        emit = archive[name+label+"_emit"]
        ac = archive[name+label+"_centre"]
        shifted = rays+vector_offset(targets,ac)
        np.testing.assert_allclose(contrast(shifted),contrast(rays),rtol=1e-10,atol=1e-23)
        samples[label] = ((rays,emit),(shifted,emit+vector_offset(points,ac)))

    def model_values(label,mode):
        baryons,emit = samples["g"][mode]
        if label=="qumond":
            return samples["q"][mode]
        if label=="empirical":
            return tuple(empirical_rar(np.where(a>0,a,np.nan)) for a in (baryons,emit))
        extra = halos[label]
        if extra is None:
            return None
        rays = baryons+extra[:len(radii),None,None]
        np.testing.assert_allclose(contrast(rays),contrast(baryons),rtol=1e-10,atol=1e-23)
        return rays,emit+extra[len(radii):]

    rows = []
    for mode,frame in enumerate(("raw","relative")):
        for label in ("qumond","empirical",*halos):
            model = model_values(label,mode)
            if model is None:
                rows.append((dict(**base,frame=frame,model=label,status="outside_calibration"),
                             np.full((3,2,9),np.nan)))
                continue
            rays,emitter = model
            intrinsic = contrast(rays)
            pencil = contrast(los_speed(rays,radii[:,None,None],proj),1)
            mixed = put_los(weights,valid,los_speed(emitter,r,pj))
            smooth = contrast(mixed,1)
            np.testing.assert_allclose(contrast(mixed+321.,1),smooth,rtol=0,atol=1.e-10,equal_nan=True)
            rows.append((dict(**base,frame=frame,model=label,status="evaluated"),
                         np.stack((intrinsic,pencil,smooth))))
    return rows,support,noise_cov,contrast(null,1)


def run(base,parents,out):
    out.mkdir()
    labels,signals,coverage,sigma,nulls = [],[],[],[],[]
    for index,(gal,origin) in enumerate(CASES):
        src = path_to(base,gal)
        meta = json.loads((src/"sources.json").read_text())[gal]
        directory = base/f"mhongoose_odd_{parents}_{index}"/"products"
        with np.load(directory/"samples.npz") as archive:
            if str(archive["galaxy"])!=gal or str(archive["origin"])!=origin:
                raise ValueError("Source and gravity solution disagree")
            for cfg in CONFIGS:
                with np.load(src/f"{gal}_{cfg}_{origin}.npz") as data:
                    points,flux = data["gas_xy"].T,data["gas_msun"]
                    np.testing.assert_array_equal(data["paired"],archive[cfg+"_paired"])
                for mesh in MESHES:
                    for ml in NORMS:
                        rows,support,cov,null = scenario(meta,archive,points,flux,cfg,mesh,ml)
                        sid = len(coverage)
                        for description,signal in rows:
                            labels.append(dict(galaxy=gal,origin=origin,case=sid,**description))
                            signals.append(signal)
                        coverage.append(support)
                        sigma.append(cov)
                        nulls.append(null)
            print(gal,origin,flush=True)
    if np.shape(signals)!=(1920,3,2,9) or len(coverage)!=48:
        raise ValueError("Incomplete force cases")
    write_csv(out/"cases.csv",labels)
    np.savez_compressed(out/"contrasts.npz",predictions=signals,coverage=coverage,
                        unit_covariance=sigma,null=nulls)


if __name__=="__main__":
    run(Path(sys.argv[1]),int(sys.argv[2]),Path(sys.argv[3]))
