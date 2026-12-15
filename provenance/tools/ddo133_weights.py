"""Geometric transfer from synthetic emitter velocities to the DDO 133 first harmonic."""
from pathlib import Path
import sys
import json

from astropy.coordinates import SkyCoord
import numpy as np
from scipy.sparse import csr_matrix

from ddo133_maps import (radio, CENTER, axes, positions, PARENT, LIGHT, INCLINATION_DEG,
                         GASES, MAP_NAMES, write_csv)
from ddo133_mass import CASES, RADII, KPC, DENSE
from ddo52_hi_common_beam import beam_covariance
from ngc1744_beam_null import beam_weights

ANGLES = 256
OUTER = np.arange(9,15)
SINE = np.sin(np.deg2rad(INCLINATION_DEG))
BEAMS = ("robust","natural","extra","flat_robust","flat_natural")


def covariances(rot):
    metadata = json.loads((PARENT/"ddo133_maps.json").read_text())["maps"]
    sky = {name:beam_covariance(next(row for row in metadata if row["file"]==file))
           for name,file in zip(GASES,MAP_NAMES[:2],strict=True)}
    sky["extra"] = sky["natural"]-sky["robust"]
    return {k:rot @ v @ rot.T for k,v in sky.items()}


def rays(n=ANGLES):
    phi = 2*np.pi*np.arange(n)/n
    return RADII[OUTER,None,None]*np.column_stack((np.cos(phi),np.sin(phi)))[None,:,:]

def harmonic(count, stride=1):
    """A linear operator on centroid maps sampled uniformly in the disc plane."""
    n = count//stride
    if n*stride!=count or n<4:
        raise ValueError("Incompatible angular sampling")
    k = len(OUTER)
    cosine = np.cos(2*np.pi*np.arange(n)/n)
    a = csr_matrix((np.tile(cosine*(2/(n*SINE)),k),
                    (np.repeat(np.arange(k),n),np.arange(k*n)*stride)),shape=(k,k*count))
    np.testing.assert_allclose(a@np.ones(k*count),0.,atol=1.e-14)
    return a


def operators(xy, flux, cov, cutoff=5.):
    """First convolve surface brightness and the first moment, then fit the cosine."""
    weights,ok = beam_weights(xy.T,flux,rays(),cov,cutoff=cutoff)
    if not ok.all():
        raise ValueError(f"Missing H I tracer at {np.sum(~ok)} targets")
    np.testing.assert_allclose(weights@np.ones_like(flux),1.,atol=1.e-13)
    # Retain every contributing pixel, including pixels cancelling in the first harmonic.
    used = np.unique(weights.indices)
    point = xy[:,used]
    radius = np.hypot(*point)
    if radius.min() < DENSE[0] or radius.max()>DENSE[-1]:
        raise ValueError("Emitting point leaves the sampled interval")
    fitted = np.stack([(harmonic(ANGLES,s)@weights).toarray()[:,used] for s in (1,2,4)])
    np.testing.assert_allclose(fitted.sum(axis=-1),0.,atol=1.e-13)
    transfer = fitted*(SINE*point[0]/radius)
    # Verify the compressed representation against an explicit systemic offset and LOS map.
    test = 50.*radius/(25.+radius)
    velocities = np.zeros(len(flux))
    velocities[used] = test*SINE*point[0]/radius
    explicit = harmonic(ANGLES)@(weights@(velocities+114.))
    np.testing.assert_allclose(transfer[0]@test,explicit,atol=1.e-10,rtol=1.e-12)
    return point,transfer


def run(data, out):
    out.mkdir()
    sky,signed,_,_ = radio(data,"robust")
    usable = signed > 0
    rot_origin = SkyCoord(*json.loads((LIGHT/"geometry.json").read_text())["p3_icrs_deg"],unit="deg")
    # The original 1.5 arcsec sampling is retained for both test maps.
    line = np.arange(-225.,225.1,1.5)
    flat = np.stack(np.meshgrid(line,line)).reshape(2,-1)
    rows = []
    for n,(origin,pa) in enumerate(CASES):
        pos = rot_origin if origin=="p3" else CENTER
        rot = axes(INCLINATION_DEG,pa)
        covs = covariances(rot)
        hi = positions(sky[usable],pos,rot)
        for beam in BEAMS:
            smooth = beam.startswith("flat_")
            points = rot@flat if smooth else hi
            flux = np.ones(points.shape[1]) if smooth else signed[usable]
            cov = covs[beam.removeprefix("flat_")]
            xy,t = operators(points,flux,cov)
            norm = t@np.ones(t.shape[2])
            if (norm<=0).any():
                raise ValueError("Nonpositive response to flat rotation")
            np.savez_compressed(out/f"{n}_{beam}.npz",point=xy,transfer=t)
            radii = np.hypot(*xy)
            rows.append(dict(task=n,origin=origin,pa=pa,beam=beam,positive_samples=len(flux),
                             contributing=len(radii),min_r=radii.min(),max_r=radii.max(),
                             min_flat=norm[0].min(),max_flat=norm[0].max(),
                             angular_change=np.max(abs(norm[0]-norm[1])),
                             cov_xx=cov[0,0],cov_xy=cov[0,1],cov_yy=cov[1,1]))
            print(n,beam,len(radii),flush=True)
    write_csv(out/"weights.csv",rows)


if __name__=="__main__":
    run(Path(sys.argv[1]),Path(sys.argv[2]))
