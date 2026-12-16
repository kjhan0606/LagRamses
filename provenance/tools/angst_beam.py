"""Forward-model the beam on circular-flow proxies without observed velocities."""

import argparse
from pathlib import Path

from astropy.coordinates import SkyCoord
from astropy.wcs import WCS
import numpy as np
from scipy.ndimage import map_coordinates
from scipy.signal import fftconvolve

from angst_field import measure, radii, phi, rays
from ngc2403_external_halo import dm_v2, M_PER_KPC
from vla_angst_metadata import read_csv, write_csv


STEP = 1.5
SKY = np.arange(-180., 180. + STEP, STEP)


def beam_kernel(cal):
    major, minor = [float(cal[k]) for k in ("bmaj_arcsec", "bmin_arcsec")]
    pa = np.deg2rad(float(cal["bpa_deg"]))
    width = np.sqrt(8*np.log(2.))
    half = np.ceil(5*major/(width*STEP))
    axis = np.arange(-half, half + 1)*STEP
    east, north = np.meshgrid(axis, axis)
    u = east*np.sin(pa) + north*np.cos(pa)
    v = east*np.cos(pa) - north*np.sin(pa)
    kernel = np.exp(-.5*((u/major)**2 + (v/minor)**2)*width**2)
    return kernel/kernel.sum()


def sky_velocity(midplanes, dx, unit, pa, qaxis, halo):
    east, north = np.meshgrid(SKY, SKY)
    x = east*np.sin(pa) + north*np.cos(pa)
    y = (east*np.cos(pa) - north*np.sin(pa))/qaxis
    r = np.hypot(x, y)
    cos_phi = np.divide(x, r, out=np.zeros_like(r), where=r > 0)
    locations = np.array([x,y])/dx+midplanes[0].shape[1]/2-.5

    def inward(field):
        fx, fy = [map_coordinates(f, locations, order=1) for f in field]
        return np.divide(-fx*x-fy*y, r, out=np.zeros_like(r), where=r > 0)

    v2_bar, v2_q = [inward(f)*r*unit*M_PER_KPC*1e-16 for f in midplanes]
    v2_n = v2_bar + dm_v2(np.where(r > 0,r,1.)*unit, *halo)
    # The central point has no direction. The projected contribution there is zero.
    valid = (v2_q > 0) & (v2_n > 0) & (r > 0)
    project = cos_phi*np.sqrt(1-qaxis*qaxis)
    speeds = [np.sqrt(np.where(valid, v, 0.))*project for v in (v2_q,v2_n)]
    return speeds, valid


def first_moment(velocity, brightness, kernel):
    denominator = fftconvolve(brightness,kernel,mode="same")
    numerator = fftconvolve(brightness*velocity,kernel,mode="same")
    return np.divide(numerator, denominator, out=np.full_like(numerator,np.nan),
                     where=denominator>1e-10*denominator.max())


def odd_bend(a):
    half_difference = .5*(a[:, :180]-a[:, 180:])
    return half_difference[1]-.5*(half_difference[0]+half_difference[2])


def wedge_mean(value, mask):
    selected = value[mask[:180]|mask[180:]]
    signs = mask[:180].astype(int)-mask[180:].astype(int)
    return np.mean(selected*signs[signs!=0]) if np.isfinite(selected).all() else None


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("metadata", "images", "maps", "calibration", "pairs"):
        parser.add_argument(arg, type=Path)
    parser.add_argument("--mode", choices=("base","fine"), default="fine")
    args = parser.parse_args()
    pairs = read_csv(args.pairs)
    calibration = read_csv(args.calibration)
    result = []

    def forward(name, ml, center, pa, qaxis, dx, unit, midplanes, halo, qforce, nforce, image, header):
        speeds, valid = sky_velocity(midplanes, dx, unit, pa, qaxis, halo)
        east, north = np.meshgrid(SKY, SKY)
        sky = SkyCoord(east, north, unit="arcsec", frame=center.skyoffset_frame()).icrs
        ix, iy = WCS(header, naxis=2).world_to_pixel(sky)
        brightness = map_coordinates(np.where(np.isfinite(image),np.maximum(image,0),0),
                                     [iy,ix],order=1)
        x, y = radii[:,None]*rays[0], radii[:,None]*rays[1]*qaxis
        re = x*np.sin(pa) + y*np.cos(pa)
        rn = x*np.cos(pa) - y*np.sin(pa)
        indices = (np.array([rn,re])-SKY[0])/STEP
        project = np.cos(phi)*np.sqrt(1-qaxis*qaxis)
        sky_angle = np.rad2deg(np.arctan2(re[0],rn[0]))
        raw = odd_bend(qforce-nforce)

        def recover(v):
            velocity = map_coordinates(v,indices,order=1)
            speed = np.divide(velocity,project,out=np.full_like(velocity,np.nan),
                              where=np.abs(project)>1e-6)
            return speed**2/(radii[:,None]*unit*M_PER_KPC*1e-16)

        sampled = odd_bend(recover(speeds[0])-recover(speeds[1]))
        keep = [p for p in pairs if p["name"].replace(" ","") == name and int(p["lit"])
                and min(float(p[k]) for k in ("stars","natural_common","robust_common")) >= .5]
        for cal in (rec for rec in calibration if rec["name"] == name):
            kernel = beam_kernel(cal)
            check = first_moment(np.ones_like(brightness)*3, brightness*valid, kernel)
            np.testing.assert_allclose(check[np.isfinite(check)],3.,rtol=5e-7,atol=0)
            for label, flux in (("uniform",valid.astype(float)),("moment0",brightness*valid)):
                convolved = [first_moment(v,flux,kernel) for v in speeds]
                predicted = odd_bend(recover(convolved[0])-recover(convolved[1]))
                for row in keep:
                    n, pa_mid = int(row["sectors"]), float(row["pa"])
                    delta = (sky_angle-pa_mid+180)%360-180
                    mask = np.floor(np.round(delta*n/360+.5,10))==0
                    assert mask.any() and not (mask[:180]&mask[180:]).any()
                    result.append(dict(name=name,ml=ml,mesh=args.mode,beam=cal["weighting"],
                                       brightness=label,sectors=n,phase=row["phase"],pa=pa_mid,
                                       raw=wedge_mean(raw,mask),sampled=wedge_mean(sampled,mask),
                                       convolved=wedge_mean(predicted,mask)))

    measure(args.metadata,args.images,args.maps,args.mode,export=False,receive_fields=forward)
    if not result or any(row["convolved"] is None for row in result):
        raise ValueError("A frozen supported aperture was not measured")
    write_csv(Path("beam.csv"),result)


if __name__ == "__main__":
    main()
