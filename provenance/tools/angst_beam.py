"""Forward-model the beam on circular-flow proxies without observed velocities."""

import argparse
from hashlib import sha256
from pathlib import Path

from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
import numpy as np
from scipy.ndimage import map_coordinates
from scipy.signal import fftconvolve

from ngc2403_external_halo import dm_v2, halo_parameters, M_PER_KPC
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
    # The input FITS image can be float32. Both FFTs must use the same
    # precision before dividing by small beam-weighted brightness.
    brightness = np.asarray(brightness,dtype=np.float64)
    denominator = fftconvolve(brightness,kernel,mode="same")
    numerator = fftconvolve(brightness*velocity,kernel,mode="same")
    return np.divide(numerator, denominator, out=np.full_like(numerator,np.nan),
                     where=denominator>1e-6*denominator.max())


def odd_bend(a):
    half_difference = .5*(a[:, :180]-a[:, 180:])
    return half_difference[1]-.5*(half_difference[0]+half_difference[2])


def wedge_mean(value, mask):
    selected = value[mask[:180]|mask[180:]]
    signs = mask[:180].astype(int)-mask[180:].astype(int)
    return np.mean(selected*signs[signs!=0]) if np.isfinite(selected).all() else None


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("metadata", "maps", "calibration", "pairs", "beams", "registry", "planes"):
        parser.add_argument(arg, type=Path)
    args = parser.parse_args()
    pairs = read_csv(args.pairs)
    calibration = read_csv(args.calibration)
    products = {row["file"]: row["sha256"] for row in read_csv(args.registry)}
    screen = {row["name"].replace(" ", ""): row for row in read_csv(args.metadata/"screen.csv")}
    geometry = {row["object"]: row for row in read_csv(args.metadata/"s4g_geometry.csv")}
    beams = read_csv(args.beams)
    table = read_csv(args.planes/"fields.csv")
    result = []

    def forward(name, ml, center, pa, qaxis, dx, unit, midplanes, halo,
                qforce, nforce, image, header, radii, phi):
        rays = np.stack((np.cos(phi),np.sin(phi)))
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
                    # A prior 50 percent footprint cut does not guarantee
                    # complete beam-weighted support at all three radii.
                    pairs_at_angles = mask[:180]|mask[180:]
                    signs = mask[:180].astype(int)-mask[180:].astype(int)
                    good = pairs_at_angles & np.isfinite(sampled) & np.isfinite(predicted)
                    def matched_mean(signal):
                        return float(np.mean(signal[good]*signs[good])) if good.any() else None
                    result.append(dict(name=name,ml=ml,dx_arcsec=dx,beam=cal["weighting"],
                                       brightness=label,sectors=n,phase=row["phase"],pa=pa_mid,
                                       raw=wedge_mean(raw,mask),sampled=wedge_mean(sampled,mask),
                                       rays_expected=int(pairs_at_angles.sum()),rays_valid=int(good.sum()),
                                       raw_matched=matched_mean(raw),sampled_matched=matched_mean(sampled),
                                       convolved=matched_mean(predicted)))

    with np.load(args.planes/"planes.npz") as planes, np.load(args.planes/"rays.npz") as raw:
        radii, phi, dx = raw["radii"], raw["phi"], float(planes["dx"].item())
        for name in ("DDO99","DDO190"):
            galaxy = screen[name]
            geo = geometry[galaxy["s4g_name"]]
            center = SkyCoord(float(geo["ra"]),float(geo["dec"]),unit="deg")
            b, = [row for row in beams if row["name"] == galaxy["name"] and
                  (row["weighting"],row["isophote"],row["thickness"]) == ("natural","1_25p5","0.2")]
            filename = f"VLA-ANGST_HI_{name}-nat-Mom0.fits.gz"
            source = args.maps/filename
            if sha256(source.read_bytes()).hexdigest() != products[filename]:
                raise ValueError(f"Unexpected moment-zero input {source}")
            cube, header = fits.getdata(source,header=True)
            for ml in ("0.5","0.7"):
                key = f"1_25p5_0.2_{name}_{ml}_0"
                selected = [row for row in table if row["name"] == name and row["ml"] == ml
                            and row["iso"] == "1_25p5" and row["thickness"] == "0.2"
                            and row["sky"] == "0"]
                mstar, = {float(row["stars"]) for row in selected}
                unit = float(galaxy["distance_mpc"])*1000*np.deg2rad(1/3600)
                forward(name,ml,center,np.deg2rad(float(b["pa_deg"])),float(b["axis"]),
                        dx,unit,planes[key],halo_parameters(mstar,0.,0.),raw[key][1],raw[key][2],
                        cube[0,0],header,radii,phi)
    if not result or not any(row["convolved"] is not None for row in result):
        raise ValueError("No frozen supported aperture was measured")
    write_csv(Path("beam.csv"),result)


if __name__ == "__main__":
    main()
