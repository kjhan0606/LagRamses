"""Uniform periodic reference for the NGC 1744 stellar morphology experiment."""
import argparse
import json
from pathlib import Path

import numpy as np

from ddo52_fixed_field import (A0_CGS, M_PER_KPC, UNITS_TIME_S, density_reference, discrete_reference,
                               disc_plane_force_components, dm_v2, halo_parameters, sha256, write_csv)
from ddo52_vector_response import local_projection
from ngc1744_odd import odd_features
from ngc1744_rar import PHI, RADII, features
from ngc1744_source import BOX_KPC, PITCH, SIZE, UNIT_DENSITY, UNIT_LENGTH_CM



def sample(force, radii, geometry):
    radial, tangent = disc_plane_force_components(force,radii,geometry)
    mid = force.shape[1]//2
    centre = force[:2,mid-1:mid+1,mid-1:mid+1,mid-1:mid+1].mean(axis=(1,2,3))
    factor = geometry["unit_length_cm"]/(100*UNITS_TIME_S**2)
    return np.stack((radial,tangent))*factor, centre*factor


def midplane(force,geometry):
    n = force.shape[1]
    if n%2 or force.shape != (3,n,n,n):
        raise ValueError("Expected an even cubic force grid")
    return force[:2,:,:,n//2-1:n//2+1].mean(axis=3)*geometry["unit_length_cm"]/(100*UNITS_TIME_S**2)


def relative(pair, centre):
    """Subtract the field at the fixed gas origin in Cartesian components."""
    x, y = centre
    return pair + np.stack((x*np.cos(PHI)+y*np.sin(PHI),
                            x*np.sin(PHI)-y*np.cos(PHI)))[:,None,:]


def controls(newton, centre, halo):
    r, t = newton
    local = np.stack((local_projection(r,t),local_projection(t,r)))
    x, y = centre
    origin = np.array([local_projection(np.array([a]),np.array([b]))[0]
                       for a,b in ((x,y),(y,x))])
    spherical = newton.copy()
    spherical[0] += halo[:,None]
    return {"newton":(newton,centre), "local":(local,origin), "nfw":(spherical,centre)}


def summary(radii, fields):
    for name, pair in fields.items():
        if pair.shape != (2,len(radii),len(PHI)) or not np.isfinite(pair).all():
            raise ValueError("Invalid force samples")
        for radius, radial, tangent in zip(radii,*pair,strict=True):
            row = dict(field=name, radius_kpc=radius, inward_median=np.median(radial),
                       tangent_rms=np.sqrt(np.mean(tangent**2)), outward_count=int((radial<0).sum()))
            for component, values in (("inward",radial),("tangent",tangent)):
                for m in (1,2):
                    row[f"{component}_cos{m}"] = 2*np.mean(values*np.cos(m*PHI))
                    row[f"{component}_sin{m}"] = 2*np.mean(values*np.sin(m*PHI))
            yield row


def source_inputs(args):
    meta = json.loads((args.source/"sources.json").read_text())
    if (meta["box_kpc"],meta["size"],meta["pitch_kpc"],meta["unit_length_cm"],meta["unit_density"]) != (
            BOX_KPC,SIZE,PITCH,UNIT_LENGTH_CM,UNIT_DENSITY):
        raise ValueError("Unexpected source units")
    heights = [args.star_height,args.gas_height]
    if not np.isfinite(heights).all() or min(heights) <= 0:
        raise ValueError("Require two positive exponential heights in kpc")
    source = dict(box_kpc=BOX_KPC,pixels_per_axis=SIZE,step_kpc=PITCH,unit_density_g_cm3=UNIT_DENSITY,
                  unit_length_cm=UNIT_LENGTH_CM,exponential_heights_kpc=heights)
    return meta, source


def run(args, compiled_samples=None):
    meta, source = source_inputs(args)
    geometry = dict(unit_length_cm=UNIT_LENGTH_CM*args.box_scale)
    masses = [meta["stellar_mass_msun"],meta["gas_mass_msun"]]
    halo_params = halo_parameters(masses[0],0.,0.)
    halo = dm_v2(RADII,*halo_params)*1e6/(RADII*M_PER_KPC)
    fields, centres, planes = {}, {}, {}
    for morph in ("resolved","circular"):
        path = args.source/f"{morph}_disc_map_code.dat.gz"
        if sha256(path) != meta["packed"][morph]:
            raise ValueError("Source hash mismatch")
        density = density_reference(path,source,args.mesh,masses,box_scale=args.box_scale)
        newton, qumond = discrete_reference(density,1/args.mesh,A0_CGS*UNITS_TIME_S**2/geometry["unit_length_cm"])
        if compiled_samples is None:
            planes[morph+"_newton"] = midplane(newton,geometry)
            planes[morph+"_qumond"] = midplane(qumond,geometry)
            samples = sample(newton,RADII,geometry), sample(qumond,RADII,geometry)
        else:
            samples = compiled_samples(morph,source,density,(newton,qumond),planes)
        models = controls(*samples[0],halo)
        models["qumond"] = samples[1]
        del density, newton, qumond
        for model,(pair,centre) in models.items():
            key = f"{morph}_{model}"
            centres[key] = centre.tolist()
            fields[key] = pair
            fields[key+"_relative"] = relative(pair,centre)
    for suffix in ("","_relative"):
        for model in ("newton","nfw","local","qumond"):
            key = model+suffix
            fields["change_"+key] = fields["resolved_"+key]-fields["circular_"+key]
        for control in ("nfw","local"):
            fields["excess_over_"+control+suffix] = fields["change_qumond"+suffix]-fields["change_"+control+suffix]
    args.output.mkdir()
    np.savez_compressed(args.output/"planes.npz",**planes)
    write_csv(args.output/"harmonics.csv",list(summary(RADII,fields)))
    write_csv(args.output/"rar.csv",list(features(RADII,fields)))
    write_csv(args.output/"odd.csv",list(odd_features(RADII,fields)))
    np.savez_compressed(args.output/"fields.npz",radius_kpc=RADII,phi_rad=PHI,**fields)
    report = dict(mesh=args.mesh,box_kpc=BOX_KPC*args.box_scale,heights_kpc=source["exponential_heights_kpc"],
                  solver="lagRamses" if compiled_samples else "discrete_reference",
                  m200_msun=halo_params[0],r200_kpc=halo_params[1],c200=halo_params[2],
                  centre_xy_m_s2=centres,source_sha256=sha256(args.source/"sources.json"))
    (args.output/"report.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source",type=Path)
    p.add_argument("output",type=Path)
    p.add_argument("--star-height",type=float,required=True)
    p.add_argument("--gas-height",type=float,required=True)
    p.add_argument("--mesh",type=int,choices=(128,256,512),required=True)
    p.add_argument("--box-scale",type=int,choices=(1,2),required=True)
    run(p.parse_args())
