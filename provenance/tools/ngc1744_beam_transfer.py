"""Pressureless opposite-sector model transfer at the native H I positions."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.ndimage import map_coordinates

from ddo52_fixed_field import dm_v2, sha256, write_csv
from ddo52_vector_response import local_projection
from ngc1744_beam_null import ANGLE, KPC_PER_ARCSEC, M_PER_KPC, RADII, contrasts, covariance, smooth


def velocities(points,planes,morph,report):
    xy = points*KPC_PER_ARCSEC
    n = report["mesh"]
    indices = xy.T*n/report["box_kpc"]+(n-1)/2
    radius = np.linalg.norm(xy,axis=1)
    unit = np.divide(xy.T,radius,out=np.zeros_like(xy.T),where=radius>0)
    x,y = unit

    def sample(model):
        plane = planes[morph+"_"+model]
        if plane.shape != (2,n,n):
            raise ValueError("Wrong midplane dimensions")
        gx,gy = [map_coordinates(a,indices,order=1,cval=np.nan) for a in plane]
        return -(gx*x+gy*y), gy*x-gx*y

    newton,tangent = sample("newton")
    qumond,_ = sample("qumond")
    interior = np.isfinite(newton) & np.isfinite(tangent) & np.isfinite(qumond)
    local = np.full_like(radius,np.nan)
    local[interior] = local_projection(newton[interior],tangent[interior])
    halo = np.zeros_like(radius)
    r = radius[radius>0]
    halo[radius>0] = dm_v2(r,report["m200_msun"],report["r200_kpc"],report["c200"])*1e6/(r*M_PER_KPC)
    speeds = {}
    for model,force in (("qumond",qumond),("local",local),("nfw",newton+halo)):
        speed = np.full_like(radius,np.nan)
        ok = interior & (force>0)
        speed[ok] = np.sqrt(force[ok]*radius[ok]*M_PER_KPC)*x[ok]*np.sin(np.deg2rad(62))/1000
        speed[radius==0] = 0.
        speeds[model] = speed
    return speeds,~interior


def transfer(points,flux,planes,morph,report,cov):
    rays = (RADII[:,None,None]/KPC_PER_ARCSEC)*np.stack((np.cos(ANGLE),np.sin(ANGLE)),axis=1)
    targets = np.stack((rays,-rays))
    intrinsic,_ = velocities(targets.reshape(-1,2),planes,morph,report)
    speeds,outside = velocities(points,planes,morph,report)
    def fraction(mask):
        return smooth(points,flux,mask.astype(float),targets,cov)

    edge = fraction(outside)
    curves = {}
    missing = {}
    for model,vel in speeds.items():
        invalid = ~np.isfinite(vel)
        missing[model] = fraction(invalid)
        los = smooth(points,flux,np.where(invalid,0.,vel),targets,cov)
        los[missing[model]>0] = np.nan
        curves[model] = (list(contrasts(intrinsic[model].reshape(targets.shape[:-1]),0.)),
                         list(contrasts(los,0.)))
    for control in ("nfw","local"):
        for i,(q0,q1,c0,c1) in enumerate(zip(*curves["qumond"],*curves[control],strict=True)):
            rings = [i,i+2,i+4]
            row = dict(morphology=morph,control=control,middle_kpc=q0["middle_kpc"])
            for name,values in (("outside",edge),("qumond",missing["qumond"]),("control",missing[control])):
                part = values[:,rings]
                row[name+"_max_unusable_flux_fraction"] = float(part.max()) if np.isfinite(part).all() else None
            for key,label in (("false_accel_m_s2","accel_m_s2"),("los_sum_kms","los_kms")):
                before = q0[key]-c0[key] if q0["complete"] and c0["complete"] else None
                after = q1[key]-c1[key] if q1["complete"] and c1["complete"] else None
                row["intrinsic_gap_"+label] = before
                row["smoothed_gap_"+label] = after
                row["gap_shift_"+label] = None if before is None or after is None else after-before
            yield row


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("products","gas","source","output"):
        p.add_argument(name,type=Path)
    args = p.parse_args()
    report = json.loads((args.products/"report.json").read_text())
    meta = json.loads(args.source.read_text())
    if sha256(args.source)!=report["source_sha256"] or sha256(args.gas)!=meta["inputs"]["r00_t00.npz"]:
        raise ValueError("Require the same fine-map source and tracer")
    archive = Path(__file__).resolve().parents[1]/"results/ngc1744_hi_1737671/measured/summary.json"
    beams = {m["configuration"]:covariance(m) for m in json.loads(archive.read_text())["maps"]}
    cov = beams["r10_t00"]-beams["r00_t00"]
    with np.load(args.gas) as gas, np.load(args.products/"planes.npz") as planes:
        points = np.column_stack((gas["major_arcsec"],gas["minor_arcsec"]))
        rows = [row for morph in ("resolved","circular")
                for row in transfer(points,gas["hi_msun"],planes,morph,report,cov)]
    write_csv(args.output,rows)
