#!/bin/bash
#SBATCH --job-name=rar-g451-tracer-decomposition
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=3G
#SBATCH --time=00:15:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_tracer_compare_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_tracer_compare_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $rev =~ ^[a-f0-9]{40}$ ]]
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
out=$base/analysis/g451_tracer_compare_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
hosts=(m11h m11q m11b m11i m11e m11d)
ids=(1797997_0 1798000_1 1798000_2 1797997_3 1798000_4 1798000_5)
for j in "${!hosts[@]}"; do
    p=$base/analysis/rar_fire_corebalance_${ids[$j]}
    h=${hosts[$j]}
    (cd "$p"
     grep -Fxq FIRE_CORE_BALANCE_VERIFIED COMPLETE
     sha256sum --strict --status -c artifacts.sha256
     awk '$2 == "cells.npz" || $2 == "energy.npy" {print; n++} END {if(n!=2) exit 1}' inputs.sha256 |
       sha256sum --strict --status -c -)
    sha256sum "$p"/{COMPLETE,artifacts.sha256,inputs.sha256} >>parents.sha256
    printf '%s %s\n' "$h" "$p" >>selection.txt
done
for f in g451_sky_rotation zoom_stellar_groups ramses_snapshot_units lcdm_g205_spatial_refinement_z49 \
         rar_zoom_gas_rotation rar_zoom_matched_rar rar_zoom_force_convergence ngc2403_radial_contrast; do
    git -C "$repo" show "$rev:provenance/tools/$f.py" >"$f.py"
done
cat >compare.py <<'PY'
"""Compare cool gas and neutral hydrogen at fixed observing geometry."""
import csv
import json
from pathlib import Path

import numpy as np

from g451_sky_rotation import (AZIMUTHS, INCLINATIONS, KELVIN_PER_KM2_S2, TEMPERATURE_MAX_K,
                               add_projected, projection, summarize_ring)
from zoom_stellar_groups import stellar_kinematics

RADII = np.array([.25, .5, 1., 2., 4., 8.])
MIDDLE = np.sqrt(RADII[:-1]*RADII[1:])
EDGES = np.r_[RADII[0]**2/MIDDLE[0], MIDDLE, RADII[-1]**2/MIDDLE[-1]]
TRACERS = ("neutral", "cool")
APERTURE = 2*RADII[-1]


def streaming(position, velocity, weights, normal):
    tangential = np.cross(normal, position)
    radius = np.linalg.norm(tangential, axis=1)
    er = np.cross(tangential, normal)
    out = []
    ring_idx = np.searchsorted(EDGES, radius, side="right")-1
    for j in range(len(RADII)):
        select = (ring_idx == j) & (weights > 0)
        if select.sum() < 8:
            out.append(0.)
            continue
        w = weights[select]
        u = velocity[select]
        vt = np.einsum("ij,ij->i", u, tangential[select]) / radius[select]
        vr = np.einsum("ij,ij->i", u, er[select]) / radius[select]
        mean = np.average(vt, weights=w)
        rms_vr = np.sqrt(np.average(vr**2, weights=w))
        dispersion = np.sqrt(np.average((vt-mean)**2, weights=w))
        out.append(float(mean) if abs(mean) > max(rms_vr, dispersion) else 0.)
    return out


def tracer_views(path):
    with np.load(path/"cells.npz",allow_pickle=False) as arrays:
        gas = arrays["gas"]
        stars = arrays["star"]
    energy = np.load(path/"energy.npy",allow_pickle=False)
    assert gas.ndim == stars.ndim == 2 and gas.shape[1] == 8 and stars.shape[1] == 7
    assert energy.shape == (len(gas),)
    assert np.isfinite(gas).all() and np.isfinite(stars).all() and np.isfinite(energy).all()
    assert np.all(energy > 0) and np.all(gas[:,3] > 0) and np.all(stars[:,3] > 0)
    assert np.all((0 <= gas[:,7]) & (gas[:,7] <= 1.00001))
    central = stars[np.linalg.norm(stars[:,:3],axis=1)<8.]
    assert len(central) >= 8
    centre = np.average(central[:,:3],axis=0,weights=central[:,3])
    assert np.linalg.norm(centre)+APERTURE <= 20.
    motion = stellar_kinematics(central[:,:3]-centre,central[:,4:7],central[:,3])
    normal = np.array(motion["spin_axis"])
    assert normal.shape == (3,) and np.isclose(np.linalg.norm(normal),1.)
    sphere = np.linalg.norm(gas[:,:3]-centre,axis=1) <= APERTURE
    pos = gas[sphere,:3]-centre
    vel = gas[sphere,4:7]-motion["bulk_velocity_kms"]
    mass = gas[sphere,3]
    temperature = energy[sphere]*(2./3.)*KELVIN_PER_KM2_S2
    weights = (mass*np.minimum(gas[sphere,7],1.), mass*(temperature <= TEMPERATURE_MAX_K))
    intrinsic = streaming(pos, vel, weights[0], normal)
    rows = []
    for inc in INCLINATIONS:
        for angle in AZIMUTHS:
            view = projection(normal,np.deg2rad(angle),np.deg2rad(inc))
            reports = {}
            for label, w in zip(TRACERS, weights, strict=True):
                keep = w>0
                matrix = np.zeros((len(RADII),3,3))
                rhs = np.zeros_like(matrix)
                quality = np.zeros((len(RADII),3))
                add_projected(matrix,rhs,quality,view,EDGES,pos[keep],vel[keep],w[keep],0.,0.)
                reports[label] = [summarize_ring(g,b,q)
                                  for g,b,q in zip(matrix,rhs,quality,strict=True)]
            for j, radius in enumerate(RADII):
                neutral, cool = (reports[label][j] for label in TRACERS)
                vn, vc = (fit.get("peculiar_kms") for fit in (neutral,cool))
                same_neutral = vn is not None and intrinsic[j]*vn>0
                used = neutral["status"]=="ok" and same_neutral
                matched = used and cool["status"]=="ok" and vn*vc>0
                rows.append(dict(inclination_deg=inc, azimuth_deg=angle, radius_kpc=radius,
                                 neutral_intrinsic_kms=intrinsic[j], neutral_kms=vn, cool_kms=vc,
                                 neutral_fit=neutral["status"], cool_fit=cool["status"],
                                 neutral_azimuthal_kms=neutral.get("azimuthal_only_kms"),
                                 cool_azimuthal_kms=cool.get("azimuthal_only_kms"),
                                 neutral_supported=int(used), paired=int(matched),
                                 velocity_bias_kms=None if not matched else abs(vc)-abs(vn),
                                 rar_bias_dex=None if not matched else 2*np.log10(abs(vc/vn))))
    info = dict(centre_offset_kpc=float(np.linalg.norm(centre)), stars_in_8_kpc=len(central),
                gas_particles=len(mass), stellar_rotation_fraction=motion["kappa_co"])
    return rows, info


def summary(rows):
    good = [row for row in rows if row["paired"]]
    counts = dict(sightline_annuli=len(rows), neutral_supported=sum(r["neutral_supported"] for r in rows),
                  paired=len(good), proxy_unavailable=sum(r["neutral_supported"] and r["cool_fit"]!="ok" for r in rows),
                  proxy_counterrotating=sum(r["neutral_supported"] and r["cool_fit"]=="ok"
                                            and r["neutral_kms"]*r["cool_kms"]<=0 for r in rows))
    if not good:
        return counts
    speed = np.array([r["velocity_bias_kms"] for r in good])
    dex = np.array([r["rar_bias_dex"] for r in good])
    return dict(**counts, median_signed_bias_dex=float(np.median(dex)),
                median_absolute_bias_dex=float(np.median(abs(dex))),
                q90_absolute_bias_dex=float(np.quantile(abs(dex),.9)),
                largest_absolute_bias_dex=float(max(abs(dex))),
                median_absolute_velocity_bias_kms=float(np.median(abs(speed))))


def main():
    hosts = [line.split() for line in Path("selection.txt").read_text().splitlines()]
    rows, by_host = [], {}
    for host, source in hosts:
        results, info = tracer_views(Path(source))
        by_host[host] = dict(**info, **summary(results))
        rows.extend(dict(host=host,**r) for r in results)
        print(host, by_host[host], flush=True)
    assert len(rows) == len(hosts)*len(INCLINATIONS)*len(AZIMUTHS)*len(RADII)
    assert sum(r["paired"] for r in rows) > 0
    result = dict(scope="Fixed stellar geometry and peculiar velocities of six redshift-zero FIRE-2 galaxies.",
                  weighting="Mass times neutral hydrogen fraction, or gas mass at T/mu <= 20000 K.",
                  all=summary(rows), per_host=by_host,
                  per_radius={str(r):summary([row for row in rows if row["radius_kpc"]==r])
                              for r in RADII})
    with Path("fits.csv").open("x", newline="") as stream:
        table = csv.DictWriter(stream,fieldnames=rows[0].keys())
        table.writeheader()
        table.writerows(rows)
    Path("result.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
PY
echo 'Existing FIRE-2 particle apertures and thermal arrays. Save sightline fit tables and summaries.' >policy.txt
sha256sum job.sbatch revision.txt selection.txt parents.sha256 policy.txt *.py >inputs.sha256
module purge
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE PYTHONHOME
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -sB compare.py
link=$base/analysis/g451_tracer_compare_1912522
(cd "$link"; sha256sum --strict --status -c artifacts.sha256)
cmp result.json "$link/result.json"
sha256sum "$link/artifacts.sha256" >replayed.sha256
sha256sum --strict --status -c parents.sha256 inputs.sha256
sha256sum job.sbatch revision.txt selection.txt parents.sha256 policy.txt inputs.sha256 replayed.sha256 fits.csv result.json >artifacts.sha256
echo G451_TRACER_COMPARISON_VERIFIED >COMPLETE
