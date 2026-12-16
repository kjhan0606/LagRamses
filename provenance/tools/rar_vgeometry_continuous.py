"""Search continuously for a displaced halo that closes the fixed NGC 2403 force gap."""
import csv
import json
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import differential_evolution, minimize

from rar_vgeometry import annulus_pair, validate
from rar_vtilt import aperture


def evaluate(windows, parameters, floor):
    scale, flatness, triaxiality, tilt, twist, displacement, azimuth, height = parameters
    short = floor + flatness*(1.-floor)
    second = short + triaxiality*(1.-short)
    # Translating both sets of points handles an arbitrary in-plane offset.
    dx, dy = displacement*np.cos(azimuth), displacement*np.sin(azimuth)
    shifted = [(x-dx,y-dy,z,weights) for x,y,z,weights in windows]
    return annulus_pair(shifted, np.exp(scale), second, short, tilt, twist, (0.,height))


def objective(windows, floor, trials):
    def value(parameters):
        p, q = evaluate(windows, parameters, floor)
        trials["calls"] += 1
        if min(p,q) <= 0. or not np.isfinite([p,q]).all():
            trials["nonpositive_or_nonfinite"] += 1
            return 1.e6
        return -p/q
    return value


def coordinates(row, floor):
    short = float(row["short_ratio"])
    return np.array([np.log(float(row["radius_kpc"])), (short-floor)/(1-floor),
                     (float(row["intermediate_ratio"])-short)/(1-short) if short < 1 else 0.,
                     np.deg2rad(float(row["tilt_deg"])), np.deg2rad(float(row["twist_deg"])),
                     float(row["planar_offset_kpc"]), 0., float(row["height_offset_kpc"])])


def main(source, previous):
    validate()
    registered = json.loads(source.read_text())
    centers, width = registered["annulus_centres_kpc"], registered["full_width_kpc"]
    floor = registered["uniform_q_floor"]
    with previous.open() as stream:
        rows = list(csv.DictReader(stream))
    old = max(rows, key=lambda row:float(row["ratio"]))
    quadratures = ((5,24),(8,36),(12,48),(24,96),(32,128))
    meshes = [[aperture(c,width,order,az) for c in centers] for order,az in quadratures]

    old_parameters = coordinates(old,floor)
    p,q = evaluate(meshes[3],old_parameters,floor)
    np.testing.assert_allclose(p/q,float(old["ratio"]),rtol=2.e-12,atol=0)
    trial = old_parameters.copy()
    trial[1:3] = 1.
    trial[5] = .75
    first = evaluate(meshes[3],trial,floor)
    trial[3:5] = (.83,.45)
    # A spherical halo is independent of the orientation assigned to its axes.
    np.testing.assert_allclose(first,evaluate(meshes[3],trial,floor),rtol=3.e-12,atol=0)

    bounds = [(np.log(.1),np.log(30.)),(0.,1.),(0.,1.),(0.,np.pi/2),(0.,np.pi),
              (0.,1.),(-np.pi,np.pi),(-1.,1.)]
    trials = {"calls":0,"nonpositive_or_nonfinite":0}
    candidates = [("published_grid",old_parameters)]
    for seed in (1764679, 1765264, 1765311):
        search = differential_evolution(objective(meshes[0],floor,trials),bounds,seed=seed,
                                        x0=old_parameters,maxiter=85,popsize=8,tol=1.e-7,polish=False)
        candidates.append((f"global_{seed}",search.x))
        for i,index in enumerate(np.argsort(search.population_energies)[:2]):
            candidates.append((f"global_{seed}_population_{i}",search.population[index]))
    for label,initial in candidates.copy():
        search = minimize(objective(meshes[1],floor,trials),initial,method="Powell",bounds=bounds,
                          options={"xtol":1.e-5,"ftol":1.e-7,"maxfev":1200})
        candidates.append((label+"_local",search.x))
    results = []
    for label, parameters in candidates:
        forces = [evaluate(windows,parameters,floor) for windows in meshes]
        if any(min(p,q) <= 0. for p,q in forces):
            raise ValueError(f"Nonpositive finalized candidate {label}")
        ratios = [float(p/q) for p,q in forces]
        short = floor + parameters[1]*(1.-floor)
        results.append(dict(label=label, radius_kpc=float(np.exp(parameters[0])),
                            intermediate_ratio=float(short+parameters[2]*(1.-short)), short_ratio=float(short),
                            tilt_deg=float(np.rad2deg(parameters[3])), twist_deg=float(np.rad2deg(parameters[4])),
                            planar_offset_kpc=float(parameters[5]), offset_angle_deg=float(np.rad2deg(parameters[6])),
                            height_offset_kpc=float(parameters[7]), annulus_forces=[list(f) for f in forces],
                            quadrature_ratios=ratios))
    report = dict(centers_kpc=centers, window_width_kpc=width, minimum_short_ratio=floor,
                  qumond_reference_minimum=float(old["required_ratio"]), trials=trials,
                  quadratures=quadratures, candidates=sorted(results,key=lambda r:r["quadrature_ratios"][-1],reverse=True))
    with Path("search.json").open("x") as stream:
        json.dump(report,stream,indent=2,allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    main(*(Path(arg) for arg in sys.argv[1:]))
