"""Conditional cost and gas thresholds for the q_PP QUMOND experiment."""
import csv
import json
import math
from pathlib import Path

from scipy.integrate import quad
from lcdm_g434_holdback import ordinary_ceiling, release_scale_factor
from peak_runtime_projection import cap, density, measure, report

with open("steps.tsv", "x") as stream:
    writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
    writer.writerow("run step start end dt a leaves iter1 iter2 wall_s".split())
    for name in ("peak_qpp_segment_1790641", "peak_calibrated_segment_1789254"):
        report["runs"][name] = measure(name, 8, 161, writer)

pilot = report["runs"]["peak_qpp_segment_1790641"]
mass = json.loads(Path("mass.json").read_text())["q"]["mean_baryon_mass_msun"]["14"]
# The q_PP build links patch/cuRamses/cooling_module.f90 and units.f90.
nh0 = .0493017 * 1.88e-29 * .6736**2 * .76 / 1.66e-24
report.update(mean_mass_msun=mass, mean_h_cm3=nh0, star_msun=.1*mass)
assert 4610 < mass < 4630
assert math.ceil(quad(density, .01, .02, args=(0,))[0]) == 621
assert abs(quad(density, .01, 1, args=(0,))[0]*cap + pilot["tau0"]) < .005


def inverse_da(a, level, speed, holdback):
    active = ordinary_ceiling(a, level, ic_max=14, holdback=holdback)
    return density(a, speed*2**(active-14))


def estimate(level, speed, holdback):
    points = [.25]
    if holdback:
        points.extend(release_scale_factor(i, level, ic_max=14)
                      for i in range(15, level+1))
    total, err = quad(inverse_da, .01, 1., args=(level, speed, holdback),
                      points=sorted(p for p in points if .01 < p < 1.))
    assert err < .01
    steps = math.ceil(total)
    if level == 14:
        assert steps == math.ceil(quad(density,.01,1,args=(speed,),points=[.25])[0])
    return dict(cap_level=level, held=holdback, wave_kms=speed, steps=steps,
                days_at_pilot=steps*pilot["median_s"]/86400, seconds_for_30d=30*86400/steps)


scenarios = [estimate(14,0,True)]
for level in (14,18,19,20,21,22):
    for speed in (100,200):
        held = estimate(level,speed,True)
        scenarios.append(held)
        if level > 14:
            free = estimate(level,speed,False)
            assert held["steps"] < free["steps"]
            scenarios.append(free)
report["cost"] = scenarios
rows = []
for child in range(15,23):
    release = release_scale_factor(child,22,ic_max=14)
    for a in (1/11, .1, .25, .5, 1.):
        # QUMOND gas-only flag at the parent. A child needs at least
        # two particle masses locally to overcome the 50% depletion cap.
        mean = nh0 / a**3
        threshold = max(1., 200*mean)
        gas = 8*mean*8**(child-1-14)
        particle = .2*mean*8**(child-14)
        assert math.isclose(gas/particle,5.)
        rows.append(dict(level=child, z=1/a-1, release_a=release,
                         allowed=a>=release, physical_pc=a*100e6/.6736/2**child,
                         parent_H_cm3=gas, particle_H_cm3=particle, star_H_cm3=threshold))
assert not any(r["allowed"] for r in rows if r["level"]==22 and r["z"]>=1)
with open("eligibility.csv","x") as f:
    writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
report["ordinary_release_z22"] = 1/release-1
print(json.dumps(report, indent=2, allow_nan=False))
