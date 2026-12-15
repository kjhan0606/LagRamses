"""Replay the fixed NGC 2403 joint shape analysis at two force resolutions."""
import csv
import json
from pathlib import Path

import numpy as np

from ngc2403_cpu512_radial_holdout import M_PER_KPC
from ngc2403_joint_shape import measure

KEYS = ("width_kpc", "origin_kpc", "stellar_ml", "stellar_offset_dex",
        "concentration_offset_dex", "correlation_length_kpc")
METRICS = ("model_distance","chi2_qumond","chi2_nfw","chi2_nfw_minus_qumond")


def key(row):
    return tuple(float(row[k] or 0) for k in KEYS)


def index(rows):
    out = {}
    for row in rows:
        if row["scope"]=="single bin" or float(row["stellar_ml"]) not in (.5,.7):
            continue
        k = key(row)
        if k in out or not np.isfinite([float(row[m]) for m in METRICS]).all():
            raise ValueError("Duplicate or nonfinite shape result")
        out[k] = row
    if len(out)!=270:
        raise ValueError("Incomplete joint comparison")
    return out


def replace_fields(tab, data, ml, mesh):
    sel = tab["stellar_ml"]==ml
    r = tab["radius_kpc"][sel]
    if data["box_kpc"]!=256 or data["ml"]!=ml or len(r)!=64 or not np.all(np.diff(r)>0):
        raise ValueError("Unexpected field or radius selection")
    g, = [grid for grid in data["grids"] if grid["mesh"]==mesh]
    np.testing.assert_array_equal(g["spherical_radii_kpc"],r)
    if g["cell_kpc"]!=256/mesh:
        raise ValueError("Wrong spacing")
    for name, source in (("vbar","newtonian_midplane_m_s2"),("vqumond","qumond_midplane_m_s2")):
        tab[name][sel] = np.sqrt(np.asarray(g[source])*r*M_PER_KPC)/1000
    tab["vnfw"][sel] = g["nominal_nfw_kms"]


def run():
    with open("joint_shape.csv") as stream:
        reference = index(csv.DictReader(stream))
    rings, haloes = [np.genfromtxt(name+".csv",delimiter=",",names=True) for name in ("rings","halo")]
    scores = {}
    for mesh in (2048,4096):
        tab = rings.copy()
        for ml in (.5,.7):
            replace_fields(tab,json.loads(Path(f"mesh_{ml}.json").read_text()),ml,mesh)
        scores[mesh] = index(measure(tab,haloes))
        if scores[mesh].keys()!=reference.keys():
            raise ValueError("Scenario mismatch")
    rows = []
    for k, old in sorted(reference.items()):
        coarse, fine = (scores[m][k] for m in (2048,4096))
        if not int(old["rank"])==coarse["rank"]==fine["rank"]:
            raise ValueError("Changed statistical rank")
        row = dict(zip(KEYS,k),rank=coarse["rank"])
        for metric in METRICS:
            np.testing.assert_allclose(coarse[metric],float(old[metric]),atol=1e-6,rtol=1e-8)
            for label, result in (("125pc",coarse),("62p5pc",fine)):
                row[metric+"_"+label] = result[metric]
        rows.append(row)
    with open("resolution.csv","x") as stream:
        writer = csv.DictWriter(stream,fieldnames=rows[0],lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    for ml in (.5,.7):
        for local in (False, True):
            group = [row for row in rows if row["stellar_ml"]==ml and bool(row["width_kpc"])==local]
            nominal = [row for row in group if row["stellar_offset_dex"]==row["concentration_offset_dex"]==0]
            print(ml,"local" if local else "global","max D nominal, all at 62.5 pc",
                  *(max(r["model_distance_62p5pc"] for r in subset) for subset in (nominal,group)),
                  "max abs change",max(abs(r["model_distance_62p5pc"]-r["model_distance_125pc"]) for r in group))


if __name__=="__main__":
    run()
