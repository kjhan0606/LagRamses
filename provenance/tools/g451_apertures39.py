"""Separate CDM redistribution, peak displacement and aperture scaling in G451."""
from concurrent.futures import ProcessPoolExecutor
import json
import math
from pathlib import Path

import h5py
import numpy as np

from g451_radial_purity import _census
from ramses_snapshot_units import physical_units


def spheres(particles, xyz, radii, box, classes, inventory):
    centre = np.asarray(xyz, dtype=float)
    if (centre.shape != (3,) or not np.all((centre >= 0) & (centre < 1))
            or not np.all(np.diff(radii) > 0) or not 0 < radii[0] < radii[-1] < box/2):
        raise ValueError("Invalid sampling geometry")
    counts, masses, _ = _census(particles, centre, (radii/box)**2, classes)
    if counts[0,-1] != inventory["fine_cdm"] or sum(counts[:2,-1]) != inventory["cdm"]:
        raise ValueError("Different CDM hierarchy")
    rows = []
    for i, r in enumerate(radii):
        total = masses[:,i].sum()
        rows.append(dict(radius_kpc=float(r), fine_cdm_count=int(counts[0,i]),
                         coarse_cdm_count=int(counts[1,i]),
                         coarse_cdm_fraction=float(masses[1,i]/total) if total else None))
    return rows


def split(old, frozen, moved, proper):
    """Differences are in fractions of enclosed CDM mass, not percentages."""
    terms = []
    for rows in zip(old, frozen, moved, proper, strict=True):
        a,b,c,d = rows
        if a["radius_kpc"] != d["radius_kpc"] or b["radius_kpc"] != c["radius_kpc"]:
            raise ValueError("Different comparison radii")
        values = [r["coarse_cdm_fraction"] for r in rows]
        deltas = None
        if None not in values:
            if not all(0 <= v <= 1 for v in values):
                raise ValueError("Invalid coarse mass fraction")
            u,v,w,x = values
            deltas = dict(fixed_comoving_sphere=v-u, recentring=w-v, radius_change=x-w, total=x-u)
        terms.append(dict(radius_kpc=a["radius_kpc"], changes=deltas))
    return terms


def measure(model):
    read = lambda name: json.loads(Path(name).read_text())
    earlier, reference, pair = map(read, ("apertures.json","resolution.json","report.json"))
    old = reference["models"]["l"]
    current = pair["models"]["l"]
    if (earlier["peak_centres_box"] != reference["peak_centres_box"] or earlier["step"] != old["step"]
            or pair["stage"] != "z39" or pair["scope"] != "pair" or pair["preceding_stage"] != "step621"
            or not all(math.isclose(pair["models"][k]["aexp"], .025, rel_tol=1e-11) for k in "lq")):
        raise ValueError("Unexpected G451 epoch")
    before = earlier["profiles"][model]
    xyz = earlier["peak_centres_box"][model]
    new = pair["models"][model]["peaks"]["full"]["xyz_box"]
    radii = np.asarray([r["radius_kpc"] for r in before])
    path = Path(Path("snapshots.txt").read_text().split()[1])
    with h5py.File(path, "r") as f:
        h = f["header"].attrs
        a, width, h0, om, ob = (h[k].item() for k in ("aexp","boxlen_ini","h0","omega_m","omega_b"))
        box = physical_units(path, a, width, h0, om).box_kpc
        ratio = box/old["box_kpc"]
        if (h["nstep_coarse"].item() != current["step"] or h["levelmin"].item()!=8
                or not 0 < ob < om or h["boxlen"].item()!=1 or np.asarray(h.get("qumond_force_enabled",0)).item()
                or not math.isclose(a,current["aexp"],rel_tol=1.e-11)
                or not math.isclose(box,current["box_kpc"],rel_tol=1.e-11)
                or not math.isclose(ratio,a/old["aexp"],rel_tol=1.e-9)):
            raise ValueError("Wrong matter content, step or physical units")
        classes = (1.-ob/om) * np.exp2(-3.*np.arange(12,7,-1))
        comoving = radii*ratio
        joint = np.unique(np.r_[radii,comoving])
        frozen = spheres(f["particles"],xyz,comoving,box,classes,old["inventory"])
        combined = spheres(f["particles"],new,joint,box,classes,old["inventory"])
    moved = [combined[i] for i in np.searchsorted(joint,comoving)]
    proper = [combined[i] for i in np.searchsorted(joint,radii)]
    offset = (np.asarray(new)-xyz+.5)%1.-.5
    return dict(peak_model=model, cdm_model="l", step=current["step"], box_kpc=box,
                previous_centre=xyz, current_centre=new, displacement_kpc=float(np.linalg.norm(offset)*box),
                prior=before, fixed_comoving=frozen, moved_comoving=moved, current_proper=proper,
                decomposition=split(before,frozen,moved,proper))


if __name__ == "__main__":
    with ProcessPoolExecutor(max_workers=2) as pool:
        print(json.dumps(dict(zip("lq",pool.map(measure,"lq"),strict=True)),indent=2,allow_nan=False))
