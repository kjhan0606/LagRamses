"""Upper bound on bilateral aperture coverage from the ESO MUSE footprint polygons."""
from itertools import product
from pathlib import Path
import sys

import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord

from rar_wallaby_dr2_screen import read
from rar_wallaby_mom0_geometry import PHI, RADII, RAYS, axes
from vertico_viva37 import write


def inward_normals(row):
    kind, frame, *coords = row["s_region"].split()
    if (kind, frame) != ("POLYGON", "J2000") or row["instrument_name"] != "MUSE":
        raise ValueError("Unexpected footprint or instrument")
    if not (float(row["em_min"]) < 6.56e-7 and float(row["em_max"]) > 6.64e-7):
        raise ValueError("Incomplete spectral range")
    ra, dec = np.array(coords, dtype=float).reshape(-1, 2).T
    vertices = SkyCoord(ra, dec, unit="deg", frame="fk5", equinox="J2000").icrs.cartesian.xyz.value.T
    normals = np.cross(vertices, np.roll(vertices, -1, axis=0))
    lengths = np.linalg.norm(normals, axis=1)
    if np.any(lengths < 1e-12):
        raise ValueError("Degenerate footprint edge")
    normals /= lengths[:, None]
    normals *= np.sign(normals @ vertices.mean(axis=0))[:, None]
    if np.any(normals @ vertices.T < -1e-12):
        raise ValueError("Nonconvex footprint requires a different containment test")
    return normals


def measure(stellar):
    results = Path("provenance/results")
    sample = [r for r in read(results/"viva37_1803469/summary.csv") if r["coverage_pass"] == "1"
              and r["unique_counterpart"] == "1" and float(r["prior_min_arcsec"]) > 120]
    inputs = results/"virgo_muse_inputs"
    if {r["galaxy"] + "_muse.csv" for r in sample} != {p.name for p in inputs.glob("*_muse.csv")}:
        raise ValueError("ESO fields do not match frozen selection")
    lines = (results/"vertico_viva37_inputs/geometry.tsv").read_text().splitlines()
    geometry = {s.split()[0]: s.split("\t")[1:] for s in lines if s.startswith(("NGC", "IC"))}
    stars = {r["object"]: r for r in read(stellar)}
    summaries, trials = [], []
    for row in sample:
        name = row["galaxy"]
        ra, dec, incl, pa = geometry[name]
        optical = stars[row["s4g_nearest"]]
        centres = {"catalogue": SkyCoord(ra, dec, unit=(u.hourangle, u.deg)),
                   "S4G": SkyCoord(float(optical["ra"]), float(optical["dec"]), unit="deg")}
        polygons = [inward_normals(r) for r in read(inputs/f"{name}_muse.csv")]
        common = np.ones((len(RADII), len(PHI)), dtype=bool)
        for (label, centre), dq, dpa in product(centres.items(), (-.05, 0., .05), (-5., 0., 5.)):
            q = min(1., np.cos(np.deg2rad(float(incl))) + dq)
            vectors = RAYS @ (axes((float(pa) + dpa) % 180).T @ np.diag([1., q])).T
            points = RADII[:, None, None] * np.concatenate([vectors, -vectors])[None, :, :]
            sky = SkyCoord(points[:,:,0]*u.arcsec, points[:,:,1]*u.arcsec, frame=centre.skyoffset_frame()).icrs
            xyz = np.moveaxis(sky.cartesian.xyz.value, 0, -1)
            covered = np.logical_or.reduce([(xyz @ normals.T >= -1e-12).all(axis=-1) for normals in polygons])
            pairs = covered[:, :len(PHI)] & covered[:, len(PHI):]
            common &= pairs
            trials.append(dict(galaxy=name, centre=label, dq=dq, dpa=dpa,
                               **{f"mask_{r:.0f}":"".join("1" if x else "0" for x in mask)
                                  for r, mask in zip(RADII, pairs, strict=True)}))
        common &= common[:, ::-1].copy()
        shared = common.all(axis=0)
        summaries.append(dict(galaxy=name, products=len(polygons),
                              **{f"pairs_{r:.0f}": mask.sum() for r, mask in zip(RADII, common, strict=True)},
                              common_pairs=shared.sum(), major_axis=int(shared[len(PHI)//2]),
                              geometric_pass=int(shared.sum() >= 7 and shared[len(PHI)//2])))
    write("summary.csv", summaries)
    write("trials.csv", trials)


if __name__ == "__main__":
    measure(Path(sys.argv[1]))
