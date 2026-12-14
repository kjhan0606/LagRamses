"""Velocity-blind RAR curvature and matched mesh and boundary sensitivity."""
import argparse
import json
from pathlib import Path

import numpy as np

from ddo52_fixed_field import AZIMUTH_SELECTIONS, azimuthal_medians, sha256, write_csv
from ngc2403_cpu512_radial_holdout import empirical_rar
from ngc2403_radial_contrast import contrast_weights
from ngc1744_source import KPC_PER_ARCSEC

PHI = np.arange(64)*2*np.pi/64
RADII = np.arange(8,208,16)*KPC_PER_ARCSEC

MODELS = ("newton","qumond","nfw","local")
CONTROLS = ("nfw","local","empirical")
GRIDS = ((256,64.), (512,64.), (512,128.))


def subtract(a,b):
    return None if a is None or b is None else float(a-b)


def features(radii, fields):
    triplets, weights = contrast_weights(np.log10(radii),2)
    for suffix in ("","_relative"):
        for morph in ("resolved","circular"):
            medians = {m:azimuthal_medians(fields[morph+"_"+m+suffix][0]) for m in MODELS}
            for sector,name in enumerate(AZIMUTH_SELECTIONS):
                for indices,w in zip(triplets,weights,strict=True):
                    row = dict(frame="origin_subtracted" if suffix else "raw", morphology=morph,
                               sector=name, inner_kpc=radii[indices[0]], middle_kpc=radii[indices[1]],
                               outer_kpc=radii[indices[2]])
                    curves = {m:v[sector,indices] for m,v in medians.items()}
                    for loc,value in zip(("inner","middle","outer"),curves["newton"],strict=True):
                        row["gbar_"+loc+"_m_s2"] = value
                    if np.all(curves["newton"]>0):
                        curves["empirical"] = empirical_rar(curves["newton"])
                    else:
                        curves["empirical"] = None
                    for model,g in curves.items():
                        row[model+"_dex"] = (float(w@np.log10(g)) if g is not None and np.all(g>0)
                                              else None)
                    for model in CONTROLS:
                        row["gap_"+model+"_dex"] = subtract(row["qumond_dex"],row[model+"_dex"])
                    yield row


def sensitivity(rows):
    for triple in zip(*rows,strict=True):
        key = ("frame","morphology","sector","inner_kpc","middle_kpc","outer_kpc")
        identity = {k:triple[0][k] for k in key}
        if any(any(row[k]!=v for k,v in identity.items()) for row in triple):
            raise ValueError("Different sectors or triplets")
        for model in CONTROLS:
            base,fine,wide = [r["gap_"+model+"_dex"] for r in triple]
            mesh, box = subtract(fine,base), subtract(wide,base)
            valid = None not in (base,fine,wide)
            yield dict(**identity,control=model,base_dex=base,fine_dex=fine,wide_dex=wide,
                       mesh_shift_dex=mesh,box_shift_dex=box,
                       same_nonzero_sign=(min(base,fine,wide)>0 or max(base,fine,wide)<0) if valid else None,
                       max_shift_over_base=max(abs(mesh),abs(box))/abs(base) if valid and base else None)


def compare(roots):
    rows, settings = [], None
    for root,grid in zip(roots,GRIDS,strict=True):
        if (root/"FAILED").exists() or (root/"COMPLETE").read_text().strip()!="NGC1744_REFERENCE_FORCES_COMPLETE":
            raise ValueError("Incomplete reference job")
        hashes = {k:v for v,k in (line.split() for line in (root/"artifacts.sha256").read_text().splitlines())}
        for file in ("revision.txt","products/report.json","products/fields.npz"):
            if sha256(root/file)!=hashes[file]:
                raise ValueError(f"Checksum mismatch for {root/file}")
        report = json.loads((root/"products/report.json").read_text())
        if (report["mesh"],report["box_kpc"])!=grid or report["solver"]!="discrete_reference":
            raise ValueError("Expected 256/64, 512/64, 512/128 periodic references in order")
        config = [(root/"revision.txt").read_text()] + [report[k] for k in
                  ("source_sha256","heights_kpc","m200_msun","r200_kpc","c200")]
        if settings is not None and settings != config:
            raise ValueError("Source, heights, halo or revision changed")
        settings = config
        with np.load(root/"products/fields.npz") as fields:
            np.testing.assert_array_equal(fields["radius_kpc"],RADII)
            np.testing.assert_array_equal(fields["phi_rad"],PHI)
            rows.append(list(features(RADII,fields)))
    return list(sensitivity(rows))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("roots",type=Path,nargs=3)
    parser.add_argument("output",type=Path)
    args = parser.parse_args()
    write_csv(args.output,compare(args.roots))
