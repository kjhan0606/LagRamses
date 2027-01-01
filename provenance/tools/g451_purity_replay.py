"""Recount the L12 CDM particles around published gas peaks, without assigning stellar centres."""

import json
import math
from pathlib import Path

import h5py
import numpy as np

from g451_radial_purity import _census
from ramses_snapshot_units import physical_units


def replay(snapshot, reference):
    snapshot = Path(snapshot)
    report = reference["models"]["l"]
    radii = np.array([.25, .5, 1., 2., 4., 8., 12., 16., 20.87])
    output = {}
    with h5py.File(snapshot, "r") as f:
        h = f["header"].attrs
        a, width, h0, om, ob = (h[k].item() for k in ("aexp", "boxlen_ini", "h0", "omega_m", "omega_b"))
        box = physical_units(snapshot, a, width, h0, om).box_kpc
        if (h["nstep_coarse"].item() != report["step"] or
                not math.isclose(a, report["aexp"], rel_tol=1.e-11) or
                not math.isclose(box, report["box_kpc"], rel_tol=1.e-11)):
            raise ValueError("Different reference time or length scale")
        classes = (1.-ob/om) * np.exp2(-3.*np.arange(12, 7, -1))
        for m, xyz in reference["peak_centres_box"].items():
            counts, masses, _ = _census(f["particles"], np.array(xyz), (radii/box)**2, classes)
            if (counts[0, -1] != report["inventory"]["fine_cdm"] or
                    sum(counts[:2, -1]) != report["inventory"]["cdm"] or counts[2, -1] != 0):
                raise ValueError("The box-wide particle inventory changed")
            rows = []
            for i, radius in enumerate(radii):
                total = masses[:, i].sum()
                frac = float(masses[1, i]/total) if total else None
                rows.append(dict(radius_kpc=float(radius), fine_cdm_count=int(counts[0, i]),
                                 coarse_cdm_count=int(counts[1, i]), coarse_cdm_fraction=frac))
            prior = report["peak_apertures"][m]
            if len(prior) != 6:
                raise ValueError("Unexpected gas-peak census")
            for old, new in zip(prior, rows[:6], strict=True):
                for key in ("radius_kpc", "fine_cdm_count", "coarse_cdm_count"):
                    if old[key] != new[key]:
                        raise ValueError(f"Different {key} in the gas-peak replay")
                np.testing.assert_allclose(old["coarse_cdm_fraction"], new["coarse_cdm_fraction"],
                                           rtol=1.e-9, atol=1.e-12)
            output[m] = rows
    if set(output) != {"l", "q"}:
        raise ValueError("Missing peak position")
    return dict(z=reference["z"], step=report["step"], model="l", reproduced_apertures=12,
                scope=("The same Lambda CDM snapshot is evaluated at two gas density maxima. "
                       "The QUMOND label indicates a centre coordinate only. No stellar disc is present."),
                peak_centres_box=reference["peak_centres_box"], profiles=output)


if __name__ == "__main__":
    reference = json.loads(Path("resolution.json").read_text())
    print(json.dumps(replay(Path("snapshots.txt").read_text().split()[1], reference), indent=2, allow_nan=False))
