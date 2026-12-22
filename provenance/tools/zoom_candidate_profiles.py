"""Measure preliminary gas rotation profiles from verified stellar catalogues."""
import json
import math
from pathlib import Path
import sys

from rar_zoom_ring_forces import measure


RADII_KPC = [0.25, 0.5, 1., 2., 4., 8.]


def profile(snapshot, group, radii, azimuths):
    motion = group["kinematics"]
    return measure(Path(snapshot), radii, [0.], group["centre_box"],
                   motion["spin_axis"], azimuths,
                   ideal_gas_systemic_kms=motion["bulk_velocity_kms"])


def candidate(catalogue):
    # Choose the most massive association with a measurable stellar frame.
    groups = [g for g in catalogue["groups"] if g["centre_box"] is not None
              and g["kinematics"] and g["kinematics"]["spin_axis"] is not None]
    row = dict(scale_factor=catalogue["scale_factor"], snapshot=catalogue["snapshot"],
               stars_in_volume=catalogue["positive_mass_stars"],
               associations_with_axis=len(groups))
    if not groups:
        row["status"] = "no_stars" if not row["stars_in_volume"] else "no_stellar_frame"
        return row
    group = min(groups, key=lambda g: (-g["stellar_mass_msun"], g["first_star_id"]))
    result = profile(row["snapshot"], group, RADII_KPC, 64)
    if not math.isclose(result["scale_factor"], row["scale_factor"], rel_tol=1.e-12):
        raise ValueError("Snapshot epoch differs from stellar catalogue")
    row.update(status="candidate_profile", association=group, profile=result)
    return row


def paired(catalogues):
    report = {}
    for phase, models in catalogues.items():
        if set(models) != {"q", "l"} or not math.isclose(
                models["q"]["scale_factor"], models["l"]["scale_factor"], rel_tol=1.e-10):
            raise ValueError("Expected both gravity models at the same scale factor")
        report[phase] = {model: candidate(cat) for model, cat in models.items()}
    return report


if __name__ == "__main__":
    catalogues = json.loads(Path(sys.argv[1]).read_text())
    result = paired(catalogues)
    Path("profiles.json").write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")
