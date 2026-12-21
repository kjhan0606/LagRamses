"""Compare stellar isophotes with the projected shape change of the trial gas warp."""
import json
import math
from pathlib import Path


def rings(table, spacing):
    rows = []
    for line in table.read_text().splitlines():
        fields = line.split()
        if len(fields) != 55:
            raise ValueError(f"Unexpected S4G profile format in {table}")
        radius = float(fields[50])
        if 110 < radius < 192:
            if abs(radius - 0.75 * float(fields[0])) > 0.001:
                raise ValueError("Inconsistent semimajor axis units")
            rows.append(dict(radius_arcsec=radius, q=1-float(fields[5]), sigma_q=float(fields[6]),
                             pa_image_deg=float(fields[7]), sigma_pa_deg=float(fields[8]),
                             stop=int(fields[37]), ndata=int(fields[34]), nflag=int(fields[35])))
    selected = []
    for target in (120, 152, 184):
        row = min(rows, key=lambda r: abs(r["radius_arcsec"] - target))
        if abs(row["radius_arcsec"] - target) > spacing/2 + .001:
            raise ValueError("No nearby measured isophote")
        if not (0 < row["q"] <= 1 and row["sigma_q"] > 0 and row["ndata"] > 0):
            raise ValueError("Invalid ellipse fit")
        selected.append(row)
    return selected


def measure():
    base = 42.6
    bump = .6175
    change = math.cos(math.radians(base)) - math.cos(math.radians(base + bump))
    profiles = {}
    for band in (1, 2):
        for spacing in (2, 6):
            name = f"NGC1672.{band}fr{spacing}a_noclean_fin.dat"
            rows = rings(Path(name), spacing)
            start, middle, _ = rows
            twist = abs((middle["pa_image_deg"] - start["pa_image_deg"] + 90) % 180 - 90)
            if spacing == 2 and any(row["stop"] != 0 for row in rows):
                raise ValueError("The fine profile requires converged fits at all three radii")
            profiles[name] = dict(rows=rows, acute_pa_change_deg=twist,
                                  middle_formal_error_over_trial_q_change=middle["sigma_q"]/change)
    return dict(base_deg=base, peak_increment_deg=bump, thin_circular_ring_axis_ratio_change=change,
                profiles=profiles)


if __name__ == "__main__":
    print(json.dumps(measure(), indent=2, allow_nan=False))
