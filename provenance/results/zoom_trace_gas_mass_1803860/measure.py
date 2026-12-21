"""Compare the selected parent-region gas mass with the full initial passive tag."""
import csv
import hashlib
import json
import math
from pathlib import Path
import sys

import h5py

BASE = Path("/gpfs/kjhan/RAR_QUMOND")
ROWS = (
    ("g434", 1802012, "original", 1802013, 1802014),
    ("g451", 1802002, "original", 1801736, 1801737),
    ("g451", 1802002, "compact", 1802605, 1802604),
    ("g470", 1802003, "original", 1801837, 1801838),
)


def checked(folder, name):
    path = folder / name
    entries = dict(reversed(line.split(maxsplit=1)) for line in (folder/"artifacts.sha256").read_text().splitlines())
    data = path.read_bytes()
    if hashlib.sha256(data).hexdigest() != entries[name]:
        raise ValueError(f"Checksum mismatch: {path}")
    return json.loads(data)


def measure():
    rows = []
    for group, moment_job, mask, lcdm, qumond in ROWS:
        directory = BASE/"analysis"/f"{group}_trace_ic_models_{moment_job}"
        assert (directory/"COMPLETE").read_text().strip() == f"{group} models TRACE_IC_VERIFIED"
        report = checked(directory, "report.json")
        assert (report["target"], report["z"], report["mode"]) == (group, 99, "models")
        fine = report["level_12"]
        n = fine["cells"]
        assert n == 4096 * report["level_8"]["cells"]
        for model, first, omega, side in (("l", lcdm, .315, "left"), ("q", qumond, .0493017, "right")):
            folder = BASE/"runs"/f"{group}_first_{model}_{first}"
            assert (folder/"COMPLETE").read_text().strip() == f"{group.upper()}_INITIAL_STEP_VERIFIED {model}"
            summary = checked(folder, "summary.json")
            assert summary["model"] == model
            if group == "g451" and mask == "original":
                # The first G451 runs predate the in-run mass inventory.
                audit = BASE/"analysis/zoom_first_mass_1801836"
                assert (audit/"COMPLETE").read_text().strip() == "ZOOM_TAGGED_GAS_MASS_VERIFIED"
                assert (audit/"sample.txt").read_text().strip() == "g451"
                assert str(folder/"rank_0.log") in (audit/"sources.sha256").read_text()
                summary = checked(audit, f"{model}.json")
                assert summary["model"] == model
            tag = summary["tagged_gas"]
            assert tag["floored_cells"] == 0 and n < tag["cells"]
            seed = Path(report["seed"])
            data = checked(seed, f"{model}.json")
            finest, = (r for r in data if r["level"] == 12)
            assert finest["fully_refined_trace_cells"] == n // 4096
            # The compact control shares the density field exactly with the original G451 run.
            assert (folder/"ic12/ic_deltab").samefile(seed/model/"ics/level_012/ic_deltab")
            mean, = fine["density_contrast"][f"mean_{side}"]
            mass = n * (1. + mean) * (.0493017 / omega) / 8**12
            tagged = tag["expected_mass_box"]
            assert 0 < mass < tagged and math.isclose(tagged, tag["measured_mass_box"], rel_tol=1.e-6)
            rows.append(dict(group=group, mask=mask, model=model, trace_cells=n, marked_cells=tag["cells"],
                             trace_fraction_by_volume=n/tag["cells"], trace_mass_box=mass,
                             total_tag_mass_box=tagged, trace_fraction_by_mass=mass/tagged))
    with open("fractions.csv", "w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


def particle_columns(path):
    with h5py.File(path) as f:
        p = f["particles"]
        count = int((p["ptypep"][:] == 1).sum())
        assert count > 0
        return dict(path=str(path), active_stars=count, columns=sorted(p.keys()), attributes=sorted(p.attrs))


if __name__ == "__main__":
    measure()
    files = [Path(p) for p in sys.argv[1:]]
    Path("stellar_schema.json").write_text(json.dumps([particle_columns(p) for p in files], indent=2) + "\n")
