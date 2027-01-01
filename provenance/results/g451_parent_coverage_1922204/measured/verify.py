"""Reconcile the measured G451 halo members and gas tracer inputs from compact files."""
import csv
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
RESULTS = HERE.parent.parent
SEED = RESULTS / "g451_l13_ic_pair_1912083"
COHORTS = RESULTS / "g451_parent_mass_budget_1914351" / "cohorts"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def manifest(path):
    entries = [line.split(maxsplit=1) for line in path.read_text().splitlines()]
    table = {key: value for value, key in entries}
    assert len(entries) == len(table)
    return table


def verify():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    row, = csv.DictReader((HERE/"slurm.psv").read_text().splitlines(), delimiter="|")
    assert (row["JobIDRaw"], row["State"], row["ExitCode"]) == ("1922204", "COMPLETED", "0:0")
    assert (HERE/"COMPLETE").read_text().strip() == "G451_PARENT_COVERAGE_VERIFIED"
    for key, value in manifest(HERE/"artifacts.sha256").items():
        assert sha(HERE/key) == value
    sources = manifest(HERE/"inputs.sha256")
    assert sources["masks.sha256"] == sha(HERE.parent/"masks.sha256")
    masks = manifest(HERE.parent/"masks.sha256")
    inputs = manifest(SEED/"artifacts.sha256")
    assert inputs["fields.sha256"] == sha(SEED/"fields.sha256")
    raw = manifest(SEED/"fields.sha256")
    table = manifest(HERE/"views.sha256")
    coverage = json.loads((HERE/"coverage.json").read_text())["epochs"]
    ratios = []
    for model, field in (("l", "ic_pvar_00013"), ("q", "ic_pvar_00014")):
        assert inputs[model+".json"] == sha(SEED/(model+".json"))
        levels = {item["level"]:item for item in json.loads((SEED/(model+".json")).read_text())}
        n = levels[13]["fully_refined_trace_cells"]
        assert n == 2015
        for level in (12, 13):
            name = f"{model}{level}"
            prefix = f"{model}/ics/level_{level:03d}/"
            expected = masks[prefix+"ic_refmap"]
            assert expected == raw[prefix+"ic_refmap"] == raw[prefix+"ic_pvar_00001"]
            receipts = manifest(HERE/(name+".inputs"))
            if level == 12:
                cutoff = HERE/(name+".fields")
                assert receipts["reader_fields.sha256"] == sha(cutoff)
                fields = manifest(cutoff)
                assert fields["ic12/"+field] == expected
                assert fields["ic12/ic_refmap"] != expected  # terminal truncation
                assert fields["ic11/ic_refmap"] == raw[f"{model}/ics/level_011/ic_refmap"]
            else:
                views = "/gpfs/kjhan/RAR_QUMOND/initial_conditions/g451_reader_inputs_1914681/views.sha256"
                assert receipts[views] == sha(HERE/"views.sha256")
                assert table[f"{model}/ic13/{field}"] == expected
                assert table[f"{model}/ic12/ic_refmap"] == raw[f"{model}/ics/level_012/ic_refmap"]
            children = 8**(level-8)
            marked = levels[level]["marked"]
            ratios.append(marked/(n*children))
            print(name, "marked", marked, "inside trace", n*children,
                  "volume ratio", ratios[-1], "fraction outside", 1-n*children/marked)
    assert len(set(ratios)) == 1
    for z in ("4", "1", "0"):
        path = COHORTS/f"z{z}.json"
        assert sources[path.name] == sha(path)
        halo, = json.loads(path.read_text())["profiles"]
        assert halo["group_id"] == coverage[z]["group"]
        count = halo["enclosed_particles"]
        outside = count - halo["cohort_counts_in_r200c"]["trace"]
        masks_at_z = coverage[z]["masks"]
        assert set(masks_at_z) == {"l12", "q12", "l13", "q13"}
        ref = masks_at_z["l12"]["outside_trace_inside_r200c"]
        for name, data in masks_at_z.items():
            state = data["at_r200c"]
            assert state["parent_particles"] == count and state["outside_trace"] == outside
            assert state["proper_kpc"] == 1000*halo["r200c_mpc"]
            assert state["marked_volume_fraction"] == 1. and data["first_incomplete"] is None
            assert all(r["outside_trace"] == r["incomplete"] == 0 for r in data["rings"])
            assert data["rings"][-1]["proper_kpc"] == 20.87
            extra = data["outside_trace_inside_r200c"]
            assert len(extra) == outside == len({p["id"] for p in extra})
            for x, y in zip(extra, ref, strict=True):
                assert x["id"] == y["id"] and x["proper_kpc"] == y["proper_kpc"]
                assert x["marked_children"] == 8**(int(name[1:])-8)
        print("z", z, "R200c (proper kpc)", state["proper_kpc"], "members", count,
              "outside trace", outside, "radii (proper kpc)", sorted(x["proper_kpc"] for x in ref))


if __name__ == "__main__":
    verify()
