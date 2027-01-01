"""Re-evaluate G451 gas peaks at the native Lambda CDM gravity update."""
from collections import Counter
import hashlib
import json
from pathlib import Path
import stat
import sys

import h5py
import numpy as np

from g451_gas_wells import RADII, crop, links, measure_patch
from g451_well_history import domain, load
from g451_well_native import refresh

STEPS = {"extend": 572, "step621": 772}
RANKS = 8


def write(path, obj):
    with path.open("x") as stream:
        json.dump(obj, stream, indent=2, allow_nan=False)
        stream.write("\n")


def select(saved, origin, trace):
    """Use every complete region, regardless of the earlier energy test."""
    mask = np.zeros_like(trace)
    peaks = []
    seen = set()
    for row in saved["peaks"]:
        if row["status"] == "insufficient_coverage":
            continue
        site = np.asarray(row["cell_xyz"], dtype=int) - origin
        if (row["status"] not in {"candidate", "below_criterion"}
                or [r["half_width_cells"] for r in row["radii"]] != list(RADII)
                or np.any(site < max(RADII)) or np.any(site + max(RADII) >= trace.shape)
                or not trace[tuple(site)] or tuple(site) in seen):
            raise ValueError("Invalid or repeated peak in the registered trace")
        seen.add(tuple(site))
        mask[crop(site, max(RADII))] = True
        peaks.append(row)
    for label in ("candidate", "below_criterion", "insufficient_coverage"):
        if sum(p["status"] == label for p in saved["peaks"]) != saved["counts"][label]:
            raise ValueError("Peak inventory differs from registered counts")
    return mask, peaks


def selection(root, stage, snapshot):
    data = json.loads((root.parent / "history.json").read_text())["samples"][stage]["l"]
    meta = data["meta"]
    if (meta["model"] != "l" or meta["step"] != STEPS[stage] or meta["synchronized"]
            or meta["snapshot"] != str(snapshot) or meta["births"] or meta["sinks"]
            or meta["active_stars"] or not meta["native_leaf_counts"]["12"]
            or any(n for lev, n in meta["native_leaf_counts"].items() if int(lev) != 12)):
        raise ValueError("Expected the registered starless, native L12 Lambda CDM checkpoint")
    cells = np.genfromtxt(root.parent / "parent_cells.csv.gz", delimiter=",", names=True)
    if len(cells) != 2015:
        raise ValueError("Unexpected trace size")
    origin, trace = domain(np.column_stack([cells[k] for k in ("ix", "iy", "iz")]).astype(int))
    mask, peaks = select(data, origin, trace)
    count = int(mask.sum())
    if count > meta["native_leaf_counts"]["12"] or count > 35_000_000:
        raise ValueError("The selection exceeds the L12 inventory or storage budget")
    return origin, mask, peaks, data


def prepare(root, stage, snapshot):
    origin, mask, peaks, saved = selection(root, stage, snapshot)
    count = int(mask.sum())
    value = dict(snapshot=str(snapshot), step=STEPS[stage], complete_peaks=len(peaks),
                 excluded=saved["counts"]["insufficient_coverage"], cells=count,
                 temporary_bytes=mask.size+160*count+128*RANKS if count else 0)
    if count:
        grid = [STEPS[stage], *origin, *mask.shape, count]
        with (root / "well_grid.txt").open("x") as f:
            print(*grid, file=f)
        with (root / "well_mask.bin").open("xb") as f:
            mask.ravel(order="F").tofile(f)
    write(root / "selection.json", value)
    print(json.dumps(value), flush=True)


def check_saved(actual, expected):
    if isinstance(expected, dict) and actual.keys() == expected.keys():
        for key in expected:
            check_saved(actual[key], expected[key])
    elif isinstance(expected, list) and len(actual) == len(expected):
        for a, b in zip(actual, expected):
            check_saved(a, b)
    elif isinstance(expected, float):
        if not np.isclose(actual, expected, rtol=2.e-11, atol=1.e-13):
            raise ValueError("Stored well measurement did not reproduce")
    elif actual != expected:
        raise ValueError("Stored peak structure or decision did not reproduce")


def evaluate(field, origin, peaks, meta, *, baseline=False):
    result = []
    for old in peaks:
        site = np.asarray(old["cell_xyz"])-origin
        measures = []
        for radius in RADII:
            box = field[crop(site, radius)]
            if box.shape[:3] != (2*radius+1,)*3 or not (box[..., 10] == 1).all():
                raise ValueError("A registered peak is no longer covered")
            measures.append(measure_patch(box, meta))
        new = dict(cell_xyz=old["cell_xyz"], radii=measures,
                   density_over_mean=float(field[tuple(site)][0] * (meta["omega_m"]/meta["omega_b"])),
                   status="candidate" if all(item["qualifies"] for item in measures) else "below_criterion")
        if baseline:
            check_saved(new, old)
        result.append(new)
    return result


def compare(old, new):
    if len(old) != len(new) or any(x["cell_xyz"] != y["cell_xyz"] for x, y in zip(old, new)):
        raise ValueError("Peaks are not matched by position")
    changes = Counter(a["status"]+" to "+b["status"] for a, b in zip(old, new))
    delta = {}
    for i, radius in enumerate(RADII):
        delta[radius] = {}
        for key in ("barrier_peculiar_km2_s2", "barrier_proper_km2_s2", "centre_margin_km2_s2",
                    "core_mass_fraction"):
            values = [b["radii"][i][key]-a["radii"][i][key] for a, b in zip(old, new)]
            delta[radius][key] = dict(median=float(np.median(values)), max_abs=float(np.max(np.abs(values))))
    return dict(transitions=dict(changes), fresh_minus_saved=delta)


def measure(root, stage, snapshot):
    origin, mask, peaks, saved = selection(root, stage, snapshot)
    meta = saved["meta"].copy()
    report = dict(meta=meta, peaks=[], excluded=saved["counts"]["insufficient_coverage"],
                  scope="Only density maxima with full native coverage at both radii.")
    if peaks:
        with h5py.File(snapshot) as h5:
            time = np.asarray(h5["header"].attrs["time"]).item()
        field, h = load(snapshot, "l", origin, mask.shape)
        check_saved(json.loads(json.dumps(h)), meta)
        evaluate(field, origin, peaks, meta, baseline=True)
        report["audit"] = refresh(root, field, mask, step=STEPS[stage], aexp=meta["aexp"], time=time)
        report["peaks"] = evaluate(field, origin, peaks, meta)
        report["change"] = compare(peaks, report["peaks"])
        meta["synchronized"] = True
        meta["synchronization_scope"] = "Only the reported L12 peak cubes"
        del field
    else:
        report["scope"] = "No completely covered peak. No replay or synchronization."
    report["counts"] = dict(complete=len(peaks),
                            candidates=sum(p["status"] == "candidate" for p in report["peaks"]))
    write(root / "measured.json", report)
    print(stage, report["counts"], report.get("change"), flush=True)


def combine(root):
    history = json.loads((root / "history.json").read_text())
    fresh = {s: json.loads((root / s / "measured.json").read_text()) for s in STEPS}
    pairs = {}
    for stage in STEPS:
        q = history["samples"][stage]["q"]
        if not q["meta"]["synchronized"]:
            raise ValueError("Missing QUMOND synchronization record")
        pairs[stage] = links(fresh[stage], q, simultaneous=True)
    write(root / "comparison.json",
          dict(consecutive_l=links(*fresh.values()), equal_epoch=pairs,
               scope="Spatial associations of complete candidates. No claim of binding, stars or rotation."))


def cleanup(root):
    """Retire exactly the diagnostic streams after both epoch reports pass."""
    if (root / "removed.tsv").exists() or not (root / "comparison.json").is_file():
        raise ValueError("No paired report or cleanup already attempted")
    inventory = []
    for stage in STEPS:
        folder = root / stage
        selected = json.loads((folder / "selection.json").read_text())
        measured = json.loads((folder / "measured.json").read_text())
        sizes = {}
        if selected["cells"]:
            audit = measured["audit"]
            if (not measured["meta"]["synchronized"] or audit["cells"] != selected["cells"]
                    or sum(audit["rank_cells"]) != selected["cells"] or len(audit["rank_cells"]) != RANKS):
                raise ValueError("Missing or incomplete validation")
            for rank, count in enumerate(audit["rank_cells"], 1):
                for phase in (1, 2):
                    sizes[f"well_{phase}_{rank:05d}.bin"] = 64+80*count
            sizes["well_mask.bin"] = selected["temporary_bytes"]-sum(sizes.values())
        for name, size in sizes.items():
            file = folder / name
            info = file.lstat()
            if (file.resolve() != file or not stat.S_ISREG(info.st_mode) or info.st_nlink != 1
                    or info.st_size != size or size <= 0):
                raise ValueError("Unexpected diagnostic stream")
            digest = hashlib.sha256()
            with file.open("rb") as stream:
                for chunk in iter(lambda: stream.read(2**20), b""):
                    digest.update(chunk)
            inventory.append((file, info, digest.hexdigest()))
    with (root / "removed.tsv").open("x") as log:
        print("file", "bytes", "allocated", "sha256", sep="\t", file=log)
        for file, info, digest in inventory:
            current = file.lstat()
            if (current.st_ino, current.st_ctime_ns) != (info.st_ino, info.st_ctime_ns):
                raise ValueError("Temporary file changed after validation")
            file.unlink()
            print(file.relative_to(root), info.st_size, info.st_blocks*512, digest, sep="\t", file=log, flush=True)


if __name__ == "__main__":
    task = sys.argv[1]
    root = Path.cwd()
    if task in ("combine", "cleanup"):
        {"combine": combine, "cleanup": cleanup}[task](root)
    else:
        {"prepare": prepare, "measure": measure}[task](root, sys.argv[2], Path(sys.argv[3]))
