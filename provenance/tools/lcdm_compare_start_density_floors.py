"""Compare two starts through the same RAMSES density reader."""

import argparse
from hashlib import sha256
import json
import re
from pathlib import Path

from lcdm_g434_density_floor_summary import summarize, unique_logged_value


def verified_digest(root, file, manifest):
    hashes = {}
    for line in (root / manifest).read_text().splitlines():
        digest, name = line.split(maxsplit=1)
        path = Path(name)
        hashes[path if path.is_absolute() else root / path] = digest
    digest = sha256((root / file).read_bytes()).hexdigest()
    if digest != hashes.get(root / file):
        raise ValueError(f"Hash mismatch for {root / file}")
    return digest


def initial_leaves(log, levels):
    """Count oct leaves before the first integration step in a 3D unit box."""
    blocks = re.findall(r"Initial mesh structure(.*?)Starting time integration", log, re.S)
    if len(blocks) != 1:
        raise ValueError("Missing or repeated initial mesh")
    grids = {}
    for level, count in re.findall(r"Level\s+(\d+) has\s+(\d+) grids", blocks[0]):
        level = int(level)
        if level in grids or level > max(levels):
            raise ValueError("Duplicate or unexpected refinement level")
        grids[level] = int(count)
    if any(grids.get(level, 0) <= 0 for level in levels) or grids[8] != 8**7:
        raise ValueError("Missing level or incomplete base grid")
    leaves = {level: 8*grids[level]-grids.get(level+1, 0) for level in levels}
    if any(count < 0 for count in leaves.values()):
        raise ValueError("More child grids than parent cells")
    return leaves


def paired_budget(later, earlier):
    rows = []
    if later["status"] != earlier["status"]:
        raise ValueError("Incompatible density diagnostic types")
    detailed = later["status"] == "detailed"
    if len(later["levels"]) != len(earlier["levels"]):
        raise ValueError("Different numbers of AMR levels")
    for low, high in zip(later["levels"], earlier["levels"]):
        if low["level"] != high["level"] or low["initial_leaves"] != high["initial_leaves"]:
            raise ValueError("Initial AMR leaf counts differ between epochs")
        row = dict(level=low["level"], initial_leaves=low["initial_leaves"],
                   floored_change=high["leaf_floored"]-low["leaf_floored"])
        if detailed:
            row.update(nonpositive_change=high["leaf_nonpositive"]-low["leaf_nonpositive"],
                       positive_below_floor_change=high["leaf_positive_below_floor"]-
                       low["leaf_positive_below_floor"],
                       added_mass_change_msun=high["leaf_added_mass_msun"]-low["leaf_added_mass_msun"])
        rows.append(row)
    return dict(convention="z99 minus z49, final initialization pass on each level",
                levels=rows, added_mass_change_msun=(
                    earlier["total_leaf_added_mass_msun"]-later["total_leaf_added_mass_msun"]
                    if detailed else None))


def read(root, redshift, levels, allow_legacy):
    hashes = {file: verified_digest(root, file, manifest) for file, manifest in
              (("run.log", "artifacts.sha256"), ("effective.nml", "inputs.sha256"),
               ("ramses_final3d", "inputs.sha256"))}
    log = (root / "run.log").read_text()
    if "Run completed" not in log or any(root.glob("output_[0-9]*")):
        raise ValueError(f"Expected a completed reader without snapshots in {root}")
    ranks = unique_logged_value(r"^\s*Working with nproc\s*=\s*(\d+) for ndim = 3", log)
    report = summarize(log, allow_legacy, expected_redshift=redshift, levels=levels)
    if report["status"] not in ("detailed", "legacy_bounds_only"):
        raise ValueError(f"Unexpected reader status in {root}: {report['status']}")
    leaves = initial_leaves(log, levels)
    for row in report["levels"]:
        count = leaves[row["level"]]
        if row["leaf_floored"] > count:
            raise ValueError("Floor count exceeds initial leaves")
        row["initial_leaves"] = count
        row["floored_per_million_leaves"] = 1e6*row["leaf_floored"]/count if count else None
    return dict(run=root.name, ranks=int(ranks), input_sha256=hashes, **report)


def compare(later_root, earlier_root, max_level, allow_legacy=False):
    levels = tuple(range(8, max_level + 1))
    later, earlier = (read(path.resolve(), z, levels, allow_legacy)
                      for path, z in ((later_root, 49), (earlier_root, 99)))
    cosmology = lambda report: {k: v for k, v in report["cosmology"].items() if k != "initial_aexp"}
    if (cosmology(later) != cosmology(earlier) or later["ranks"] != earlier["ranks"]
            or any(later["input_sha256"][key] != earlier["input_sha256"][key]
                   for key in ("effective.nml", "ramses_final3d"))):
        raise ValueError("Reader physics, binary, MPI ranks or background differ")
    for before, after in zip(later["levels"], earlier["levels"]):
        if before["floor"] != after["floor"] or before["dfact"] != 1 or after["dfact"] != 1:
            raise ValueError("Expected equal floors and native starting density on each level")
    return dict(
        scope="Direct gas density correction during initialization, before evolution.",
        z49=later, z99=earlier, paired_leaf_budget=paired_budget(later, earlier),
        leaf_floor_count_change_z99_minus_z49=sum(r["leaf_floored"] for r in earlier["levels"])
        - sum(r["leaf_floored"] for r in later["levels"]),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("z49", type=Path)
    parser.add_argument("z99", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--max-level", type=int, choices=(11, 12), default=12)
    parser.add_argument("--allow-legacy", action="store_true")
    args = parser.parse_args()
    result = compare(args.z49, args.z99, args.max_level, args.allow_legacy)
    payload = json.dumps(result, indent=2, allow_nan=False)
    with args.output.open("x") as stream:
        stream.write(payload + "\n")
