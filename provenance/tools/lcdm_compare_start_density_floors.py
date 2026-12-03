"""Compare two starts through the same RAMSES density reader."""

import argparse
from hashlib import sha256
import json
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
        z49=later, z99=earlier,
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
