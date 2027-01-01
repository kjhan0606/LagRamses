"""Check live particle and cell forces after remapping the G451 Poisson guesses."""
import json
from pathlib import Path
import re
import numpy as np

from check_qumond_cosmo_step import records


def ledger(logs, trial):
    log = logs[0]
    fields = records(log, "RAR_QUMOND_PUBLICATION_V1", 10)
    mesh = records(log, "RAR_QUMOND_MPI_REGRID_V1", 4)
    seeds = records(log, "RAR_SEQUENTIAL_SEED_V1", 5)
    updates = records(log, "RAR_QUMOND_EVOLVE_END_V1", 5)
    np.testing.assert_array_equal(updates[:, 0], np.arange(8))
    np.testing.assert_allclose(updates[:, 3], .05, rtol=0, atol=1e-12)
    np.testing.assert_array_equal(mesh[:, 0], [0, 1, 4])
    np.testing.assert_array_equal(seeds[:, :3], [[2, 0, 1], [3, 1, 2]])
    if (len(fields) != 20 or fields[-1, 0] != 7 or np.max(abs(fields[:, 5:7])) > 1e-9
            or np.max(abs(fields[:, 7])) > 1e-12):
        raise ValueError("Incomplete or unconverged QUMOND history")
    events = [records(t, "RAR_STELLAR_BIRTH_V1", 13) for t in logs]
    births = np.vstack(events)
    if len(births) != 65 or min(births[:, 0]) != 0:
        raise ValueError("Expected the dense eight-step test with stars from step zero")
    # Both sources are active by the last mesh change. Never extrapolate
    # a pre-birth gas increment across the same-time particle refresh.
    if any(tag in t for t in logs for tag in ("RAR_QUMOND_REGRID_GAS_HISTORY_V1",
                                               "RAR_QUMOND_REGRID_SECANT_V1")):
        raise ValueError("Pre-birth increment used after a live source refresh")
    guesses = records(log, "RAR_QUMOND_REGRID_GUESS_V1", 2)
    np.testing.assert_array_equal(guesses, mesh[:, :2] if trial else mesh[:0, :2])
    counts = {tag: sum(t.count(tag) for t in logs) for tag in
              ("RAR_STELLAR_COMMIT_V1", "RAR_AGN_COMMIT_V1", "RAR_NATIVE_SINK_ACCRETION_V1")}
    if min(counts.values()) <= 0:
        raise ValueError("Missing star, AGN or accretion records")
    return fields, mesh, seeds, events, dict(
        ledger_counts=counts, predictions=len(guesses), births=len(births), seeds=len(seeds),
        publications=len(fields), iterations=fields[:, 3:5].sum(axis=0).astype(int).tolist(),
        largest_relative_residual=float(abs(fields[:, 5:7]).max()),
        largest_phantom_imbalance=float(abs(fields[:, 7]).max()))


def table(path, width):
    # Fortran ES24.16 can omit the exponent letter below 1e-99.
    rows = [re.sub(r"(?<=\d)([-+]\d{3})(?=\s|$)", r"E\1", line)
            for line in path.read_text().splitlines() if line and not line.startswith("#")]
    values = np.loadtxt(rows, ndmin=2) if rows else np.empty((0, width))
    if values.shape[1] != width or not np.isfinite(values).all():
        raise ValueError(f"Invalid export {path}")
    return values


def error(a, b, weights):
    """Relative weighted L2 and maximum vector difference in reference RMS units."""
    scale = max(abs(a).max(), abs(b).max())
    if not scale:
        return [0., 0.]
    power = np.sum((a/scale)**2, axis=1)
    delta = np.sum(((a-b)/scale)**2, axis=1)
    norm = np.average(power, weights=weights)
    if norm == 0:
        raise ValueError("Nonzero field for a zero reference")
    return [float(np.sqrt(x/norm)) for x in (np.average(delta, weights=weights), delta.max())]


def compare(root):
    roots = [root / name for name in ("reference", "remap")]
    left, right = [ledger([(path/f"rank_{rank}.log").read_text() for rank in range(4)], i)
                   for i, path in enumerate(roots)]
    np.testing.assert_array_equal(left[0][:, :3], right[0][:, :3])
    np.testing.assert_array_equal(left[1], right[1])
    np.testing.assert_array_equal(left[2][:, :4], right[2][:, :4])
    for a, b in zip(left[3], right[3], strict=True):
        np.testing.assert_array_equal(a[:, :6], b[:, :6])
    if left[4]["ledger_counts"] != right[4]["ledger_counts"]:
        raise ValueError("Changed feedback or accretion event count")
    output = dict(reference=left[4], remap=right[4], epochs=[],
                  units="Each error pair gives weighted L2 and peak difference divided by reference RMS.")
    files = []
    def pair(names, width=13):
        result = []
        for folder in roots:
            paths = [folder/name for name in names]
            files.extend(paths)
            result.append(np.vstack([table(f, width) for f in paths]))
        return result

    ranks = range(1, 5)
    for i, field in enumerate(left[0]):
        a, b = pair([f"composite_epoch_{i:05d}_rank{r:05d}_leaf.tsv" for r in ranks])
        np.testing.assert_array_equal(a[:, :6], b[:, :6])
        vol = a[:, 5]**3
        if len(a) != field[2] or abs(vol.sum()-1) > 1e-12 or np.any(vol <= 0):
            raise ValueError("Incomplete native leaf volume")
        row = dict(epoch=i, step=int(field[0]), time=float(field[1]), leaves=len(a),
                   force=error(a[:, 10:], b[:, 10:], vol),
                   density=error(a[:, 6:7], b[:, 6:7], vol),
                   phantom_density=error(a[:, 9:10], b[:, 9:10], vol))
        for family, names in (("stars", [f"particles_epoch_{i:05d}_rank{r:05d}.tsv" for r in ranks]),
                              ("sinks", [f"sinks_epoch_{i:05d}.tsv"])):
            a, b = pair(names)
            np.testing.assert_array_equal(a[:, :3], b[:, :3])
            row[family] = dict(count=len(a))
            if len(a):
                for label, col in (("mass", slice(3, 4)), ("velocity", slice(7, 10)), ("force", slice(10, 13))):
                    row[family][label] = error(a[:, col], b[:, col], None)
                row[family]["max_position_change_box"] = float(abs(a[:, 4:7]-b[:, 4:7]).max())
        output["epochs"].append(row)
    if row["stars"]["count"] != 65 or row["sinks"]["count"] != 2:
        raise ValueError("Missing live source exports")
    for step, _, before, after in left[1]:
        for phase, count in (("before", before), ("after", after)):
            a, b = pair([f"gas_regrid_{int(step):05d}_{phase}_rank{r:05d}.tsv" for r in ranks], 23)
            np.testing.assert_array_equal(a[:, :4], b[:, :4])
            if len(a) != count:
                raise ValueError("Incomplete remap inventory")
    output["max_cell_force_relative_l2"] = max(row["force"][0] for row in output["epochs"])
    output["max_cell_force_over_rms"] = max(row["force"][1] for row in output["epochs"])
    # Preserve the native tables for investigation if a trajectory separates.
    # These are triage thresholds for this eight-update test, not error bars.
    output["review_required"] = (
        output["max_cell_force_relative_l2"] > 1.e-6 or output["max_cell_force_over_rms"] > 1.e-5
        or any(row["density"][0] > 1.e-6 for row in output["epochs"])
        or any(row[family].get("max_position_change_box", 0.) > 1.e-6
               for row in output["epochs"] for family in ("stars", "sinks"))
        or any(row[family][name][0] > 1.e-5 for row in output["epochs"]
               for family in ("stars", "sinks") if row[family]["count"]
               for name in ("mass", "velocity", "force")))
    return output, files


if __name__ == "__main__":
    result, files = compare(Path("."))
    print(json.dumps(result, allow_nan=False, indent=2))
    Path("exports.txt").write_text("".join(f"{path}\n" for path in files))
