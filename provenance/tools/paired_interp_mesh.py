"""Check a staged AMR interpolation run against the corresponding live-CDM reference."""
from pathlib import Path
import json
import os
import sys
import numpy as np
from paired_growth import load, norm
from paired_dual_audit import phases, budget, measure
from paired_sonic import entropy
from paired_entropy import extract, volumes, measure as inequality, localize


def check(folder, old, steps, level=6):
    size = 2**level
    os.environ["RAR_CDM64_WITNESS"] = str(folder/"exact.txt")
    raw = np.fromfile(folder/"run/gas_base.bin", "<f8").reshape(steps+1, 4105)
    ref = np.fromfile(old/"run/gas_base.bin", "<f8").reshape(61, 4105)
    np.testing.assert_array_equal(raw[:, :4], ref[:steps+1, :4])
    np.testing.assert_array_equal(raw[0], ref[0])
    for lev in (level, level+1):
        name = "paired_force_%d.tsv" % lev
        if (folder/"run"/name).read_bytes() != (old/"run"/name).read_bytes():
            raise ValueError("Different initial force")
    if steps == 2:
        stats, _, _ = load(folder, "lcdm", steps, "native", base=level, targets=())
        hist, entry = phases((folder/"run/run.log").read_text(), steps, level)
        leaves = np.fromfile(folder/"run/entropy.bin", "<f8").reshape(-1, 5)
        stats.update(budget(hist, entry)[0], **entropy(leaves, steps, entry, base=level))
    elif steps == 60:
        stats, epochs, f, raw, hist, entry = measure(folder, level, folder.parent.name, steps)
        stats["z47"] = epochs[-1]
        os.environ["RAR_CDM64_WITNESS"] = str(old/"exact.txt")
        _, _, earlier = load(old, "lcdm", steps, "native", base=level, targets=(47.,))
        def growth(fields):
            return fields[47.]["0_7"] - fields[49.]["0_7"]
        stats["reference_growth_distance"] = norm(growth(f)-growth(earlier))/norm(growth(earlier))
        pre = folder.parent/"n2"
        np.testing.assert_array_equal(raw[:3], np.fromfile(pre/"run/gas_base.bin", "<f8").reshape(3, 4105))
    else:
        raise ValueError("Invalid run length")
    start, final = extract(folder/"run/entropy.bin", size, steps)
    np.testing.assert_array_equal(start, extract(old/"run/entropy.bin", size, 60)[0])
    a, b = [np.column_stack((d, volumes(size))) for d in (start, final)]
    stats["thermal"] = dict(**inequality(a, b), **localize(a, b, size))
    np.testing.assert_allclose(stats["thermal"]["U_over_U0"], stats["final_U_over_U0"], rtol=3e-12)
    if steps == 60:
        np.savez_compressed(folder/"endpoint.npz", final=final, phase=hist,
                            gas=raw[[0, epochs[-1]["left"], epochs[-1]["right"]]], endpoint=entry)
    print(json.dumps(stats, allow_nan=False, indent=2))


if __name__ == "__main__":
    check(Path(sys.argv[1]), Path(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]) if len(sys.argv) == 5 else 6)
