"""Compare the first calibrated QUMOND hydro step across MPI placements."""
import json
from pathlib import Path
import re
import sys

import numpy as np

def records(log, tag, size):
    rows = []
    lines = iter(log.splitlines())
    for line in lines:
        if tag not in line:
            continue
        fields = line.split(tag, 1)[1].split()
        while len(fields) < size:
            continuation = next(lines, None)
            if continuation is None or "RAR_" in continuation:
                raise ValueError("Truncated " + tag)
            fields.extend(continuation.split())
        if len(fields) != size:
            raise ValueError("Bad record length for " + tag)
        rows.append([float(re.sub(r"^([-+0-9.]+)([-+]\d{3})$", r"\1E\2", value.replace("D", "E")))
                     for value in fields])
    result = np.asarray(rows).reshape(-1, size)
    if not np.isfinite(result).all():
        raise ValueError("Nonfinite " + tag)
    return result


def extract(path):
    log = Path(path).read_text()
    assert "Run completed" in log
    assert "RAR_QUMOND_SECANT_GUESS_V1" in log
    publication = records(log, "RAR_QUMOND_PUBLICATION_V1", 10)[:3]
    inventory = records(log, "RAR_GLOBAL_INVENTORY_V1after_native_birth", 34)[:1]
    assert publication.shape == (3, 10) and inventory.shape == (1, 34)
    assert np.all(publication[:, 2] == 47607589)
    assert np.max(np.abs(publication[:, 5:7])) <= 1.01e-9
    assert inventory[0, 2] == 19 and inventory[0, 22] == 47607589
    return publication, inventory[0]


reference_pub, reference_inv = extract(sys.argv[1])
test_pub, test_inv = extract(sys.argv[2])
np.testing.assert_allclose(test_pub[:, 1], reference_pub[:, 1], rtol=1e-12)
np.testing.assert_allclose(test_inv[1], reference_inv[1], rtol=1e-12)
names = {3: "gas_mass", 7: "gas_energy", 20: "level_tag_mass", 21: "mask_mass"}
differences = {}
for index, name in names.items():
    assert reference_inv[index] != 0
    differences[name] = float(abs(test_inv[index] - reference_inv[index]) / abs(reference_inv[index]))
    np.testing.assert_allclose(test_inv[index], reference_inv[index], rtol=2e-5, atol=0)
force_difference = abs(test_pub[:, 9] - reference_pub[:, 9]) / abs(reference_pub[:, 9])
assert np.max(force_difference) <= 2e-5
print(json.dumps({"first_step": 1, "leaves": int(test_inv[22]),
                  "relative_differences": differences,
                  "rms_force_relative_differences": force_difference.tolist(),
                  "reference_iterations": reference_pub[:, 3:5].astype(int).tolist(),
                  "test_iterations": test_pub[:, 3:5].astype(int).tolist(),
                  "relative_tolerance": 2e-5,
                  "scope": "first step only; global metrics do not establish spatial force or restart convergence"},
                 indent=2, allow_nan=False))
