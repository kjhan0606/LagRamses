"""Audit existing rank logs for pre-cooling negative-energy alerts.

The alert is emitted only for negative internal energy.  Its absence is
limited to the particular diagnostic stage and is not a proof of positivity
throughout the whole hydrodynamic update.
"""

import json
import re
from pathlib import Path


def audit(name, expected_steps):
    root = Path(name)
    summary = json.loads((root / "summary.json").read_text())
    assert summary["steps"] == expected_steps
    assert summary["leaves"] == 256**3
    alerts = []
    for rank in range(16):
        text = (root / f"rank_{rank}.log").read_text()
        lines = [line for line in text.splitlines() if "godunov+sync" in line]
        alerts.extend({"rank": rank, "line": line} for line in lines)
        if rank == 0:
            steps = re.findall(r"Fine step=\s*(\d+)", text)
            # The terminal step marker records the reached output epoch.
            assert list(map(int, steps)) == list(range(expected_steps + 1))
            cooling = re.findall(r"RAR_GLOBAL_INVENTORY_V[12]before_cooling\s+(\d+)", text)
            # Two inventories are emitted per coarse step in this build.
            assert list(map(int, cooling)) == [i for i in range(expected_steps) for _ in range(2)]
    return {"steps": expected_steps, "ranks": 16, "alerts": alerts,
            "scope": "godunov+sync diagnostic only; absence is not full-trajectory positivity"}


result = {name: audit(name, steps) for name, steps in (("q", 621), ("qfine", 1242), ("n", 621))}
print(json.dumps(result, indent=2, allow_nan=False))
