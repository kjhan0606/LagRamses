"""Cross-check fixed-mask mass from two earlier, independent AMR reductions."""
import json
from pathlib import Path

import numpy as np

base = Path(__file__).resolve().parents[1] / "results"


def read(name):
    return json.loads((base / name).read_text())


result = read("g434_growth_pair_1774920/summary.json")["models"]
for j, (epoch, thermal) in enumerate((
        (1766394, "g434_matched_late_pair_1765213"),
        (1766403, "g434_lcdm_qumond_z86_1765635_1765696/pair"))):
    velocity = read(f"g434_matched_inflow_{epoch}/inflow.json")["models"]
    energy = read(f"{thermal}/thermal.json")
    for model, arm in (("Q", "qumond"), ("N", "newton"), ("L", "lcdm")):
        header = result[model]["headers"][j]
        region = velocity[arm]["shared_zoom_region"]
        np.testing.assert_allclose(velocity[arm]["header"]["aexp"], header["aexp"], rtol=1e-11, atol=0)
        assert region["cells"] == 15116
        mass = result[model][("start_code", "end_code")[j]]
        inferred = region["relative_density_mean"] * header["gas_mass_code"] * region["cells"] / 256**3
        np.testing.assert_allclose(mass, inferred, rtol=1e-10, atol=0)
        if model != "N":
            direct = energy[arm.upper()]["regions"]["initial_zoom_mask"]["gas_mass_code"]
            np.testing.assert_allclose(mass, direct, rtol=1e-10, atol=0)
        print(model, header["aexp"], mass, inferred)

print("Q/N fractional change ratio", result["Q"]["growth"]/result["N"]["growth"])
