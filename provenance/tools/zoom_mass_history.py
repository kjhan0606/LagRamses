"""Compare whole-box inventories and passive gas tracers at equal expansion."""
import json
from pathlib import Path
import sys

import h5py
import numpy as np

from ramses_snapshot_units import physical_units
from zoom_paired_ages import pair, read_info


def inventory(root, box):
    paths = {m: (root/m/"info_00001.txt", root/m/"summary.json") for m in ("q", "l")}
    result = pair(paths)
    for model, (info, summary) in paths.items():
        header = read_info(info)
        data = json.loads(summary.read_text())
        row = result["models"][model]
        omega = 0.0493017 if model == "q" else 0.315
        np.testing.assert_allclose([header["omega_m"], header["H0"]], [omega, 67.36], rtol=1e-6)
        snapshot = info.with_name("data_00001.h5")
        with h5py.File(snapshot, "r") as stream:
            attrs = stream["header"].attrs
            width = attrs["boxlen_ini"].item()
            np.testing.assert_allclose(width, box, rtol=2e-6)
            np.testing.assert_allclose(
                [attrs[k].item() for k in ("aexp", "h0", "omega_m", "nstep_coarse")],
                [row["aexp"], header["H0"], header["omega_m"], row["step"]], rtol=1e-12)
        row["native_box_cmpc_h"] = width
        units = physical_units(snapshot, row["aexp"], width, header["H0"], header["omega_m"])
        if units.mass_msun is None or not info.is_file():
            raise ValueError("Missing mass scale from the native checkpoint")
        for key, field in (("box_gas_msun", "gas_mass_box"),
                           ("tracer_gas_msun", "tagged_mass_box"),
                           ("box_stellar_msun", "active_stellar_mass_code"),
                           ("box_stellar_birth_msun", "active_initial_stellar_mass_code")):
            row[key] = data[field] * units.mass_msun
            if not np.isfinite(row[key]) or row[key] < 0:
                raise ValueError(field)
        assert 0 < row["tracer_gas_msun"] <= row["box_gas_msun"]
        assert (row["stars"] > 0) == (row["box_stellar_birth_msun"] > 0)
    q, l = (result["models"][m] for m in ("q", "l"))
    result.update(redshift=1/q["aexp"] - 1, box_cmpc_h=box,
                  box_gas_q_over_l=q["box_gas_msun"]/l["box_gas_msun"],
                  tracer_gas_q_over_l=q["tracer_gas_msun"]/l["tracer_gas_msun"])
    return result


if __name__ == "__main__":
    sample = sys.argv[1]
    outputs = {}
    for directory in sys.argv[2:]:
        entry = inventory(Path(directory), 100 if sample=="control" else 25)
        if directory == "z39":
            for row in entry["models"].values():
                np.testing.assert_allclose(row["aexp"], .025, rtol=1e-11, atol=0)
        if outputs:
            assert entry["redshift"] < previous["redshift"]
            for m in ("q", "l"):
                assert entry["models"][m]["step"] > previous["models"][m]["step"]
        outputs[directory] = previous = entry
    if sample == "control":
        np.testing.assert_allclose(outputs["control"]["box_gas_q_over_l"], 1, rtol=1e-6)
    print(json.dumps(dict(sample=sample, outputs=outputs), indent=2, allow_nan=False))
