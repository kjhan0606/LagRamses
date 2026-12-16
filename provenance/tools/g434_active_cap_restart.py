"""Check an actual new AMR level and the subsequent synchronized gas evolution."""

import json
import sys
from pathlib import Path

import h5py
import numpy as np

sys.path.insert(0, "tests")
from check_qumond_cosmo_step import records


def gas_state(file):
    levels = file["amr"]
    header = file["header"].attrs
    first = header["levelmin"].item()
    volume = 0.0
    mass = 0.0
    minimum_density = np.inf
    leaf_count = {}
    for name, amr in levels.items():
        level = int(name.removeprefix("level_"))
        if level < first:
            continue
        leaves = amr["son_flag"][:] == 0
        gas = file["hydro"][name]
        state = np.array([gas[f"uold_{i}"][:][leaves] for i in range(1, 6)])
        rho = state[0]
        if not np.isfinite(state).all() or np.any(rho <= 0):
            raise ValueError(f"Invalid conserved variables on {name}")
        internal = state[4] / rho - 0.5 * np.sum((state[1:4] / rho)**2, axis=0)
        if np.any(internal <= 0):
            raise ValueError(f"Nonpositive internal energy on {name}")
        count = int(leaves.sum())
        width_cubed = 8.0**(-level)
        volume += count * width_cubed
        mass += rho.sum() * width_cubed
        leaf_count[level] = count
        if count:
            minimum_density = min(minimum_density, float(rho.min()))
        for field in ("phi", "f_1", "f_2", "f_3"):
            if not np.isfinite(file["gravity"][name][field][:][leaves]).all():
                raise ValueError(f"Nonfinite gravity field on {name}")
    np.testing.assert_allclose(volume, 1, rtol=0, atol=1e-13)
    return dict(
        mass=float(mass), leaves=sum(leaf_count.values()), leaves_by_level=leaf_count,
        minimum_density=minimum_density,
    )


def main():
    with (
        h5py.File("continuous/output_00001/data_00001.h5") as checkpoint,
        h5py.File("resume/output_00002/data_00002.h5") as resumed,
    ):
        initial, final = gas_state(checkpoint), gas_state(resumed)
        headers = [file["header"].attrs for file in (checkpoint, resumed)]
        split, end = [h["nstep_coarse"].item() for h in headers]
        np.testing.assert_equal([h["nlevelmax"].item() for h in headers], [5, 6])
        if initial["leaves_by_level"].get(6) or not final["leaves_by_level"].get(6):
            raise ValueError("No new level-6 leaves survived at the checked endpoint")
        for file in (checkpoint, resumed):
            if file["particles"].attrs["npart_total"].item():
                raise ValueError("The fixture developed a physical particle source")
        for field in ("aexp", "qumond_proper_time"):
            before, after = [h[field].item() for h in headers]
            if not after > before:
                raise ValueError(f"Non-increasing {field}")
        np.testing.assert_equal(headers[-1]["qumond_source_generation"].item(), end)
    np.testing.assert_allclose(final["mass"], initial["mass"], rtol=1e-12, atol=0)
    log = Path("resume/run.log").read_text()
    regrids = records(log, "RAR_QUMOND_MPI_REGRID_V1", 4)
    ends = records(log, "RAR_QUMOND_EVOLVE_END_V1", 5)
    fields = records(log, "RAR_QUMOND_PUBLICATION_V1", 10)
    np.testing.assert_array_equal(ends[:, 0], np.arange(split, split + len(ends)))
    np.testing.assert_allclose(ends[:, 2] - ends[:, 1], ends[:, 3], rtol=0, atol=1e-12)
    if np.any(ends[:, 3] <= 0) or np.any(fields[:, 5:7] > 1e-9):
        raise ValueError("Invalid synchronized timestep or unconverged gravity")
    np.testing.assert_allclose(ends[:, 4], initial["mass"], rtol=1e-12, atol=0)
    regrids = regrids[(regrids[:, 0] >= split) & (regrids[:, 0] < end) & (regrids[:, 3] > regrids[:, 2])]
    if not any(np.any(ends[:, 0] > row[0]) and np.any(
        (fields[:, 0] > row[0]) & (fields[:, 2] >= row[3])
    ) for row in regrids):
        raise ValueError("No synchronized field solve and gas step followed the refinement")
    print(json.dumps(dict(
        split_step=int(split), output_step=int(end), initial=initial, final=final,
        growing_regrids=regrids.tolist(), completed_updates=ends[:, 0].astype(int).tolist(),
        max_poisson_residual=float(fields[:, 5:7].max()),
        relative_mass_change=final["mass"] / initial["mass"] - 1,
    ), indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
