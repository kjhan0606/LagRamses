"""Compare the same parent gas field across two AMR resolutions."""
import argparse
import json
from pathlib import Path

import numpy as np

from check_grafic_zoom_reader import HEADER, record
from check_qumond_cosmo_step import read_epoch
from check_qumond_parent_step import BOX, FIELDS, H0, OMEGA, lowpass, namelist, read
from qumond_parent_force import blocks, interface_residual, spectral_gap, spectral_newtonian


def prepare(archive, coarse=5, shift_x_quarter=False):
    norm = json.loads(Path("normalization.json").read_text())
    branch = norm["qumond_baryon_only_gr"]
    amplitude = np.sqrt(norm["reference"]["force_pnorm"] / branch["music_pnorm"])
    for level in (coarse, coarse + 1):
        Path(f"ic{level}").mkdir()
    for field in (*FIELDS, "refmap"):
        if field != "refmap":
            scale = amplitude if field == "deltab" else amplitude * branch["vfact_scale"]
            filtered = lowpass(read(archive / f"ic_{field}", 256))
        for level in (coarse, coarse + 1):
            n = 2**level
            if field == "refmap":
                values = np.zeros((n, n, n))
                if level == coarse:
                    values[3*n//8:5*n//8, 3*n//8:5*n//8, 3*n//8:5*n//8] = 1
                    if shift_x_quarter:
                        values = np.roll(values, n//4, axis=2)
            else:
                values = blocks(filtered, n) * scale
            path = Path(f"ic{level}/ic_{field}")
            with path.open("xb") as stream:
                stream.write(record(HEADER.pack(n, n, n, BOX/n, 0, 0, 0, .02, OMEGA, 1-OMEGA, H0, OMEGA)))
                for plane in values.astype("<f4"):
                    stream.write(record(plane.tobytes()))
            np.testing.assert_array_equal(read(path, n), values.astype("<f4"))
    for case in ("newtonian", "qumond"):
        Path(case).mkdir()
        text = namelist(case).replace("initfile(1)='../ic4'", f"initfile(1)='../ic{coarse}'")
        text = text.replace("initfile(2)='../ic5'", f"initfile(2)='../ic{coarse + 1}'")
        text = text.replace("levelmin=4", f"levelmin={coarse}").replace("levelmax=5", f"levelmax={coarse + 1}")
        text = text.replace("nstepmax=2", "nstepmax=1")
        if coarse >= 6:
            text = text.replace("ngridtot=15000", "ngridtot=100000")
        Path(case, "effective.nml").write_text(text)
        print(Path(case, "effective.nml").resolve())


def faces(leaves):
    levels = np.unique(leaves[:, 1]).astype(int)
    if len(levels) != 2 or levels[1] != levels[0] + 1:
        raise ValueError("Expected adjacent AMR levels")
    size = 2**levels[1]
    owner = np.full((size,)*3, -1, dtype=int)
    for level in levels:
        ids = np.flatnonzero(leaves[:, 1] == level)
        coords = leaves[ids, 2:5] * 2**level
        base = np.floor(coords).astype(int)
        np.testing.assert_array_equal(coords, base + .5)
        width = size // 2**level
        for offset in np.ndindex((width,)*3):
            owner[tuple((width*base + offset).T)] = ids
    expected = (size*leaves[:, 5])**3
    if np.any(owner < 0):
        raise ValueError("Incomplete coverage")
    np.testing.assert_array_equal(np.bincount(owner.ravel()), expected)
    fine = leaves[owner, 1] == levels[1]
    groups = []
    for axis in range(3):
        for sign in (-1, 1):
            neighbor = np.roll(owner, sign, axis)
            hit = fine & (leaves[neighbor, 1] == levels[0])
            normal = np.tile(sign*np.eye(3, dtype=int)[axis], (hit.sum(), 1))
            groups.append(np.column_stack((neighbor[hit], owner[hit], normal)))
    rows = np.vstack(groups)
    return rows[:, 0], rows[:, 1], rows[:, 2:]


def sample(cube, leaves):
    result = np.empty((len(leaves), 3))
    for level in np.unique(leaves[:, 1]).astype(int):
        selected = leaves[:, 1] == level
        indices = (leaves[selected, 4:1:-1] * 2**level).astype(int)
        result[selected] = blocks(cube, 2**level)[tuple(indices.T)]
    return result


def measure(newton_path, qumond_path, archive, max_reference=128):
    n_epoch, _, n_coeff, newton = read_epoch(newton_path)
    q_epoch, _, q_coeff, qumond = read_epoch(qumond_path)
    np.testing.assert_array_equal(newton[:, :8], qumond[:, :8])
    np.testing.assert_allclose(n_epoch, q_epoch, atol=0, rtol=0)
    np.testing.assert_allclose(n_coeff[0], q_coeff[0], atol=0, rtol=0)
    norm = json.loads(Path("normalization.json").read_text())
    amplitude = np.sqrt(norm["reference"]["force_pnorm"] / norm["qumond_baryon_only_gr"]["music_pnorm"])
    delta = lowpass(read(archive / "ic_deltab", 256))
    for level in np.unique(newton[:, 1]).astype(int):
        n = 2**level
        np.testing.assert_allclose(blocks(delta, n)*amplitude, read(Path(f"ic{level}/ic_deltab"), n),
                                   rtol=1.e-7, atol=1.e-14)
    density = (1 + delta*amplitude) * OMEGA / float(np.float32(OMEGA))
    fields = spectral_newtonian(density, q_coeff[0], extra_sizes=tuple(m for m in (64, 128, 256) if m <= max_reference))
    indices = faces(newton)
    native = {"newtonian": newton[:, 10:13], "qumond": qumond[:, 10:13]}
    native["gap"] = native["qumond"] - native["newtonian"]
    result = {}
    previous = None
    for size in (max_reference//2, max_reference):
        for level in np.unique(newton[:, 1]).astype(int):
            if 2**level > size:
                raise ValueError("Reference smaller than AMR leaves")
        reference_n = np.empty_like(native["newtonian"])
        for level in np.unique(newton[:, 1]).astype(int):
            mask = newton[:, 1] == level
            grid = 2**level
            xyz = (newton[mask, 4:1:-1] * grid).astype(int)
            reference_n[mask] = fields[grid]["average"][tuple(xyz.T)]
        increment = sample(spectral_gap(fields[size]["center"], q_coeff[1]), newton)
        reference = {"newtonian": reference_n, "gap": increment, "qumond": reference_n + increment}
        values = {key: interface_residual(indices, native[key], reference[key]) for key in reference}
        if previous is not None:
            values["reference_change"] = interface_residual(indices, previous["qumond"], reference["qumond"])
        result[str(size)] = values
        previous = reference
    return {"aexp": q_epoch, "level_counts": {str(level): int(sum(newton[:, 1] == level))
                                               for level in np.unique(newton[:, 1]).astype(int)},
            "interface": result,
            "scope": "Fixed AMR and same filtered gas seed. Spectral sampling is an approximate reference."}


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("action", choices=("prepare", "measure"))
    parser.add_argument("archive", type=Path)
    parser.add_argument("--coarse", type=int, choices=(5, 6), default=5)
    parser.add_argument("--shift-x-quarter", action="store_true")
    parser.add_argument("--max-reference", type=int, choices=(128, 256), default=128)
    parser.add_argument("--newton", type=Path)
    parser.add_argument("--qumond", type=Path)
    args = parser.parse_args()
    if args.action == "prepare":
        prepare(args.archive, args.coarse, args.shift_x_quarter)
    else:
        print(json.dumps(measure(args.newton, args.qumond, args.archive, args.max_reference), indent=2, allow_nan=False))
