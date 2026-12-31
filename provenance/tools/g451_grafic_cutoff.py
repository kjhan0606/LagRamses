"""Make a level-12 view of a level-13 GRAFIC hierarchy."""
from contextlib import ExitStack
import json
import math
from pathlib import Path
import struct
import sys

import numpy as np

from lcdm_g434_music_replay import open_field


FIRST, LAST = 8, 12
GAS = ("ic_deltab", "ic_velbx", "ic_velby", "ic_velbz", "ic_pvar_00001")
CDM = tuple(f"ic_{name}c{axis}" for name in ("pos", "vel") for axis in "xyz")


def fields(directory, names):
    with ExitStack() as stack:
        header = None
        result = {}
        for name in names:
            path = directory / name
            _, current, shape = open_field(stack, path)
            if header is None:
                header = current
            if current != header:
                raise ValueError(f"Inconsistent GRAFIC header in {path}")
            nx, ny, nz = shape
            buffer = np.memmap(path, mode="r", dtype="u1")
            result[name] = np.ndarray((nz, ny, nx), dtype="<f4", buffer=buffer, offset=60,
                                      strides=(4 * nx * ny + 8, 4 * nx, 4))
    return header, result


def zero_refinement_mask(source, target):
    with source.open("rb") as stream:
        record = stream.read(56)
    nx, ny, nz = struct.unpack("<3i", record[4:16])
    if record[:4] != record[-4:] or record[:4] != struct.pack("<I", 48):
        raise ValueError(f"Invalid GRAFIC header in {source}")
    length = 4 * nx * ny
    marker = struct.pack("<I", length)
    with target.open("xb") as stream:
        stream.write(record)
        for _ in range(nz):
            stream.write(marker)
            stream.seek(length, 1)
            stream.write(marker)
    _, result = fields(target.parent, (target.name,))
    if record[4:-4] != fields(source.parent, (source.name,))[0] or result[target.name].any():
        raise ValueError("Invalid terminal refinement map")
    return target.stat().st_size


def stage(source, output, model):
    required = (*GAS, "ic_refmap", *(CDM if model == "l" else ()))
    output.mkdir()
    entries = []
    for level in range(FIRST, LAST + 1):
        original = (source / f"level_{level:03d}").resolve(strict=True)
        if any(not (original / name).is_file() for name in required):
            raise ValueError(f"Missing {model} IC file at level {level}")
        link = (output / f"ic{level}").absolute()
        if len(str(link)) > 80 or "'" in str(link):
            raise ValueError("Path cannot be represented by the RAMSES initfile field")
        entries.append(f"  initfile({level - FIRST + 1})='{link}'")
        if level == LAST:
            link.mkdir()
            for name in required:
                if name != "ic_refmap":
                    (link / name).symlink_to((original / name).resolve(strict=True))
            mask_bytes = zero_refinement_mask(original / "ic_refmap", link / "ic_refmap")
        else:
            link.symlink_to(original, target_is_directory=True)
        if any(not (link / name).samefile(original / name)
               for name in required if level < LAST or name != "ic_refmap"):
            raise ValueError("A shared initial field changed during staging")
    (output / "init_params.nml").write_text(
        "&INIT_PARAMS\n  filetype='grafic'\n" + "\n".join(entries) + "\n/\n")
    return dict(view=str(output.absolute()), first_level=FIRST, last_level=LAST,
                terminal_refmap_logical_bytes=mask_bytes)


def restrict_oct(field, ny, nx):
    return field.reshape(2, ny, 2, nx, 2).mean(axis=(0, 2, 4), dtype=np.float64)


def compare(source):
    names = ("ic_refmap", *GAS[:4])
    hc, coarse = fields(source / f"level_{LAST:03d}", names)
    hf, fine = fields(source / f"level_{LAST + 1:03d}", names)
    c, f = (struct.unpack("<3i9f", header) for header in (hc, hf))
    if c[7:] != f[7:] or not math.isclose(c[3], 2 * f[3], rel_tol=1.e-7):
        raise ValueError("Incompatible epoch, cosmology or cell widths")
    origins = []
    for grid in (c, f):
        offset = np.array(grid[4:7]) / grid[3]
        np.testing.assert_allclose(offset, np.rint(offset), rtol=0, atol=.001)
        origins.append(np.rint(offset).astype(int)[::-1])
    oc, of = origins
    if (of % 2).any() or any(n % 2 for n in f[:3]):
        raise ValueError("Fine data do not span complete parent cells")
    extent = np.array(f[:3][::-1]) // 2
    start = of // 2 - oc
    if (start < 0).any() or (start + extent > c[:3][::-1]).any():
        raise ValueError("Fine rectangle falls outside its parent")
    z0, y0, x0 = start
    nz, ny, nx = extent
    xy = (slice(y0, y0 + ny), slice(x0, x0 + nx))
    n = partial = 0
    coarse_mass = fine_mass = delta_sq = error_sq = 0.0
    mom_sq = np.zeros(3)
    mom_error_sq = np.zeros(3)
    for z in range(nz):
        children = slice(2 * z, 2 * z + 2)
        parent = (z0 + z, *xy)
        coarse_mask = coarse["ic_refmap"][parent]
        fine_mask = fine["ic_refmap"][children]
        if np.any((coarse_mask != 0) & (coarse_mask != 1)) or np.any((fine_mask != 0) & (fine_mask != 1)):
            raise ValueError("Refinement masks must be binary")
        marked = restrict_oct(fine_mask, ny, nx)
        selected = (coarse_mask == 1) & (marked == 1)
        partial += int(np.count_nonzero((coarse_mask == 1) & (marked > 0) & (marked < 1)))
        if not selected.any():
            continue
        n += int(selected.sum())
        dc = np.asarray(coarse["ic_deltab"][parent], dtype=np.float64)[selected]
        rho = np.asarray(fine["ic_deltab"][children], dtype=np.float64) + 1
        if not np.isfinite(rho).all() or (rho <= 0).any() or not np.isfinite(dc).all() or (dc <= -1).any():
            raise ValueError("Invalid gas density in the initial comparison")
        rho_f = restrict_oct(rho, ny, nx)[selected]
        rho_c = 1 + dc
        coarse_mass += rho_c.sum()
        fine_mass += rho_f.sum()
        delta_sq += np.dot(dc, dc)
        error = rho_f - rho_c
        error_sq += np.dot(error, error)
        for i, axis in enumerate("xyz"):
            name = f"ic_velb{axis}"
            cm = rho_c * coarse[name][parent][selected]
            fm = restrict_oct(rho * fine[name][children], ny, nx)[selected]
            mom_sq[i] += np.dot(cm, cm)
            dm = fm - cm
            mom_error_sq[i] += np.dot(dm, dm)
    if not n or not delta_sq or (mom_sq <= 0).any():
        raise ValueError("Missing shared refined region or nonzero gas fields")
    return dict(common_marked_complete_parents=n, partially_marked_parents=partial,
                fine_minus_coarse_gas_mass_fraction=float(fine_mass / coarse_mass - 1),
                density_contrast_absolute_rms=float(math.sqrt(error_sq / n)),
                density_contrast_relative_l2=float(math.sqrt(error_sq / delta_sq)),
                momentum_relative_l2=np.sqrt(mom_error_sq / mom_sq).tolist())


if __name__ == "__main__":
    assert __debug__
    paths = [Path(value).resolve(strict=True) for value in sys.argv[1:]]
    assert len(paths) == 2
    output = {}
    for model, tree in zip(("l", "q"), paths, strict=True):
        measured = compare(tree)
        output[model] = dict(source=str(tree), comparison=measured, **stage(tree, Path(model), model))
    print(json.dumps(output, indent=2, allow_nan=False))
