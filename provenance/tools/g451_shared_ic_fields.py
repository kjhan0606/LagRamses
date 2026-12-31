"""Compare the two G451 realizations on the same traced level-12 cells."""
from concurrent.futures import ThreadPoolExecutor
import json
import math
from pathlib import Path
import struct
import sys

import numpy as np

from g451_grafic_cutoff import CDM, GAS, fields
from lcdm_g434_music_replay import FieldDifference
from zoom_target_grids import grids


LEVEL = 12
TRACE_LEVEL = 8
SIDE = 2 ** (LEVEL - TRACE_LEVEL)
MASK = "ic_pvar_00001"


def groups(model):
    return (GAS[:4], CDM) if model == "l" else (GAS[:1], GAS[1:4])


def windows(header, cells):
    nx, ny, nz, dx, x, y, z, *_ = struct.unpack("<3i9f", header)
    origin = np.array([x, y, z]) / dx
    np.testing.assert_allclose(origin, np.rint(origin), rtol=0, atol=.001)
    start = cells * SIDE - np.rint(origin).astype(int)
    if (start < 0).any() or (start + SIDE > (nx, ny, nz)).any():
        raise ValueError("A traced parent lies outside the level-12 field")
    return tuple((slice(z, z + SIDE), slice(y, y + SIDE), slice(x, x + SIDE))
                 for x, y, z in start)


def compare_group(names, directories, headers, blocks):
    arrays = []
    for directory, expected in zip(directories, headers, strict=True):
        header, data = fields(directory, names)
        if header != expected:
            raise ValueError(f"Inconsistent field coordinates in {directory}")
        arrays.append(data)
    result = {}
    for name in names:
        density = name == "ic_deltab"
        metric = FieldDifference()
        sum_left = sum_right = square_right = 0.
        for left, right in zip(*blocks, strict=True):
            a = arrays[0][name][left].ravel()
            b = arrays[1][name][right].ravel()
            if not (np.isfinite(a).all() and np.isfinite(b).all()):
                raise ValueError(f"Nonfinite traced field {name}")
            metric.add(a, b, density)
            sum_left += np.sum(a, dtype=np.float64)
            b64 = b.astype(np.float64)
            sum_right += b64.sum()
            square_right += np.dot(b64, b64)
        n = metric.cells
        variance_a = (metric.squared_reference - sum_left**2 / n) / n
        variance_b = (square_right - sum_right**2 / n) / n
        covariance = ((metric.squared_reference + square_right - metric.squared_difference) / 2
                      - sum_left * sum_right / n) / n
        if min(variance_a, variance_b) <= 0:
            raise ValueError(f"No traced fluctuations in {name}")
        result[name] = dict(**metric.report(density),
                            reference_mean=float(sum_left / n), candidate_mean=float(sum_right / n),
                            reference_rms_about_mean=math.sqrt(variance_a),
                            candidate_rms_about_mean=math.sqrt(variance_b),
                            pearson=float(covariance / math.sqrt(variance_a * variance_b)))
    return result


def compare(reference, candidate, model):
    directories = [p / model / "ics" / f"level_{LEVEL:03d}" for p in (reference, candidate)]
    left = np.loadtxt(reference / "points.txt")
    np.testing.assert_array_equal(left, np.loadtxt(candidate / "points.txt"))
    if left.shape != (2015, 3) or not np.all((left >= 0) & (left < 1)):
        raise ValueError("Unexpected G451 traced parent selection")
    shifts = [grids(p / model / "music.conf_log.txt", last=top)["shift"]
              for p, top in ((reference, 12), (candidate, 13))]
    if shifts[0] != shifts[1]:
        raise ValueError("The MUSIC shifts differ")
    cells = (np.floor(left * 256).astype(int) + shifts[0]) % 256
    if len(np.unique(cells, axis=0)) != len(cells):
        raise ValueError("Duplicated traced parent")
    cells = cells[np.lexsort((cells[:, 0], cells[:, 1], cells[:, 2]))]
    headers, masks = zip(*(fields(directory, (MASK,)) for directory in directories), strict=True)
    a, b = [struct.unpack("<3i9f", header) for header in headers]
    if a[3] != b[3] or a[7:] != b[7:]:
        raise ValueError("The two same-model fields use different cell widths, epochs or backgrounds")
    blocks = [windows(header, cells) for header in headers]
    for mask, region in zip(masks, blocks, strict=True):
        if any(not np.all(mask[MASK][block] == 1) for block in region):
            raise ValueError("Missing tracer support on a common G451 parent")
    first, second = groups(model)
    with ThreadPoolExecutor(max_workers=2) as executor:
        lhs = executor.submit(compare_group, first, directories, headers, blocks)
        rhs = executor.submit(compare_group, second, directories, headers, blocks)
        metrics = {**lhs.result(), **rhs.result()}
    return dict(model=model, reference=str(reference), candidate=str(candidate),
                redshift=round(1 / a[7] - 1, 5), compared_level=LEVEL,
                native_finest_levels=[12, 13], reference_shape_xyz=a[:3],
                candidate_shape_xyz=b[:3], translated_parent_cells=len(cells),
                cells_per_parent=SIDE**3, total_common_cells=len(cells)*SIDE**3,
                fields=metrics)


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] == "fields":
        first, second = groups(sys.argv[2])
        print(*sorted((MASK, *first, *second)), sep="\n")
    else:
        left, right, model = sys.argv[1:]
        if model not in ("l", "q"):
            raise ValueError("Expected ΛCDM or QUMOND")
        print(json.dumps(compare(Path(left), Path(right), model), indent=2, allow_nan=False))
