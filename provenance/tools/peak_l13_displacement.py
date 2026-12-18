"""Measure raw z99 CDM displacement and CIC coverage of the L13 MUSIC mask."""
from pathlib import Path
import json
import struct
import sys

import numpy as np

from lcdm_g434_displaced import membership, targets
from lcdm_g434_trace_density import grid


def measure(root, reg):
    side = 8192
    folder = root/"zoom/ics/level_013"
    mask, origin = grid(folder/"ic_refmap", 99, 13)
    fields = []
    for axis in "xyz":
        field, start = grid(folder/("ic_posc"+axis), 99, 13)
        np.testing.assert_array_equal(origin, start)
        np.testing.assert_equal(field.shape, mask.shape)
        fields.append(field)
    with (root/"zoom/ics/level_008/ic_deltab").open("rb") as stream:
        header = struct.unpack("<i3i9fi", stream.read(56))
    box = 256*header[4]*header[11]/100
    np.testing.assert_allclose(box, 25, rtol=1e-6)
    center = side*np.asarray(reg["shifted_peak_box"])
    totals = np.zeros((4, 4), dtype=np.int64)
    first_miss = None
    peak = np.zeros(3)
    for z, layer in enumerate(mask):
        y, x = np.nonzero(layer)
        if not len(x):
            continue
        xyz = origin + np.column_stack((x, y, np.full_like(x, z)))
        r = np.linalg.norm(xyz+.5-center, axis=1)/32
        shell = np.minimum((r//2).astype(int), 3)
        raw = np.column_stack([f[z,y,x] for f in fields])
        target, shift = targets(xyz, raw, box, side)
        peak = np.maximum(peak, np.abs(shift).max(axis=0))
        inside, marked = membership(mask, origin, target, side)
        lower = np.floor(xyz+shift).astype(int)
        support = np.ones(len(x), dtype=bool)
        for corner in np.ndindex(2,2,2):
            support &= membership(mask, origin, lower+corner, side)[1]
        if np.any(~marked & support):
            raise ValueError("CIC support excludes the assigned centre")
        if not support.all():
            closest = float(r[~support].min())
            first_miss = closest if first_miss is None else min(first_miss, closest)
        for j, use in enumerate((np.ones_like(inside), ~inside, ~marked, ~support)):
            totals[:,j] += np.bincount(shell[use], minlength=4)
    np.testing.assert_equal(totals[:,0].sum(), reg["levels"]["13"]["marked_cells"])
    return dict(max_abs_xyz_cells=peak.tolist(), first_cic_miss_parent_cells=first_miss,
                rows=[dict(r_min_parent_cells=2*i, particles=int(n), outside_patch=int(o),
                           outside_mask=int(m), incomplete_cic=int(c)) for i,(n,o,m,c) in enumerate(totals)])


if __name__ == "__main__":
    q, l = map(Path,sys.argv[1:])
    print(json.dumps(measure(l,json.loads((q/"registration.json").read_text())),indent=2,allow_nan=False))
