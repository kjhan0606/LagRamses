"""Register paired diagnostic zooms to the frozen 100 Mpc/h catalogue."""
import csv
import json
import sys
from configparser import ConfigParser
from pathlib import Path

import numpy as np

from qumond_peak_zoom_registration import FIELDS, cube, shift, white

parent = Path("parent")
with open("pilot.tsv") as stream:
    pilots = {row["sample_signs"]: row for row in csv.DictReader(stream, delimiter="\t")}
assert len(pilots) == 6
site = sys.argv[2]
row = pilots[site]
centre = np.array([float(row["%s_box" % c]) for c in "xyz"])
idx = np.array([int(row["i"+c]) for c in "xyz"])
np.testing.assert_array_equal(centre, (idx+.5)/256)
last = int(sys.argv[3]) if len(sys.argv) == 4 else 10
assert last in (10, 13, 14)
radius = 3 if last == 14 else 6
if sys.argv[1] == "prepare":
    for model in "ql":
        cfg = ConfigParser(interpolation=None)
        cfg.optionxform = str
        with (parent/model/"work/music.conf").open() as f:
            cfg.read_file(f)
        cfg["setup"].update(levelmax=str(last), region_ellipsoid_center=", ".join(map(str, centre)))
        for i, a in enumerate(np.eye(3)*(256/radius)**2):
            cfg["setup"][f"region_ellipsoid_matrix[{i}]"] = ", ".join(map(str, a))
        cfg["random"].update(restart="no")
        cfg["random"]["seed[8]"] = "../../parent/wnoise_0008.bin"
        # All sites share the unshifted parent. Distinct patches must not replay
        # identical short waves in local coordinates. Keep l_PP reproducible.
        patch = ("l_PP", "l_MP", "q_MM", "q_MP", "q_PM", "q_PP").index(site)
        for level in range(9, last+1):
            cfg["random"][f"seed[{level}]"] = str(20261104 + 10*patch + level-9)
        for level in range(last+1, 14):
            del cfg["random"][f"seed[{level}]"]
        if last == 14:
            # Preserve the L13 transfer prescription and centre. Only the
            # patch radius, maximum level and additional seed may change.
            old = ConfigParser(interpolation=None)
            old.optionxform = str
            with Path("previous",model,"work/music.conf").open() as stream:
                old.read_file(stream)
            assert old["setup"]["levelmax"] == "13"
            for i in range(3):
                key = f"region_ellipsoid_matrix[{i}]"
                np.testing.assert_allclose(np.fromstring(cfg["setup"][key],sep=","),
                                           4*np.fromstring(old["setup"][key],sep=","),rtol=0,atol=0)
                old["setup"][key] = cfg["setup"][key]
            old["setup"]["levelmax"] = "14"
            old["random"]["seed[14]"] = str(20261109 + 10*patch)
            assert old == cfg
        with Path(model, "work/music.conf").open("x") as f:
            cfg.write(f)
    sys.exit(0)

assert sys.argv[1] == "verify"
translation = shift(Path("q/music.log"))
np.testing.assert_array_equal(translation, shift(Path("l/music.log")))
target = (centre+translation/256) % 1
np.testing.assert_array_equal(white(Path("q/work/wnoise_0008.bin")),
                              np.roll(white(parent/"wnoise_0008.bin"), translation, axis=(0,1,2)))
report = dict(site=site, original_xyz=idx.tolist(), shift_xyz=translation.tolist(),
              shifted_box=target.tolist(), radius_parent_cells=radius, levels={})
for level in range(8, last+1):
    layer = f"ics/level_{level:03d}"
    entry = {}
    for model, om in (("q", .0493017), ("l", .315)):
        root = Path(model)/layer
        mask, h = cube(root/"ic_refmap")
        np.testing.assert_allclose(h[7:], [.01,om,1-om,67.36,.0493017], rtol=2e-6, atol=0)
        np.testing.assert_allclose(h[3], 100/.6736/2**level, rtol=2e-6, atol=0)
        assert np.isin(mask, [0,1]).all()
        if model == "q":
            geometry = h[:7]
            qmask = mask
            # A parent cell centre lies on finer cell faces. Require all adjacent children.
            origin = np.asarray(h[4:7])/h[3]
            np.testing.assert_allclose(origin, np.rint(origin), rtol=0, atol=1e-3)
            local = target*2**level - np.rint(origin)
            for offset in np.indices((2,2,2)).reshape(3,-1).T:
                ix = np.floor(local + (offset-.5)*.5).astype(int)
                assert (ix>=0).all() and (ix<mask.shape[::-1]).all() and mask[tuple(ix[::-1])] == 1
            entry.update(shape=list(h[:3]), marked=int(mask.sum(dtype=np.int64)), local_xyz=local.tolist())
            if level == 14:
                # Every subcell of the registered R=2 parent voxels, plus
                # one stencil layer in all directions, must be marked.
                n = 2**(level-8)
                lower = local-n/2
                np.testing.assert_array_equal(lower,lower.astype(int))
                offsets = np.indices((5,)*3).reshape(3,-1).T-2
                offsets = offsets[(offsets**2).sum(axis=1)<=4]
                assert len(offsets)==33
                for off in offsets:
                    start = lower.astype(int)+off*n
                    assert (start>=1).all() and (start+n<mask.shape[::-1]).all()
                    subset = mask.T[tuple(slice(j-1,j+n+1) for j in start)]
                    assert subset.shape==(n+2,)*3 and np.all(subset==1)
                entry["inner_cells"] = len(offsets)*n**3
                entry["stencil_layers_checked"] = 1
        else:
            assert h[:7] == geometry
            np.testing.assert_array_equal(mask, qmask)
        names = list(FIELDS)
        if model == "l":
            names += ["ic_"+p+c for p in ("posc","velc") for c in "xyz"]
        else:
            assert not list(root.glob("ic_*c?"))
        measures = {}
        for name in names:
            values, header = cube(root/name)
            assert header == h and np.isfinite(values).all()
            if name == "ic_deltab":
                assert values.min()>-1
            measures[name] = dict(min=float(values.min()), max=float(values.max()))
            if level == 8:
                initial, ref = cube(parent/model/layer/name)
                assert ref == h
                expected = np.roll(initial, translation[::-1], axis=(0,1,2)).astype(float)
                relative = float(np.linalg.norm(values-expected)/np.linalg.norm(expected))
                measures[name]["relative_rms"] = relative
                print(model, name, relative, file=sys.stderr, flush=True)
        entry[model] = measures
    report["levels"][level] = entry
print(json.dumps(report, indent=2, allow_nan=False))
