"""Replay two published point lists, then test the 512^3 exporter on lifted cells."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from shutil import copyfile

import numpy as np

from lcdm_photometric_zoom_points import export
from rar_dwarf_ids import decode

ref = Path(__file__).resolve().parents[1]/"results/lcdm_photometric_zoom_1578501"
with TemporaryDirectory(dir=".") as tmp:
    run = Path(tmp)
    for name in ("summary.json","center_sensitivity.json","candidate_traces.npz"):
        copyfile(ref/name, run/name)
    export(run)
    for name in ("shortlist.csv","points_g434.txt","points_g451.txt"):
        assert (ref/name).read_bytes() == (run/name).read_bytes(), name
    print("Byte-identical 256^3 shortlist and both original point files")
    run = run/"lifted"
    run.mkdir()
    copyfile(ref/"center_sensitivity.json",run/"center_sensitivity.json")
    trace = json.loads((ref/"summary.json").read_text())
    trace["parent_IC_grid"] = [512]*3
    (run/"summary.json").write_text(json.dumps(trace))
    arrays = {}
    with np.load(ref/"candidate_traces.npz") as old:
        for name in old.files:
            if not name.endswith("_cell_xyz"):
                continue
            cells = 2*old[name].astype(np.int64)+[1,0,1]
            ids = 1+cells@np.array([1,512,512**2])
            arrays[name.replace("_cell_xyz","_ids")] = ids
            arrays[name] = np.column_stack(decode(ids,512)).astype(np.uint16)
            np.testing.assert_array_equal(arrays[name],cells)
    np.savez(run/"candidate_traces.npz",**arrays)
    export(run)
    for gid in (434,451):
        cells = arrays[f"g{gid}_r3_cell_xyz"]
        assert cells.max() > 255
        points = np.loadtxt(run/f"points_g{gid}.txt")
        np.testing.assert_array_equal(points,(cells+.5)/512)
        print(gid,len(cells),int(cells.max()))
    for bad in (np.array([0]), np.array([512**3+1]),np.array([1.5])):
        try:
            decode(bad,512)
        except ValueError:
            continue
        raise AssertionError("Invalid ID accepted")
    print("512^3 synthetic lattice round trip and invalid ID rejection passed")
