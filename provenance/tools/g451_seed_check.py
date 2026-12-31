"""Validate the parent phases, gas fields and realized refinement of a candidate zoom pair."""
from contextlib import ExitStack
import csv
import json
from pathlib import Path
import re
import struct
import sys

import numpy as np
from lcdm_g434_enclosing import compare_noise
from lcdm_g434_music_replay import open_field, read_plane
from zoom_target_grids import grids


def check_normalization(log, precision):
    # The z=99 velocity conversion uses the floating-point type of the writer.
    # Both values come from the paired G451 run with the same transfer table.
    velocity = {"double": 241.91568174695, "single": 241.915688485}[precision]
    for key, expected in (("pnorm", 3.02318319258e-11), ("vfact", velocity)):
        actual, = re.findall(rf"cosmology/{key}\s*=\s*(\S+)", log)
        np.testing.assert_allclose(float(actual), expected, rtol=1.e-9, atol=0)


def count_fully_refined_parents(mask, offset, cells, level):
    """Count traced cells whose entire finest-level block lies in the mask."""
    width = 2**(level-8)
    starts = cells*width - offset
    covered = np.all((starts >= 0) & (starts+width <= np.array(mask.shape[::-1])), axis=1)
    count = 0
    for x, y, z in starts[covered]:
        children = mask[z:z+width, y:y+width, x:x+width]
        count += int(np.all(children == 1))
    return count


def check(model, target="g451", noise_precision="double"):
    root = Path(model)
    log = (root/"music.conf_log.txt").read_text()
    assert f"Code was compiled for {noise_precision} precision." in log
    expected = json.loads(Path("regions.json").read_text())[target]
    finest = expected["poisson"][-1][0]
    geo = grids(root/"music.conf_log.txt", last=finest)
    assert json.loads(json.dumps(geo))==expected
    assert "Input transfer table covers the nonzero Fourier modes" in log
    if model=="l":
        archived = Path("/gpfs/kjhan/RAR_QUMOND/initial_conditions/lcdm_g434_enclosing_z99_1746560")
        phase = compare_noise(root/"wnoise_0008.bin",np.array(geo["shift"]),
                              archived/"g434/wnoise_0008.bin",np.array([-50,119,10]),
                              candidate_precision=noise_precision)
        Path("phase.json").write_text(json.dumps(phase,indent=2))
        assert phase["agrees_to_roundoff"]
    else:
        assert not re.search(r"Storing white noise field|Generating random numbers",log)
        for lev in range(8, finest+1):
            assert log.count(f"Loading white noise from file 'wnoise_{lev:04d}.bin'")==2
        check_normalization(log, noise_precision)
    if target == "g451" and not Path("targets.csv").exists():
        expected_cells = 2015  # Historic G451 run directories predate the staged catalogue.
    else:
        with Path("targets.csv").open() as stream:
            entry, = (row for row in csv.DictReader(stream) if f"g{row['group']}" == target)
        assert entry["engineering_shortlist"] == "True"
        expected_cells = int(entry["traced"])
    points = np.loadtxt("points.txt")
    assert points.shape == (expected_cells, 3)
    assert np.all((points >= 0) & (points < 1))
    cells = (np.floor(points*256).astype(int)+geo["shift"])%256
    assert len(np.unique(cells, axis=0)) == len(cells)
    rows = []
    for lev,_,dims in geo["poisson"]:
        folder=root/f"ics/level_{lev:03}"
        names={"ic_refmap","ic_deltab","ic_pvar_00001",*("ic_velb"+c for c in "xyz")}
        if model=="l":
            names.update(prefix+c for prefix in ("ic_posc","ic_velc") for c in "xyz")
        assert {p.name for p in folder.iterdir()}==names
        with ExitStack() as stack:
            streams={}
            for name in sorted(names):
                stream,h,shape=open_field(stack,folder/name)
                assert tuple(shape)==tuple(dims)
                if streams:
                    assert h==header
                header=h
                streams[name]=stream
            nx,ny,nz=shape
            _,_,_,dx,*values=struct.unpack("<3i9f",header)
            offset=np.rint(np.array(values[:3])/dx).astype(int)
            np.testing.assert_allclose(np.array(values[:3])/dx,offset,rtol=0,atol=.001)
            om=.315 if model=="l" else .0493017
            np.testing.assert_allclose(values[3:],[.01,om,1-om,67.36,.0493017],rtol=1.e-6)
            reference=None
            if model=="q":
                reference,lh,_=open_field(stack,Path("l")/f"ics/level_{lev:03}/ic_refmap")
                assert header[:32]==lh[:32]
            marked=0
            low=np.inf
            for _ in range(nz):
                plane={k:read_plane(s,nx*ny,folder/k) for k,s in streams.items()}
                mask=plane["ic_refmap"]
                assert np.all((mask==1)|(mask==0))
                np.testing.assert_array_equal(mask,plane["ic_pvar_00001"])
                if reference is not None:
                    np.testing.assert_array_equal(mask,read_plane(reference,nx*ny,"lcdm mask"))
                low=min(low,float(plane["ic_deltab"].min()))
                marked+=int(mask.sum(dtype=np.float64))
            assert low > -1. and marked>0
            row=dict(level=lev,shape=shape,marked=marked,min_delta=low)
            if lev == finest:
                path=folder/"ic_refmap"
                buffer=np.memmap(path,mode="r",dtype="u1")
                mask=np.ndarray((nz,ny,nx),dtype="<f4",buffer=buffer,offset=60,strides=(4*nx*ny+8,4*nx,4))
                row["fully_refined_trace_cells"] = count_fully_refined_parents(mask, offset, cells, lev)
                assert row["fully_refined_trace_cells"]==len(cells)
            rows.append(row)
    return rows


if __name__=="__main__":
    print(json.dumps(check(*sys.argv[1:]),indent=2))
