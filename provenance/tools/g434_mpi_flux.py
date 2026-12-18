"""Test exactly homogeneous gas and piecewise constant MPI sources."""
import json
from pathlib import Path
import shutil
import sys

import numpy as np
from check_qumond_cosmo_step import record, records


def load(case, ranks, epoch):
    path = Path(f"{case}_{ranks}")
    text = (path/"run.log").read_text()
    assert "Run completed" in text and "IC/namelist omega_b consistent" in text
    clocks = records(text,"RAR_QUMOND_EVOLVE_END_V1",5)
    assert len(clocks)==32
    np.testing.assert_allclose(clocks[:,3],.02,atol=1e-14,rtol=0)
    files = sorted(path.glob(f"composite_epoch_{epoch:05d}*_leaf.tsv"))
    assert len(files) == ranks
    parts = []
    for i,f in enumerate(files,1):
        if ranks>1:
            assert f"rank{i:05d}" in f.name
        x = np.loadtxt(f,ndmin=2)
        assert len(x) and x.shape[1]==13 and np.isfinite(x).all() and (x[:,6]>0).all()
        parts.append(x)
    raw = np.concatenate(parts)
    cells = raw[:,1:5]
    assert len(np.unique(cells,axis=0))==len(cells)
    assert set(cells[:,0])=={3,4,5}
    np.testing.assert_allclose(np.sum(raw[:,5]**3),1.,atol=1.e-14,rtol=0)
    return raw[np.lexsort(cells.T)],parts


def prepare():
    _,owners = load("constant",4,0)
    # Give each rank a different density and cancel the volume-weighted mean.
    vol = np.array([np.sum(x[:,5]**3) for x in owners])
    offsets = np.arange(4,dtype=float)
    offsets = (offsets-vol@offsets)*2**-20
    for case in ("split","qsplit"):
        for rank in (1,4):
            dest = Path(f"{case}_{rank}")
            shutil.copytree("qconstant" if case=="qsplit" else "constant",dest)
            for level in (3,4,5):
                n = 2**level
                values = np.zeros((n,n,n),dtype="<f4")
                for table,offset in zip(owners,offsets):
                    pts = table[table[:,1]==level,2:5]
                    values[tuple((pts*n).astype(int).T[::-1])] = offset
                path = dest/f"ic{level}/ic_deltab"
                head = path.read_bytes()[:56]
                path.write_bytes(head+b"".join(record(v.tobytes()) for v in values))


def verify(case):
    result = []
    initial = None
    for epoch in range(33):
        one,_ = load(case,1,epoch)
        four,parts = load(case,4,epoch)
        np.testing.assert_array_equal(one[:,1:6],four[:,1:6])
        w = one[:,5]**3
        if epoch==0:
            initial = one
            np.testing.assert_array_equal(one[:,6],four[:,6])
        else:
            np.testing.assert_array_equal(initial[:,1:6],one[:,1:6])
        for state in (one,four):
            np.testing.assert_allclose(w@(state[:,6]-initial[:,6]),0.,atol=1.e-13)
        np.testing.assert_allclose(one[:,6],four[:,6],rtol=0,atol=1.e-13)
        local = [float(np.ptp(x[:,6])) for x in parts]
        peak = np.max(abs(one[:,10:]))
        delta = np.max(abs(one[:,10:]-four[:,10:]))
        if epoch==0:
            if case.endswith("constant"):
                assert np.ptp(one[:,6])==0 and peak==delta==0
            else:
                assert peak>0 and np.ptp(one[:,6])>0
                assert (np.max(abs(one[:,9]))>0)==case.startswith("q")
                if case.endswith("split"):
                    assert max(local)==0
        if case.endswith("constant"):
            assert peak==delta==0 and np.ptp(four[:,6])==0
        else:
            assert delta <= 1e-6*peak
        result.append(dict(epoch=epoch,leaves=len(one),local_density_ranges=local,
                           global_density_range=float(np.ptp(one[:,6])),
                           max_density_gap=np.max(abs(one[:,6]-four[:,6])),
                           peak_force=peak,peak_force_gap=delta,
                           peak_phantom=np.max(abs(four[:,9]))))
    return dict(initial=result[0],final=result[-1],
                max_density_gap=max(item["max_density_gap"] for item in result),
                max_force_gap=max(item["peak_force_gap"] for item in result),
                max_relative_force_gap=max(item["peak_force_gap"]/item["peak_force"]
                                           if item["peak_force"] else 0 for item in result))


if sys.argv[1]=="prepare":
    prepare()
else:
    print(json.dumps({case:verify(case) for case in ("constant","qconstant","weak","qweak","split","qsplit")},
                     indent=2,allow_nan=False))
