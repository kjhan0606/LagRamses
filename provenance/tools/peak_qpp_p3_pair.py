"""Compare two epochs using only comoving L14 segments shared by all four grids."""
import json
from pathlib import Path
import sys

import numpy as np
from peak_calibrated_segment_compare import load
from peak_common_increment import measure
from peak_triple_increment import align_all


def read(root, name):
    return json.loads((root / (name + ".json")).read_text())


def compare(data, decay):
    # Require every address on a segment, including both endpoints, in all four masks.
    q0, l0, q1, l1, depth = align_all(data)
    assert 0 < decay <= 1
    out = {"cells": {k: int((depth >= k).sum()) for k in (1, 3, 6)}}
    for sep in (1, 4, 16):
        first = measure(q0, l0, depth, sep)
        last = measure(q1, l1, depth, sep)
        change = measure(q1 - decay*q0, l1 - decay*l0, depth, sep)
        # Form the difference fields before taking norms to avoid cancellation.
        overlap = measure(decay*(q0-l0), q1-l1, depth, sep, "final_difference")
        diff = measure((q1-l1) - decay*(q0-l0), q1-l1, depth, sep, "final_difference")
        out[sep] = {}
        for cut in first:
            a, b = overlap[cut], diff[cut]
            rows = [first[cut], last[cut], change[cut], a, b]
            assert all(r["pairs"] == a["pairs"] and abs(r["cosine"]) <= 1+1e-12 for r in rows)
            np.testing.assert_allclose(a["reference_rms"], b["reference_rms"], rtol=1e-12, atol=0)
            weights = [r["ratio"]*r["cosine"] for r in (a,b)]
            np.testing.assert_allclose(sum(weights), 1, rtol=0, atol=1e-9)
            out[sep][cut] = dict(initial=first[cut], final=last[cut], change=change[cut],
                                  final_difference_rms=a["reference_rms"],
                                  scaled_initial_projection=weights[0], change_projection=weights[1])
    return out


def test():
    # A negative contribution is allowed. Removing a pure translation leaves
    # an initial difference of 3*x and a final difference of x.
    data = []
    for i, slope in enumerate((5., 2., 4., 3.)):
        origin = np.array([i,0,0])
        x = np.indices((36,34,35),dtype=float) + origin[:,None,None,None]
        m = np.ones(x.shape[1:],bool)
        m[14,14,14] = False
        data.append((slope*x+7*i, m, origin))
    out = compare(data, .5)
    assert out["cells"][1] == 33*34*35-4
    for sep in (1, 4, 16):
        for r in out[sep].values():
            np.testing.assert_allclose([r["scaled_initial_projection"],r["change_projection"],
                                        r["final_difference_rms"],r["change"]["ratio"]],
                                       [1.5,-.5,sep,.75],rtol=1e-12,atol=0)
    return {"shifted_origins": True, "signed_projection": True, "four_masks": True}


def run(q, l, start="1"):
    assert start in ("1", "2")
    first = int(start)
    times = [.01007596192292711, .011699877790578905, .01387312356273937]
    epochs = times[first-1:first+1]
    for name, epoch in zip(("initial_stellar","stellar"), epochs):
        a,b = (read(d,name) for d in (q,l))
        assert (a["model"],b["model"]) == ("q","l")
        for key in ("shared_count","shared_digest","primordial_count","primordial_digest"):
            assert a[key] == b[key]
        np.testing.assert_allclose([a["epoch"],b["epoch"]],epoch,rtol=1e-11,atol=0)
    assert read(q,"stellar")["step"] == 160*first
    assert read(q,"initial_stellar")["step"] == (8 if first == 1 else 160)
    assert read(q,"site") == read(l,"site") and read(q,"site")["site"]=="q_PP"
    result = dict(a=epochs, redshift=[1/a-1 for a in epochs],
                  scope="Fixed comoving segments at equal scale factors. The velocity change includes advection and pressure. The projections are signed and do not identify a gravity law.")
    for field,units,scale in (("gravity","m/s^2",1.),("velocity","km/s",epochs[0]/epochs[1])):
        data, meta = [], []
        for number, epoch in enumerate(epochs,first):
            for branch,d in (("q",q),("l",l)):
                path = d/f"output_{number:05d}"/f"data_{number:05d}.h5"
                grids, record = load(branch,path,field,epoch)
                data.append(grids)
                meta.append(record)
        dx = np.array([r["dx_kpc"]/r["aexp"] for r in meta])
        np.testing.assert_allclose(dx,dx[0],rtol=1e-8,atol=0)
        result[field] = dict(units=units, initial_multiplier=scale, grids=meta,
                             stats=compare(data,scale))
        del data,grids
    for s in (1,4,16):
        for cut in ("1","3","6"):
            assert len({result[f]["stats"][s][cut]["initial"]["pairs"] for f in ("gravity","velocity")}) == 1
    return result


if __name__ == "__main__":
    assert len(sys.argv) in (1,3,4)
    print(json.dumps(test() if len(sys.argv)==1 else run(*map(Path,sys.argv[1:3]),*sys.argv[3:]), indent=2, allow_nan=False))
