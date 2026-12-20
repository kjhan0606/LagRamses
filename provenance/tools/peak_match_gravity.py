"""Separate the effects of gravity and long waves on baryonic peak selection."""
import json
from pathlib import Path

import numpy as np
from scipy.io import FortranFile

from peak_z9_peaks import locate, N, sphere
from peak_z9_flow import read_mesh
from peak_match9 import EARLY, compare, self_test


def measure(rho, key, output, archive):
    pts, high = locate(rho)
    x = sphere(2)
    assert len(x) == 33
    i = ((pts[:,None,:]+x)%N).transpose(2,0,1)
    np.testing.assert_allclose(rho[tuple(i)].mean(1),high,atol=1.e-14,rtol=0)
    output[key] = dict(peaks=len(pts), rms=float(rho.std()),
                       maximum_aperture_contrast=float(high[0]-1),
                       median_aperture_contrast=float(np.median(high)-1))
    archive[key] = pts
    archive[key+"_contrast"] = high-1


def main():
    self_test()
    archive, output = {}, {}
    with np.load("early.npz") as data:
        shifts = data["shifts"]
        early = data["q_xyz"]
    for tag in ("full","cut"):
        with FortranFile(tag+"_q/ic8/ic_deltab","r") as f:
            header = f.read_record(np.uint8)
            assert header.size == 48
            np.testing.assert_array_equal(header[:12].view("<i4"), [N]*3)
            field = np.stack([f.read_reals("<f4").reshape(N,N) for _ in range(N)]).T.astype(float)
        assert np.isfinite(field).all() and field.min() > -1
        measure((1+field)/(1+field.mean()),tag+"_ic",output,archive)
        del field
        for branch in ("q","n"):
            key = tag+"_"+branch
            ref = json.loads(Path(key,"summary.json").read_text())
            assert ref["stars"] == ref["sinks"] == 0 and ref["steps"] == 621
            rho, meta = read_mesh(key,EARLY)
            measure(rho[...,0],key,output,archive)
            del rho
    np.testing.assert_array_equal(early,archive["full_q"])
    assert len(archive["full_ic"]) == 9
    for first,second in (("full_q","full_n"), ("cut_q","cut_n"), ("full_q","cut_q"),
                         ("full_n","cut_n"), ("full_n","full_ic"), ("cut_n","cut_ic"),
                         ("cut_q","cut_ic")):
        key = first+"_vs_"+second
        a,b = archive[first],archive[second]
        output[key], _, _, archive[key] = compare(key,a,b,np.zeros(len(a),bool),
                                                   np.zeros(len(b),bool),shifts)
    np.savez_compressed("positions.npz",**archive)
    print(json.dumps(output,indent=2,allow_nan=False))


if __name__ == "__main__":
    main()
