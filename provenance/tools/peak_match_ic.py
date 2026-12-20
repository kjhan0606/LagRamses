"""Measure peak abundance before evolving either gas field."""
import json
from pathlib import Path

import numpy as np
from scipy.io import FortranFile

from peak_z9_peaks import N, locate
from peak_match9 import compare, self_test


def initial(key):
    with FortranFile(key+"/ic8/ic_deltab", "r") as f:
        header = f.read_record(np.uint8)
        assert header.size == 48
        np.testing.assert_array_equal(header[:12].view("<i4"), [N]*3)
        dx, x, y, z, a, om, ol, h0, ob = header[12:].view("<f4").astype(float)
        matter = .315 if key == "l" else .0493017
        np.testing.assert_allclose([N*dx*.6736, x, y, z, a, om, ol, h0, ob],
                                   [100, 0, 0, 0, .01, matter, 1-matter, 67.36, .0493017], rtol=2.e-6)
        field = np.stack([f.read_reals("<f4").reshape(N,N) for _ in range(N)]).T.astype(float)
    ref = json.loads(Path(key,"summary.json").read_text())["initial"]
    np.testing.assert_allclose([field.min(), field.max(), field.std()],
                               [ref[k] for k in ("minimum","maximum","rms")], rtol=1.e-12)
    field -= field.mean()
    return field


def run():
    self_test()
    out, archive = {}, {}
    with np.load("early.npz") as f:
        shifts = f["shifts"]
        early = {k: f[k+"_xyz"] for k in ("q","l")}
    assert len(shifts) == 511
    fields = {k:initial(k) for k in early}
    rms = {k:float(x.std()) for k,x in fields.items()}
    out["rms"] = rms
    out["correlation"] = float(np.mean(fields["q"]*fields["l"])/(rms["q"]*rms["l"]))
    positions = {}
    for k, x in fields.items():
        assert 1+x.min()>0
        pts, peaks = locate(1+x)
        # Reduce the larger variance. Boosting the smaller field might
        # violate positivity for other inputs. Check the geometry directly.
        scaled = x*(min(rms.values())/rms[k])
        shifted, _ = locate(1+scaled)
        np.testing.assert_array_equal(pts, shifted)
        positions[k] = pts
        archive[k+"_xyz"], archive[k+"_peaks"] = pts, peaks
        out[k] = dict(count_z99=len(pts), count_z49=len(early[k]),
                      same_positions_at_common_rms=True,
                      maximum_aperture_contrast=float(peaks.max()-1))
    for name,a,b in (("initial",positions["q"],positions["l"]),
                     ("q_evolution",early["q"],positions["q"]),
                     ("l_evolution",early["l"],positions["l"])):
        out[name], _, _, archive[name] = compare(name,a,b,np.zeros(len(a),bool),
                                                  np.zeros(len(b),bool),shifts)
    np.savez_compressed("initial.npz",**archive)
    print(json.dumps(out,indent=2,allow_nan=False))


if __name__ == "__main__":
    run()
