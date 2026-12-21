"""Mark one common spherical region of the two parent ICs. No source terms."""
import hashlib
import json
from pathlib import Path
import re
import sys

import numpy as np
from scipy.io import FortranFile

N = 256
branch, action, *options = sys.argv[1:]
assert options in ([], ["24"])
radius = int(options[0]) if options else 12
assert not options or (action == "prepare" and branch == "q")
assert branch in ("q", "l")


def prepare():
    supply = json.loads(Path("supply.json").read_text())
    region, = [s for s in supply["centres"] if s["rank"] == 2]
    assert region["xyz"] == [15, 226, 88]
    x = np.arange(N)
    squared = [((x-u+N//2) % N-N//2)**2 for u in region["xyz"]]
    mask = squared[0][:, None, None]+squared[1][None, :, None]+squared[2][None, None, :] <= radius**2
    from math import isqrt
    expected_cells = sum(2*isqrt(radius**2-i*i-j*j)+1
                         for i in range(-radius, radius+1)
                         for j in range(-isqrt(radius**2-i*i), isqrt(radius**2-i*i)+1))
    assert mask.sum() == expected_cells and (radius != 12 or expected_cells == 7153)
    assert not Path("ic8/ic_pvar_00013").exists()
    mass = 0.
    with FortranFile("ic8/ic_deltab", "r") as source, FortranFile("ic8/ic_pvar_00013", "w") as target:
        header = source.read_record(np.uint8)
        assert header.size == 48
        np.testing.assert_array_equal(header[:12].view("<i4"), [N]*3)
        dx, a, b, c, ai, om, ol, h0, ob = header[12:].view("<f4").astype(float)
        expected = .0493017 if branch == "q" else .315
        np.testing.assert_allclose([N*dx*.6736, a, b, c, ai, om, ol, h0, ob],
                                   [100, 0, 0, 0, .01, expected, 1-expected, 67.36, .0493017], rtol=2e-6)
        target.write_record(header)
        for k in range(N):
            v = source.read_reals("<f4").reshape(N, N).astype(float)
            assert np.isfinite(v).all() and v.min() > -1
            plane = np.ascontiguousarray(mask[:, :, k].T, dtype="<f4")
            mass += ((1+v)*plane).sum()
            target.write_record(plane)
    with FortranFile("ic8/ic_pvar_00013", "r") as check:
        np.testing.assert_array_equal(check.read_record(np.uint8), header)
        for k in range(N):
            np.testing.assert_array_equal(check.read_reals("<f4").reshape(N,N).T, mask[:,:,k])
    return dict(branch=branch, centre=region["xyz"], radius=radius, count=int(mask.sum()),
                mask_sha256=hashlib.sha256(mask.tobytes()).hexdigest(), slot=18,
                predicted_mass=mass*ob/om/N**3, mean_density=mass/mask.sum())


def inventory(path):
    log = Path(path).read_text()
    assert "Run completed" in log and "nvar= 18" in log
    parts = re.split(r"RAR_GLOBAL_INVENTORY_V1\s*(\w+)\s+", log)
    rows = np.array([list(map(float, block.split()[:33])) for block in parts[2::2]])
    assert rows.shape[1] == 33 and np.isfinite(rows).all() and (rows[:,2]==18).all()
    return parts[1::2], rows


def audit():
    receipt = json.loads(Path("origin.json").read_text())
    assert receipt["branch"] == branch
    expected = receipt["predicted_mass"]
    assert "Reading file ic8/ic_pvar_00013" in Path("rank_0.log").read_text()
    phases, now = inventory("rank_0.log")
    stages, ref = inventory("reference/rank_0.log")
    assert phases == stages and len(stages) == 8 and np.all(ref[:,20]==0)
    delta = np.abs(now-ref)
    np.testing.assert_array_equal(now[:,0], np.repeat(np.arange(2),4))
    # Slot 18 is a density, not a fraction, in the global integral.
    np.testing.assert_allclose(now[:,20], expected, rtol=3e-6, atol=0)
    np.testing.assert_allclose(now[:,20], now[0,20], rtol=1e-10, atol=0)
    keep = np.arange(33)!=20
    np.testing.assert_allclose(now[:,keep], ref[:,keep], rtol=1e-10, atol=1e-18)
    report = dict(receipt=receipt, measured_mass=now[-1,20],
                  max_mass_drift=np.max(abs(now[:,20]/now[0,20]-1)),
                  max_initial_error=np.max(abs(now[:,20]/expected-1)),
                  max_energy_change=np.max(delta[:,7]/ref[:,7]),
                  max_gas_mass_change=np.max(delta[:,3]), steps=2, epoch=now[-1,1])
    if branch == "q":
        new = json.loads(Path("transport.json").read_text())
        old = json.loads(Path("reference/transport.json").read_text())
        np.testing.assert_allclose(new["final_rms_force"], old["final_rms_force"], rtol=1e-10, atol=0)
        report["force_rms_change"] = new["final_rms_force"]/old["final_rms_force"]-1
    return report


assert action in ("prepare", "audit")
print(json.dumps(prepare() if action=="prepare" else audit(), indent=2, allow_nan=False))
