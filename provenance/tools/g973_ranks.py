"""Rank the same initial gas region in the two periodic level-8 fields."""
import json
from pathlib import Path
import sys

import numpy as np
from scipy.fft import irfftn, rfftn

sys.path.insert(0, str(Path.cwd()))
from lcdm_g434_trace_density import grid


def translated(field, sites, window):
    # Positive translation adds the same cell offset to every member of the trace.
    sample = irfftn(rfftn(field)*window, s=field.shape)
    n = len(field)
    assert np.isfinite(sample).all()
    for offset in ([0, 0, 0], [1, -7, 4], [-21, 12, 85]):
        direct = field[tuple(((sites+offset) % n).T)].mean()
        np.testing.assert_allclose(sample[tuple(offset)], direct, rtol=2e-12, atol=1e-13)
    np.testing.assert_allclose(sample.mean(), field.mean(), rtol=0, atol=1e-13)
    return sample


def describe(sample):
    x = float(sample[0, 0, 0])
    lower = int(np.count_nonzero(sample < x))
    tied = int(np.count_nonzero(sample == x))
    return dict(trace=x, mean=sample.mean(), rms_about_mean=sample.std(),
                percentile=100*(lower+.5*tied)/sample.size, equal=tied)


def main():
    n = 256
    xyz = np.floor(np.loadtxt("points.txt")*n).astype(int)
    sites = ((xyz+[-56, 91, 34]) % n)[:, ::-1]
    mask = np.zeros((n, n, n))
    mask[tuple(sites.T)] = 1
    assert len(sites) == mask.sum() == 989
    window = rfftn(mask).conj()/len(sites)
    out = dict(translations=n**3, trace_cells=len(sites), level=8, z=99)
    for name in ("deltab", "minus_div_v_km_s_per_Mpc_h"):
        samples = {}
        for key, om in (("q", .0493017), ("l", .315)):
            def get(field):
                v, start = grid(Path(key)/"ics/level_008"/("ic_"+field), 99, 8, omega_m=om)
                assert v.shape == mask.shape and not start.any() and np.isfinite(v).all()
                return v.astype(float)

            if name == "deltab":
                data = get("deltab")
            else:
                # Diagnostic of the stored peculiar velocities on a common comoving mesh.
                data = np.zeros_like(mask)
                for axis, suffix in enumerate("zyx"):
                    velocity = get("velb"+suffix)
                    data += (np.roll(velocity, 1, axis)-np.roll(velocity, -1, axis))/(2*25/n)
            samples[key] = translated(data, sites, window)
        q, l = samples.values()
        out[name] = {key: describe(arr) for key, arr in samples.items()}
        out[name]["spatial_correlation"] = ((q*l).mean()-q.mean()*l.mean())/(q.std()*l.std())
    Path("ranks.json").write_text(json.dumps(out, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
