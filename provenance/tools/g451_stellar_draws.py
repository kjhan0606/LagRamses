"""Compare fixed-state native stellar draws with a second calculation of every low-mean event."""
import hashlib
import json
import math
from pathlib import Path

import numpy as np

OCTS, PERIOD = 64, 4096
TRIALS = ((0.0001, 2*PERIOD), (0.04, 2*PERIOD), (12., 128), (0.04, 128))


def cells():
    # Oct in the cube, then bit in the byte returned by sub2_star_formation.
    axes = []
    for axis, start in enumerate((524288, 262144, 131072)):
        base = (np.arange(OCTS) // 4**axis) % 4
        child = (np.arange(8) >> axis) & 1
        axes.append((start + 2*base[:, None] + child).reshape(-1))
    return np.array(axes, dtype=np.uint64)


def uniform(geometry, steps, stream):
    """Independent word arithmetic, using native unsigned products with no 16-bit split."""
    x, y, z = geometry
    t = np.asarray(steps, dtype=np.uint64)[:, None]
    if stream == "legacy":
        space = (2654435761*x + 340573321*y + 4290933*z) & 0xffffff
        time = (1103515245*t + 12345*20) & 4095
        packed = ((((space+time) & 4095)*4096 + time) << 24) + space
    elif stream == "philox":
        k1, k2 = 20, 0x52415231
        for _ in range(10):
            p, q = 0xD2511F53*x, 0xCD9E8D57*z
            x, y, z, t = ((q >> 32) ^ y ^ k1, q & 0xffffffff, (p >> 32) ^ t ^ k2, p & 0xffffffff)
            k1 = (k1+0x9E3779B9) & 0xffffffff
            k2 = (k2+0xBB67AE85) & 0xffffffff
        packed = ((x << 16) | (y >> 16)) | 1
    else:
        raise ValueError(stream)
    return packed.astype(float) / 2**48


def read(path):
    data = []
    with path.open("rb") as handle:
        for mean, n in TRIALS:
            kept, lost = np.fromfile(handle, "<i4", 2)
            encoded = np.fromfile(handle, np.uint8, OCTS*n)
            flags = np.unpackbits((encoded ^ 128).reshape(n, OCTS), axis=1, bitorder="little")
            if kept != flags.sum() or lost < 0:
                raise ValueError("Flag and mass accounting differ")
            data.append((flags, int(lost)))
        if handle.read(1):
            raise ValueError("Unexpected bytes after last draw")
    return data


def measure(flags, mean):
    n = flags.shape[1]
    p = -math.expm1(-mean)
    first, second = flags[:PERIOD], flags[PERIOD:]
    count = int(flags.sum())
    counts = flags.sum(axis=0)
    # Restore physical ordering before comparing face neighbours.
    xyz = cells()
    cube = flags[:, np.argsort(xyz[0]*64 + xyz[1]*8 + xyz[2])].reshape(2*PERIOD, 8, 8, 8)
    neighbours = [int((cube.take(range(7), axis=j) & cube.take(range(1, 8), axis=j)).sum())
                  for j in (1, 2, 3)]
    return dict(poisson_mean=mean, cells=n, steps=2*PERIOD, accepted=count,
                reference_expected_accepted=p*flags.size,
                never=int(np.count_nonzero(counts == 0)),
                reference_expected_never=n*math.exp(-2*PERIOD*mean),
                step4096_disagreements=int(np.count_nonzero(first != second)),
                reference_expected_disagreements=2*p*(1-p)*first.size,
                simultaneous_face_neighbour_pairs_xyz=neighbours,
                reference_expected_pairs_per_axis=2*PERIOD*7*64*p*p)


def analyse(stream, files):
    digests = {name: hashlib.sha256(path.read_bytes()).hexdigest() for name, path in files.items()}
    if len(set(digests.values())) != 1:
        raise ValueError("Native draw pattern or capped losses changed with model or MPI ranks")
    data = read(next(iter(files.values())))
    xyz = cells()
    for start in range(0, 2*PERIOD, 128):
        u = uniform(xyz, np.arange(start+1, start+129), stream)
        for j in (0, 1):
            np.testing.assert_array_equal(data[j][0][start:start+128], u >= math.exp(-TRIALS[j][0]))
    measured = [measure(data[i][0], TRIALS[i][0]) for i in (0, 1)]
    for row in measured:
        if (row["step4096_disagreements"] == 0) != (stream == "legacy"):
            raise ValueError("Wrong repeat pattern")
    if data[3][0].any() or data[3][1] <= 0 or data[2][1] <= 0:
        raise ValueError("Gas cap control failed")
    return dict(sha256=digests, low_mean=measured, rejected_events=[item[1] for item in data],
                gaussian_branch_accepted=int(data[2][0].sum()), insufficient_mass_accepted=int(data[3][0].sum()))


if __name__ == "__main__":
    result = {}
    for version in ("legacy", "philox"):
        inputs = {f"{m}{n}": Path(f"{m}_{version}_{n}.bin") for m in ("l", "q") for n in (1,2)}
        result[version] = analyse(version, inputs)
    Path("draws.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
