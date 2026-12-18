"""Project the matched gas response onto the full cosmology contrast."""
import json
from pathlib import Path
import numpy as np

norm = np.linalg.norm


def project(g, t):
    # t = (Q-N) + (N-L). Neither term is assumed orthogonal to the other.
    fraction = np.vdot(g, t) / np.vdot(t, t)
    ratio = norm(g) / norm(t)
    cosine = fraction / ratio
    perpendicular = norm(g - fraction*t) / norm(t)
    np.testing.assert_allclose(fraction**2 + perpendicular**2, ratio**2, rtol=1e-12, atol=0)
    return dict(signed_projection=fraction, response_over_total=ratio,
                cosine=cosine, perpendicular_over_total=perpendicular)


def compare(pair):
    (gc, tc), (gf, tf) = pair
    return dict(L13=project(gc, tc), L14=project(gf, tf),
                total_shift_over_response=norm(tc-tf)/norm(gf),
                response_shift_over_response=norm(gc-gf)/norm(gf),
                response_rms=norm(gf)/np.sqrt(len(gf)), total_rms=norm(tf)/np.sqrt(len(tf)))


def main():
    early = Path("early").is_dir()
    paths = {b: Path("early" if early else b) for b in "qnl"}
    info = {b: json.loads((p/"summary.json").read_text()) for b, p in paths.items()}
    data = {}
    for b, p in paths.items():
        with np.load(p/"vectors.npz", allow_pickle=False) as src:
            data[b] = dict(src)
        assert info[b]["outer_pc"] == 1458
        assert data[b]["centres"].shape == (343, 3)
        np.testing.assert_array_equal(data[b]["centres"], data["q"]["centres"])
        np.testing.assert_allclose(info[b]["epoch"], info["q"]["epoch"], rtol=1e-10, atol=0)
    epoch = info["q"]["epoch"]
    np.testing.assert_allclose(epoch, .01007596192292711 if early else .01169987779057891, rtol=1e-10, atol=0)
    rows = {}
    for r in ("365", "729", "1000"):
        pair = []
        for level in ("13", "14"):
            q, n, l = [data[b][b+level+"_"+r] for b in "qnl"]
            for b, v in zip("qnl", (q, n, l)):
                assert v.shape == (343, 3) and np.isfinite(v).all()
                np.testing.assert_allclose(norm(v)/np.sqrt(len(v)), info[b]["inner_pc"][r][b]["rms"+level],
                                           rtol=1e-12, atol=0)
            pair.append((q-n, q-l))
        centred = [(g-g.mean(0), t-t.mean(0)) for g, t in pair]
        rows[r] = dict(full=compare(pair), centred=compare(centred))
    return dict(epoch=epoch, units="m/s^2", inner_pc=rows)


if __name__ == "__main__":
    t = np.array([1., 0.])
    probe = project(np.array([-3., 4.]), t)
    np.testing.assert_allclose([probe["signed_projection"], probe["perpendicular_over_total"],
                                probe["response_over_total"]], [-3., 4., 5.])
    print(json.dumps(main(), indent=2, allow_nan=False))
