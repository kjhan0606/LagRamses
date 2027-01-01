"""Verify the archived ring medians and weighted fractions without opening a snapshot."""
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
CASES = {"fields_at_peak_l": ((0, 0), (1, 0)),
         "fields_at_peak_q": ((0, 1), (1, 1)),
         "peaks_in_field_l": ((0, 0), (0, 1)),
         "peaks_in_field_q": ((1, 0), (1, 1))}


def verify_pair(f, a, b, ok, weights):
    sign_a, sign_b = np.sign(a), np.sign(b)
    fixed = (np.ptp(sign_a, axis=1) == 0) & (np.ptp(sign_b, axis=1) == 0)
    first, second = sign_a[:, 0], sign_b[:, 0]
    bins = dict(in_in=(first == 1) & (second == 1),
                in_out=(first == 1) & (second == -1),
                out_in=(first == -1) & (second == 1),
                out_out=(first == -1) & (second == -1),
                zero=first * second == 0)
    actual = [weights @ (~ok), weights @ (ok & ~fixed)]
    recorded = [f["unresolved"], f["offset_sensitive"]]
    for key, use in [("all_resolved", ok), ("same_sign_at_both_offsets", ok & fixed)]:
        for name, mask in bins.items():
            actual.append(weights @ (use & mask))
            recorded.append(f[key][name])
    np.testing.assert_allclose(recorded, actual, rtol=0., atol=3.e-14)
    opposite = first * second < 0
    return [weights @ (ok & opposite), weights @ (ok & fixed & opposite), *actual[:2]]


def verify(stage, epoch):
    with np.load(HERE / stage / "samples.npz", allow_pickle=False) as data:
        values = data["acceleration_m_s2"]
        ok = data["resolved"]
        w = data["weights"]
        axes = data["normals"]
        assert values.shape == (2, 2, 3, 722, 3) and ok.shape == values.shape[:-1]
        assert np.isfinite(values).all() and ok.dtype == bool
        np.testing.assert_array_equal(data["radii_kpc"], [8, 12, 16])
        np.testing.assert_array_equal(w[:2], [0., 0.])
        np.testing.assert_allclose(np.linalg.norm(axes, axis=1), 1., atol=1.e-12)
        assert (axes[2:, 2] > 0).all() and (w[2:] > 0).all()
        assert len(epoch["rings"]) == 3
        for i, row in enumerate(epoch["rings"]):
            radius = row["radius_proper_kpc"]
            assert radius == data["radii_kpc"][i]
            np.testing.assert_array_equal(row["spin_medians_m_s2"], values[:, :, i, :2])
            np.testing.assert_array_equal(row["spin_resolved"], ok[:, :, i, :2])
            np.testing.assert_array_equal(row["max_leaf_kpc"],
                                          data["widest_leaf_kpc"][:, :, i].max(axis=-1))
            for order, cut in [(12, slice(2, 146)), (24, slice(146, 722))]:
                weights = w[cut]
                np.testing.assert_allclose(weights.sum(), 1., atol=1.e-14, rtol=0.)
                np.testing.assert_allclose((axes[cut].T * weights) @ axes[cut],
                                           np.eye(3) / 3, atol=1.e-14, rtol=0.)
                for case, (a, b) in CASES.items():
                    x, y = a + (i, cut), b + (i, cut)
                    out = verify_pair(row[str(order)][case], values[x], values[y],
                                      ok[x] & ok[y], weights)
                    print(stage, radius, order**2, case, *(f"{v:.8f}" for v in out), sep="\t")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    epochs = json.loads((HERE / "planes.json").read_text())
    print("stage\tkpc\tplanes\tcomparison\topposite\tstable_opposite\tunresolved\toffset_sensitive")
    for label in ("step621", "z39"):
        verify(label, epochs[label])
