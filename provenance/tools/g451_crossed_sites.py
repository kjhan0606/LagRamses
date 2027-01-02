"""Cross two epochs and two peak locations at fixed proper radius and plane in G451."""
from concurrent.futures import ProcessPoolExecutor
import json
import multiprocessing
from pathlib import Path

import numpy as np

from g451_plane_scan import MODELS, ORDERS, RADII, classify, normals, read_field

EPOCHS = ("z39", "z29")


def contrast(x, ok, w):
    """Epoch x peak epoch x model x plane x ray rule. Positive is inward."""
    if (x.shape != (2, 2, 2, len(w), 3) or ok.shape != x.shape[:-1]
            or not np.isfinite(x).all() or ok.dtype != bool or w.shape != (len(w),)
            or not (w > 0).all()):
        raise ValueError("Invalid common-plane measurements")
    np.testing.assert_allclose(w.sum(), 1., rtol=0., atol=1.e-14)
    signs = {f"{a}_at_{b}": classify(x[i, j], ok[i, j], w)
             for i, a in enumerate(EPOCHS) for j, b in enumerate(EPOCHS)}
    # Pair differences before averaging. Both paths use identical angular support.
    valid = ok.all(axis=(0, 1, 2))
    result = dict(signs=signs, common_solid_angle=float(w @ valid))
    if not valid.any():
        return dict(result, mean_m_s2=None)
    d = x[:, :, 0] - x[:, :, 1]
    early, late = d
    epoch = .5*((late[0]-early[0]) + (late[1]-early[1]))
    shift = .5*((early[1]-early[0]) + (late[1]-late[0]))
    change = late[1]-early[0]
    interaction = (late[1]-late[0]) - (early[1]-early[0])
    np.testing.assert_allclose(change, epoch+shift, atol=1.e-14*np.max(abs(d)), rtol=1.e-13)
    terms = dict(total=change, epoch=epoch, location=shift, interaction=interaction,
                 old_at_old=early[0], old_at_new=early[1], new_at_old=late[0], new_at_new=late[1])
    weights = w[valid]/w[valid].sum()
    result["mean_m_s2"] = {key: (weights @ value[valid]).tolist() for key, value in terms.items()}
    result["location_larger_all_rules"] = float(w @ (valid & (abs(shift) > abs(epoch)).all(axis=-1)))
    result["epoch_larger_all_rules"] = float(w @ (valid & (abs(shift) < abs(epoch)).all(axis=-1)))
    return result


def frame(stage):
    folder = Path(stage)
    name, left, right = (folder/"snapshots.txt").read_text().split()
    report = json.loads((folder/"report.json").read_text())
    if (stage != name or report["stage"] != stage or report["scope"] != "pair"
            or (stage == "z29" and report["preceding_stage"] != "z39")):
        raise ValueError("Wrong paired report")
    state = report["models"]
    rings = json.loads((folder/"measurements.json").read_text())["centre_rings"]
    peaks, spins, reference = [], [], []
    for m in MODELS:
        loc = state[m]["peaks"]["tag"]["xyz_box"]
        f = rings[m]["profiles"][rings[m]["selections"]["tag"]]
        np.testing.assert_array_equal(f["xyz_box"], loc)
        np.testing.assert_allclose(state[m]["aexp"], 1./(1+int(stage[1:])), rtol=1.e-11, atol=0.)
        peaks.append(loc)
        spins.append(f["j_kpc_kms"])
        ring, = [r for r in f["rings"] if r["r_kpc"] == 8.]
        reference.append(ring["inward_m_s2"])
    return state, [left, right], peaks, spins, reference


def measure(frames):
    centres = np.array([f[2] for f in frames])
    rules = [normals(n) for n in ORDERS]
    axes = np.vstack([frames[0][3], frames[1][3], *[a for a, w in rules]])
    weights = np.concatenate([np.zeros(4), *[w for a, w in rules]])
    with ProcessPoolExecutor(2, mp_context=multiprocessing.get_context("spawn")) as pool:
        jobs = [pool.submit(read_field, path, m, state[m], centres.reshape(4, 3), axes)
                for state, paths, *_ in frames for m, path in zip(MODELS, paths)]
        raw = [j.result() for j in jobs]
    # Time, field, site epoch, site model, radius, orientation, [azimuth rule].
    v, ok, width = [np.array([[c[k] for c in field] for field in raw]).reshape(
        (2, 2, 2, 2, 3, len(weights)) + ((3,) if k == 0 else ())) for k in range(3)]
    unit = axes/np.linalg.norm(axes, axis=1)[:, None]
    with np.load("original.npz", allow_pickle=False) as prior:
        keep = np.r_[0, 1, 4:len(weights)]
        np.testing.assert_array_equal(prior["centres"], centres[0])
        np.testing.assert_array_equal(prior["radii_kpc"], RADII)
        np.testing.assert_allclose(prior["normals"], unit[keep], atol=1.e-14, rtol=0.)
        np.testing.assert_allclose(prior["weights"], weights[keep], atol=1.e-14, rtol=0.)
        for name, data in (("acceleration_m_s2", v), ("resolved", ok), ("widest_leaf_kpc", width)):
            actual = np.take(data[0, :, 0], keep, axis=3)
            if name == "acceleration_m_s2":
                np.testing.assert_array_equal(np.sign(prior[name]), np.sign(actual))
                np.testing.assert_allclose(prior[name], actual, rtol=1.e-10, atol=1.e-26)
            else:
                np.testing.assert_array_equal(prior[name], actual)
    for i, f in enumerate(frames):
        for m in range(2):
            np.testing.assert_allclose(v[i, m, i, m, 0, i*2+m, 1], f[4][m], rtol=1.e-10, atol=1.e-26)
    np.savez_compressed("crossed.npz", acceleration_m_s2=v, resolved=ok, widest_leaf_kpc=width,
                        centres=centres, radii_kpc=RADII, normals=unit, weights=weights)
    rows = []
    for j, m in enumerate(MODELS):
        for k, radius in enumerate(RADII):
            start = 4
            for order in ORDERS:
                cut = slice(start, start+order**2)
                x = v[:, :, :, j, k, cut].swapaxes(1, 2)
                valid = ok[:, :, :, j, k, cut].swapaxes(1, 2)
                rows.append(dict(site=m, radius_kpc=float(radius), planes=order**2,
                                 **contrast(x, valid, weights[cut])))
                start = cut.stop
    return rows


def main():
    frames = [frame(stage) for stage in EPOCHS]
    scales = [s[m]["box_kpc"]/s[m]["aexp"] for s, *_ in frames for m in MODELS]
    np.testing.assert_allclose(scales, scales[0], rtol=1.e-11, atol=0.)
    census = {stage: {m: {k: state[m][k] for k in ("births", "active_stars", "sinks")}
                      for m in MODELS} for stage, (state, *_) in zip(EPOCHS, frames)}
    if any(count for pair in census.values() for pop in pair.values() for count in pop.values()):
        return dict(status="outside_starless_sample", census=census)
    dx = (np.array(frames[1][2]) - frames[0][2] + .5) % 1. - .5
    return dict(status="measured", census=census, rows=measure(frames),
                shift_comoving_kpc=dict(zip(MODELS, (np.linalg.norm(dx, axis=1)*scales[0]).tolist())))


if __name__ == "__main__":
    print(json.dumps(main(), indent=2, allow_nan=False))
