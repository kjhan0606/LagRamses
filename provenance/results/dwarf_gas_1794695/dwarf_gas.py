"""Evaluate the archived dwarf traces in the same z=99 Gaussian realization."""
import csv
import json
from pathlib import Path
import sys

import numpy as np
from scipy.fft import rfftn, irfftn

sys.path.insert(0, str(Path.cwd()))
from g973_ranks import translated, describe
from qumond_parent_spectra import spline

N = 512
DK = 2*np.pi/25
FIELDS = ("q_delta", "q_convergence", "l_delta", "l_convergence")


def spectra():
    # MUSIC writes noise in xyz order. Keep that order for the particle lattice.
    path = Path("parent/work/wnoise_0009.bin")
    assert path.stat().st_size == 12 + 8*N**3
    np.testing.assert_array_equal(np.fromfile(path, "<u4", 3), [N]*3)
    noise = np.memmap(path, dtype="<f8", mode="r", offset=12, shape=(N,)*3)
    coeff = rfftn(noise, norm="ortho", workers=1)
    freq = np.rint(np.fft.fftfreq(N)*N).astype(np.int32)
    h = N//2
    # Drop DC and the three Nyquist planes, as for the unigrid control.
    coeff[0, 0, 0] = 0
    coeff[h, :, :] = coeff[:, h, :] = coeff[:, :, h] = 0
    squared = freq[:, None, None]**2 + freq[None, :, None]**2 + freq[None, None, :h+1]**2
    k = DK*np.sqrt(np.arange(1, 3*h*h+1))
    norm = json.loads(Path("ref/normalization.json").read_text())
    np.testing.assert_allclose(norm["force_pnorm"], 2.1e-9*.6736**4*(.6736/.05)**(-.035)/(4*np.pi), rtol=1e-12, atol=0)
    power = np.sqrt(norm["force_pnorm"]*DK**3*k**norm["nspec"])
    for key, v in (("q", "velocity_factor_km_s_per_Mpc_h"), ("l", "lcdm_velocity_factor")):
        tf = np.loadtxt(Path("ref", key, "transfer_z99.dat"))
        assert tf.shape[1] == 13
        for label, col, scale in (("delta", 2, 1.), ("convergence", 11, norm[v])):
            transfer = np.r_[0., power*scale*spline(tf, col, k)]
            yield key+"_"+label, coeff*transfer[squared], squared


def synthesis(fk, n):
    fine = irfftn(fk, norm="forward", workers=1)
    assert np.isfinite(fine).all()
    assert abs(fine.mean()) < 1.e-12*fine.std()
    if n == 512:
        return fine
    assert n == 256
    return fine.reshape(n, 2, n, 2, n, 2).mean(axis=(1, 3, 5))


def traces(n):
    with open("screen.csv") as f:
        rows = list(csv.DictReader(f))
    assert len({r["group_id"] for r in rows}) == len(rows)
    if n == 256:
        assert len(rows) == 12
    patches = {}
    with np.load("trace/traces.npz") as archive:
        for r in rows:
            g = int(r["group_id"])
            fields = {k: r[k] for k in ("group_id", "ranks", "passes", "all_above_500", "cross_resolution", "status")}
            for m in (2, 4):
                prefix = f"g{g}_r{m}"
                if prefix+"_cell_xyz" not in archive:
                    assert m == 4 and r["passes"] == "False"
                    continue
                sites = archive[prefix+"_cell_xyz"].astype(int)
                ids = archive[prefix+"_ids"]
                assert sites.shape == (len(ids), 3) and np.all((sites >= 0) & (sites < n))
                assert len(np.unique(sites, axis=0)) == len(ids) > 0
                if n == 512:
                    x, y, z = sites.T
                    np.testing.assert_array_equal(1+x+n*(y+n*z), ids)
                if m == 2:
                    inner = ids
                else:
                    assert np.isin(inner, ids).all()
                patches[g, m] = (sites, dict(fields, aperture=m, cells=len(ids)))
    if n == 256:
        sites = patches[973, 4][0]
        reference = np.floor(np.loadtxt("points.txt")*256).astype(int)
        assert set(map(tuple, reference)) == set(map(tuple, sites))
    return patches


def sampled_percentile(data, sites, shifts, value):
    # Only used for fine forecasts. Reuse exactly the same translations for all fields.
    below = tied = 0
    n = len(data)
    for block in np.array_split(shifts, 128):
        moved = (sites[None, :, :] + block[:, None, :]) % n
        sample = data[tuple(np.moveaxis(moved, 2, 0))].mean(axis=1)
        below += np.count_nonzero(sample < value)
        tied += np.count_nonzero(sample == value)
    return 100*(below+.5*tied)/len(shifts)


def run(n):
    patches = traces(n)
    # No density or flow information enters the parent selection.
    shifts = np.random.default_rng(20261220).integers(0, n, size=(4096, 3))
    report = dict(parent=n, box_Mpc_h=25, redshift=99, fields={}, rows=len(patches))
    for name, fk, squared in spectra():
        data = synthesis(fk, n)
        # The first shell has only 26 wavevectors. Keep its contribution separate.
        lowest = np.zeros_like(fk)
        keep = squared < 4
        lowest[keep] = fk[keep]
        low = synthesis(lowest, n)
        del lowest, keep
        report["fields"][name] = dict(rms=data.std(), first_shell_rms=low.std(),
                                      residual_rms=(data-low).std())
        for (group, aperture), (sites, row) in patches.items():
            index = tuple(sites.T)
            avg = data[index].mean()
            row[name] = avg
            row[name+"_without_first"] = avg-low[index].mean()
            percentile = None
            if aperture == 4 and n == 256:
                mask = np.zeros_like(data)
                mask[index] = 1.
                window = rfftn(mask, workers=1).conj()/len(sites)
                percentile = describe(translated(data, sites, window))["percentile"]
            elif aperture == 4 and row["status"] == "forecast":
                percentile = sampled_percentile(data, sites, shifts, avg)
            row[name+"_pct"] = percentile
        del data, low
        print(name, report["fields"][name], flush=True)
    if n == 256:
        # A separate zoom calculation measured these quantities in the translated frame.
        actual = patches[973, 4][1]
        ranks = json.loads(Path("ranks.json").read_text())
        flow = json.loads(Path("weight.json").read_text())
        report["control"] = {}
        for key in ("q", "l"):
            contrast = ranks["deltab"][key]["trace"]
            convergence = flow[key]["trace_convergence_in_band_predicted"]
            report["control"][key] = dict(zoom_delta=contrast, predicted_l8_band_convergence=convergence,
                                          uniform_delta=actual[key+"_delta"],
                                          uniform_convergence=actual[key+"_convergence"])
            # Coarse velocity includes a different filter. Test orientation, not equality.
            assert actual[key+"_delta"]*contrast > 0 and actual[key+"_convergence"]*convergence > 0
    with open("measurements.csv", "x") as f:
        names = ["group_id","ranks","passes","all_above_500","cross_resolution","status","aperture","cells"]
        names += [k+s for k in FIELDS for s in ("", "_without_first", "_pct")]
        w = csv.DictWriter(f, fieldnames=names, lineterminator="\n")
        w.writeheader()
        w.writerows(row for _, row in patches.values())
    Path("summary.json").write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    run(int(sys.argv[1]))
