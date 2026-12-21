"""Synthesize common long waves at actual L12 gas cell centres in each z=99 zoom."""
import csv
import gzip
import json
from pathlib import Path

import numpy as np
from scipy.fft import fftn

from lcdm_g434_trace_density import grid, traced
from qumond_parent_spectra import spline
from zoom_inner_spin import selections, angle

N = 256
DX = 25000 / (.6736 * 100 * 4096)
STEP = 2 * np.pi / 25
CUTS = (1, 2, 3, 4, 16, 64)  # squared integer wavenumber
norm = np.linalg.norm


def coeffs(seed, branch, white):
    log = (seed / branch / "music.conf_log.txt").read_text().splitlines()
    def param(name):
        line, = [row for row in log if "cosmology/"+name+" =" in row]
        return float(line.split("=")[-1])
    p, ns, factor = map(param, ("pnorm", "nspec", "vfact"))
    np.testing.assert_allclose([p, ns, factor],
        [3.02318319258e-11, .965, 561.248552588 if branch == "l" else 241.915681768],
        rtol=1e-10, atol=0)
    conf = (seed / branch / "music.conf").read_text().splitlines()
    filename, = [r.split("=")[1].strip() for r in conf if r.startswith("transfer_file =")]
    table = np.loadtxt(filename)
    ref = json.loads(Path("normalization.json").read_text())
    f = ref["factors"][branch]["H_km_s_Mpc"] / (100 * ref["h"])
    assert ref["redshift"] == 99 and ref["nspec"] == ns and ref["h"] == .6736
    print(seed.name, branch, "vfact", factor, "reference", f,
          "reference velocity scale", f/factor*np.sqrt(ref["force_pnorm"]/p), flush=True)
    m = np.arange(-8, 9)
    vec = np.stack(np.meshgrid(m, m, m, indexing="ij"), axis=-1)
    sq = (vec**2).sum(axis=-1)
    use = (sq > 0) & (sq <= max(CUTS))
    k = STEP*np.sqrt(sq[use])
    t = spline(table, 11, k)
    amp = white[use]*np.sqrt(p*STEP**3*k**ns)
    c = np.zeros(vec.shape, complex)
    c[use] = (1j*factor*amp*t/k**2)[:, None]*STEP*vec[use]
    np.testing.assert_allclose(c, c[::-1, ::-1, ::-1].conj(), rtol=1e-11, atol=1e-15)
    return [c[8-h:9+h, 8-h:9+h, 8-h:9+h]*(
            sq[8-h:9+h, 8-h:9+h, 8-h:9+h, None] <= cut)
            for cut in CUTS for h in [int(np.sqrt(cut))]]


def project(c, cells):
    # Transform z, y, x in turn. Each parent has 16 children per axis.
    m = len(c)
    u = (np.arange(16)+.5)/16-.5
    phase = np.exp(2j*np.pi/N * (cells[:, :, None, None] + u[None, None, :, None])
                   * (np.arange(m)-m//2))
    x, y, z = phase.transpose(1, 0, 2, 3)
    a = (z @ c.transpose(2, 1, 0, 3).reshape(m, -1)).reshape(-1, 16, m, m*3)
    a = (y[:, None] @ a).reshape(-1, 256, m, 3)
    a = x[:, None] @ a
    assert abs(a.imag).max() < 2e-11
    return a.real.reshape(len(cells), -1, 3)


def check():
    c = np.zeros((5, 5, 5, 3), complex)
    n = np.array([1, -2, 1])
    w = np.array([.2+.1j, -.1j, .3])
    c[tuple(2+n)] = w
    c[tuple(2-n)] = w.conj()
    cells = np.array([[58, 76, 121], [191, 222, 65]])
    x = cells[:, None, :]+(np.indices((16,)*3).reshape(3, -1)[::-1].T+.5)/16-.5
    exact = 2*(np.exp(2j*np.pi/N*(x@n))[:, :, None]*w).real
    np.testing.assert_allclose(project(c, cells), exact, atol=2e-14, rtol=0)


def region(target, ref):
    info = json.loads(Path(target+".json").read_text())
    seed = Path(info["seed"])
    with gzip.open(target+".csv.gz", "rt") as f:
        rows = list(csv.DictReader(f))
    cells = np.array([[int(row["zoom_i"+a]) for a in "xyz"] for row in rows])
    ids = np.array([int(row["parent_dm_id"]) for row in rows])
    masks = selections(int(target[1:]), ids)
    path = seed / "l/wnoise_0008.bin"
    assert path.samefile(seed / "q/wnoise_0008.bin") or path.read_bytes() == (seed/"q/wnoise_0008.bin").read_bytes()
    with path.open("rb") as f:
        np.testing.assert_array_equal(np.fromfile(f, "<i4", 3), [N]*3)
        field = np.fromfile(f, "<f8").reshape((N,)*3)
    m = np.arange(-8, 9)
    white = fftn(field)[np.ix_(m, m, m)]/np.sqrt(N**3)
    del field
    # Undo the periodic translation of the zoom. Compare Fourier phases across all three.
    ph = np.exp(2j*np.pi/N*np.outer(info["shift_xyz"], m))
    original = white*ph[0][:, None, None]*ph[1][None, :, None]*ph[2][None, None, :]
    if ref is not None:
        np.testing.assert_allclose(original, ref, atol=2e-13, rtol=0)
    child = (np.indices((16,)*3).reshape(3, -1)[::-1].T+.5)/16-.5
    results = []
    for b, omega in (("q", .0493017), ("l", .315)):
        coeff = coeffs(seed, b, white)
        src = seed / b / "ics/level_012"
        mask, offset = grid(src/"ic_refmap", 99, omega_m=omega)
        fields = []
        for name in ("ic_deltab", "ic_velbx", "ic_velby", "ic_velbz"):
            a, o = grid(src/name, 99, omega_m=omega)
            np.testing.assert_array_equal(o, offset)
            fields.append(a)
        # Per-parent weighted sums support every centre definition without re-synthesis.
        sums = np.zeros((len(cells), 1+len(CUTS), 12))
        for i in range(0, len(cells), 32):
            sl = slice(i, i+32)
            xyz = cells[sl]
            r = (xyz[:, None, :]-cells.mean(axis=0)+child)*16*DX
            delta, *vel = [traced(mask, a, offset, xyz) for a in fields]
            actual = np.stack(vel, axis=-1)
            rho = 1+delta
            assert rho.min() > .1
            def weighted(a):
                return np.einsum("ij,ijk->ik", rho, a)
            for j in range(len(CUTS)+1):
                v = actual if j == 0 else project(coeff[j-1], xyz)
                t = sums[sl, j]
                t[:, 0] = rho.sum(axis=1)
                t[:, 1:4] = weighted(r)
                t[:, 4:7] = weighted(v)
                t[:, 7:10] = weighted(np.cross(r, v))
                t[:, 10] = np.einsum("ij,ijk,ijk->i", rho, v, v)
                d = v-actual
                t[:, 11] = np.einsum("ij,ijk,ijk->i", rho, d, d)
        for name, use in masks.items():
            table = sums[use].sum(axis=0)
            table /= table[:, :1].copy()
            bulk = table[:, 4:7]
            J = table[:, 7:10]-np.cross(table[:, 1:4], bulk)
            speed = np.sqrt(table[:, 10]-(bulk**2).sum(axis=1))
            err = np.sqrt(table[:, 11]-((bulk-bulk[0])**2).sum(axis=1))
            prev = baseline[target, name]
            np.testing.assert_allclose(J[0], [float(prev[b+b+"_j"+x]) for x in "xyz"], rtol=1e-9, atol=1e-12)
            np.testing.assert_allclose(speed[0], float(prev[b+b+"_v_rms"]), rtol=1e-9)
            for j, cut in enumerate(CUTS, 1):
                results.append(dict(target=target, model=b, selection=name, n2_max=cut,
                    rms_kms=speed[0], predicted_rms_kms=speed[j], residual_fraction=err[j]/speed[0],
                    bulk_error_kms=norm(bulk[j]-bulk[0]), j_actual=norm(J[0]), j_predicted=norm(J[j]),
                    j_error_fraction=norm(J[j]-J[0])/norm(J[0]), j_angle_deg=angle(J[j], J[0]),
                    jx=J[j, 0], jy=J[j, 1], jz=J[j, 2]))
                if name == "full":
                    print(target, b, cut, *(f"{v:.7g}" for v in list(results[-1].values())[4:12]), flush=True)
    return original, results


if __name__ == "__main__":
    check()
    with open("inner.csv") as f:
        baseline = {(r["target"], r["selection"]): r for r in csv.DictReader(f)}
    reference, data = None, []
    for key in ("g434", "g451", "g470"):
        reference, rows = region(key, reference)
        data.extend(rows)
    assert len(data) == 288
    with open("waves.csv", "x", newline="") as f:
        out = csv.DictWriter(f, data[0], lineterminator="\n")
        out.writeheader()
        out.writerows(data)
