"""Velocity response of the fixed gas distribution to waves longer than 25 Mpc/h."""
import csv
import gzip
import json
from pathlib import Path

import numpy as np
from scipy.integrate import simpson

from lcdm_g434_trace_density import grid, traced
from qumond_parent_spectra import spline
from zoom_inner_spin import selections

K = 2*np.pi/25
PROPER = 1000/(.6736*100)
LO = (.01, .05, .1, .2)
BRANCH = ("q", "l")


def moments(seed, b, cells):
    source = seed/b/"ics/level_012"
    om = .315 if b == "l" else .0493017
    mask, offset = grid(source/"ic_refmap", 99, omega_m=om)
    delta, origin = grid(source/"ic_deltab", 99, omega_m=om)
    np.testing.assert_array_equal(offset, origin)
    child = (np.indices((16,)*3).reshape(3, -1)[::-1].T+.5)/16-.5
    centre = cells.mean(axis=0)
    # Homogeneous coordinates give all raw moments through order four.
    raw = np.empty((len(cells), 4, 4, 4, 4))
    for i in range(0, len(cells), 24):
        block = slice(i, i+24)
        rho = 1+traced(mask, delta, offset, cells[block])
        assert rho.min() > .1
        p = np.ones((*rho.shape, 4))
        p[:, :, 1:] = (cells[block, None, :]-centre+child)*25/256
        pair = (p[:, :, :, None]*p[:, :, None, :]).reshape(*rho.shape, 16)
        raw[block] = (pair.transpose(0, 2, 1) @ (pair*rho[:, :, None])).reshape(-1, 4, 4, 4, 4)
    return raw, (cells-centre)*25/256


def response(raw, centres, reference):
    t = raw.sum(axis=0)
    t /= t[0, 0, 0, 0].copy()
    offset = t[0, 0, 0, 1:]
    mat = np.eye(4)
    mat[1:, 0] = -offset
    c = np.einsum("ia,jb,kc,ld,abcd->ijkl", mat, mat, mat, mat, t, optimize=True)
    np.testing.assert_allclose(c[0, 0, 0, 1:], 0, atol=1e-12)
    a, b, d = c[0, 0, 1:, 1:], c[0, 1:, 1:, 1:], c[1:, 1:, 1:, 1:]
    np.testing.assert_allclose(np.sqrt(np.trace(a))*PROPER, reference, rtol=1e-10)
    # In comoving Mpc/h, bound |x|^5 by max(|x|) times |x|^4.
    radius = np.max(np.linalg.norm(abs(centres-offset)+7.5*25/4096, axis=1))
    bound = radius*np.einsum("iijj", d)/24
    assert 0 < radius*K < 1.5
    mu, wt = np.polynomial.legendre.leggauss(8)
    phi = 2*np.pi*np.arange(20)/20
    xy = np.sqrt(1-mu[:, None]**2)
    u = np.stack(np.broadcast_arrays(xy*np.cos(phi), xy*np.sin(phi), mu[:, None]), axis=-1).reshape(-1, 3)
    w = np.repeat(wt/40, 20)
    # <x exp(i k u.x)> cross u = i k A - k^2 B/2 - i k^3 D/6 + remainder.
    A = np.cross(u @ a.T, u)
    B = np.cross(np.einsum("ijk,sj,sk->si", b, u, u), u)/2
    D = np.cross(np.einsum("ijkl,sj,sk,sl->si", d, u, u, u), u)/6
    def dot(x, y):
        return np.einsum("si,si,s->", x, y, w)
    np.testing.assert_allclose(dot(A, A), (3*np.trace(a@a)-np.trace(a)**2)/15, rtol=1e-10)
    return (A, B, D, w, bound, radius)


def kernel(x, y):
    a, b, d, w, *_ = x
    p, q, r, *_ = y
    def dot(v, u):
        return np.einsum("si,si,s->", v, u, w)
    return np.array([dot(a,p), dot(b,q)-dot(a,r)-dot(d,p), dot(d,r)])


def spectrum(seed, lo):
    logk = np.linspace(np.log(lo), np.log(K), 65537)
    k = np.exp(logk)
    vectors = []
    for b, f in zip(BRANCH, (241.915681768, 561.248552588), strict=True):
        file, = [row.split(" = ")[1] for row in (seed/b/"music.conf").read_text().splitlines()
                 if row.startswith("transfer_file = ")]
        vectors.append(spline(np.loadtxt(file), 11, k)*f)
    pre = PROPER**2 * 4*np.pi * 3.02318319258e-11 * k**(1+.965)
    def integral(i, j):
        y = vectors[i]*vectors[j]*pre*k[None, :]**np.arange(2, 9, 2)[:, None]
        z = simpson(y, x=logk, axis=1)
        test = simpson(y[:, ::2], x=logk[::2], axis=1)
        np.testing.assert_allclose(test, z, rtol=2e-5, atol=1e-20)
        return z
    return integral(0, 0), integral(1, 1), integral(0, 1)


def target(key, old):
    info = json.loads(Path(key+".json").read_text())
    seed = Path(info["seed"])
    with gzip.open(key+".csv.gz", "rt") as f:
        rows = list(csv.DictReader(f))
    cells = np.array([[int(row["zoom_i"+a]) for a in "xyz"] for row in rows])
    ids = np.array([int(row["parent_dm_id"]) for row in rows])
    sets = selections(int(key[1:]), ids)
    m = [moments(seed, b, cells) for b in BRANCH]
    bands = [(lo, spectrum(seed, lo)) for lo in LO]
    for name, use in sets.items():
        prev = old[key, name]
        windows = [response(raw[use], centres[use], float(prev[b+b+"_r_rms"]))
                   for b, (raw, centres) in zip(BRANCH, m, strict=True)]
        for lo, integrals in bands:
            row = dict(target=key, selection=name, kmin=lo, kmax=K)
            for b, window, spec in zip(BRANCH, windows, integrals[:2], strict=True):
                j = float(prev[b+b+"_j"])
                coeff = kernel(window, window)
                rms = np.sqrt(coeff @ spec[:3])
                error = np.sqrt(spec[3])*window[4]
                assert j > 0 and rms > 0 and np.isfinite(error)
                row.update({b+"_"+col: v for col, v in dict(
                    j=j, omitted_rms=rms, ratio=rms/j, truncation_bound=error,
                    linear_rms=np.sqrt(coeff[0]*spec[0]), kR_max=K*window[5]).items()})
            row["correlation_cubic"] = kernel(*windows)@integrals[2][:3]/(row["q_omitted_rms"]*row["l_omitted_rms"])
            assert abs(row["correlation_cubic"]) <= 1
            if name=="full":
                print(key, lo, *(f"{row[col]:.6g}" for col in
                    ("q_ratio","q_truncation_bound","q_omitted_rms","l_ratio","l_truncation_bound","l_omitted_rms",
                     "correlation_cubic")), flush=True)
            yield row


if __name__ == "__main__":
    with open("inner.csv") as f:
        reference = {(r["target"], r["selection"]): r for r in csv.DictReader(f)}
    results = [row for k in ("g434", "g451", "g470") for row in target(k, reference)]
    assert len(results) == 96
    with open("omitted.csv", "x", newline="") as f:
        out = csv.DictWriter(f, results[0], lineterminator="\n")
        out.writeheader()
        out.writerows(results)
