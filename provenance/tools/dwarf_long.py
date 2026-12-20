"""Long-wave sensitivity at fixed Lagrangian sites, before nonlinear evolution."""
import csv
import json
from pathlib import Path
import sys

import numpy as np
from scipy.special import ndtr

sys.path.insert(0, str(Path.cwd()))
from qumond_parent_spectra import spline

N = 256
DX = 25/N
LABELS = ("q_delta", "q_convergence", "l_delta", "l_convergence")


def unroll(cells):
    # Centre each compact patch by cutting at the largest empty gap on each axis.
    out = []
    for axis in cells.T:
        unique = np.unique(axis)
        jump = np.diff(np.r_[unique, unique[0]+N])
        cut = unique[(int(jump.argmax())+1) % len(unique)]
        values = (axis-cut) % N
        assert values.max() < N//2
        out.append(values)
    return np.column_stack(out)


def amplitudes(length, tables, norm):
    # Same physical band 2*pi/100 <= k < 2*pi/25 for every quadrature.
    radius = length//25
    v = np.arange(1-radius, radius)
    triples = np.stack(np.meshgrid(v,v,v,indexing="ij"),axis=-1).reshape(-1,3)
    r2 = (triples**2).sum(axis=1)
    j = triples[(r2 >= (radius//4)**2) & (r2 < radius**2)]
    assert np.array_equal(j, -j[::-1])
    count = len(j)
    kvec = j[:count//2]*(2*np.pi/length)
    k = np.linalg.norm(kvec, axis=1)
    coeff = np.sqrt(norm["force_pnorm"]*(2*np.pi/length)**3*k**norm["nspec"])
    rows = []
    for key, vlabel in (("q", "velocity_factor_km_s_per_Mpc_h"), ("l", "lcdm_velocity_factor")):
        rows.extend([coeff*spline(tables[key], 2, k),
                     coeff*spline(tables[key], 11, k)*norm[vlabel]])
    return kvec, np.stack(rows)


def window(cells, kvec):
    # Average the eight 512 children of each 256 site in the same cell convention.
    xyz = unroll(cells)*DX
    win = np.empty(len(kvec), dtype=complex)
    for i in range(0, len(win), 384):
        chunk = kvec[i:i+384]
        win[i:i+384] = np.exp(1j*(chunk@xyz.T)).mean(axis=1)
    win *= np.cos(kvec*DX/4).prod(axis=1)
    test = np.unique(np.linspace(0, len(win)-1, 11, dtype=int))
    shifts = (np.indices((2,2,2)).reshape(3,-1).T*2-1)*(DX/4)
    direct = (xyz[:,None]+shifts).reshape(-1,3)
    np.testing.assert_allclose(win[test], np.exp(1j*(kvec[test]@direct.T)).mean(axis=1), atol=1e-13,rtol=0)
    assert np.max(abs(win)) <= 1+1e-12
    return abs(win)**2


def evaluate(row, cells, kvec, amp):
    weight = window(cells, kvec)
    # Include conjugates once per sign. The same added Gaussian modes feed all four fields.
    cov = 2*(amp*weight)@amp.T
    assert np.isfinite(cov).all() and np.linalg.eigvalsh(cov).min() >= -1e-13*np.trace(cov)
    sigma = np.sqrt(np.diag(cov))
    corr = cov/np.outer(sigma, sigma)
    observed = np.array([float(row[k]) for k in LABELS])
    flip = ndtr(-abs(observed)/sigma)
    return dict(rms=sigma.tolist(), fraction_reversed=flip.tolist(), correlation=corr.tolist())


def main():
    norm = json.loads(Path("ref/normalization.json").read_text())
    tables = {key:np.loadtxt(Path("ref",key,"transfer_z99.dat")) for key in ("q","l")}
    with open("measurements.csv") as f:
        data = list(csv.DictReader(f))
    assert len(data)==24
    report = {"field_order": LABELS, "selection": "fixed 256 parent traces", "bands": {}}
    with np.load("trace/traces.npz") as archive:
        for length in (100,200,400,800):
            kvec, amp = amplitudes(length, tables, norm)
            modes = 2*len(kvec)
            print(length, modes, flush=True)
            if length == 100:
                assert modes == 250
            records = {}
            for row in data:
                if length == 800 and row["passes"] != "True":
                    continue
                tag = f'g{row["group_id"]}_r{row["aperture"]}'
                cells = archive[tag+"_cell_xyz"].astype(int)
                assert len(cells) == int(row["cells"])
                records[tag] = evaluate(row, cells, kvec, amp)
            report["bands"][length] = dict(modes=modes, results=records)
    Path("sensitivity.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
