"""Measure how periodic images alter the NFW comparison on one frozen gas disc."""
import csv
import json
from pathlib import Path

import numpy as np
from iv_box import (Mesh, quarter, DX, FIELDS, R, SI, N, HALF, BOX_KPC, RING_WIDTH,
                    read_grafic, stellar_density, force, difference)


def enclosed(table, r):
    """Exact integral of 4 pi r^2 rho from the piecewise linear spherical profile."""
    x, y = table.T
    assert x[0] == 0. and np.all(np.diff(x)>0) and y.min()>=0
    slope = np.diff(y)/np.diff(x)
    intercept = y[:-1]-slope*x[:-1]
    shells = slope*np.diff(x**4)/4+intercept*np.diff(x**3)/3
    assert np.all(shells>=0)
    m = np.r_[0., np.cumsum(shells)]
    t = np.minimum(r, x[-1])
    j = np.maximum(np.searchsorted(x, t)-1, 0)
    return 4*np.pi*(m[j]+slope[j]*(t**4-x[j]**4)/4+intercept[j]*(t**3-x[j]**3)/3)


def main():
    test = np.linspace(0., 1.2, 181)
    u = np.minimum(test, 1.)
    np.testing.assert_allclose(enclosed(np.array([[0., 2.], [.32, 2.32], [1., 3.]]), test),
                               4*np.pi*(2*u**3/3+u**4/4), rtol=1.e-13)
    halo = np.loadtxt("halo_density_code.dat", skiprows=1)
    seed = json.loads(Path("seed.json").read_text())
    rho = quarter(read_grafic(Path("weak/ic/ic_d"), N))
    source = quarter(stellar_density(N, seed))+rho
    ref = Mesh(N)
    all_rows, summary = [], {}
    with open("reference.csv") as f:
        control = list(csv.DictReader(f))
    for n in (128, 192, 256, 384, 512):
        box = Mesh(n)
        width = int(n*DX*BOX_KPC)
        print("box", width, flush=True)
        # The constant background of the padded box has no peculiar force.
        padded = box.pad(source, float(np.float32(1.e-9)))
        window = np.s_[:HALF, :HALF, box.h-HALF:box.h+HALF]
        def inward(field):
            # Crop only after solving. All measured rings have a wide stencil margin.
            p = field[window].copy()
            return -SI*(force(p, 0)*ref.a[:, None, None]+force(p, 1)*ref.a[None, :, None])/ref.r[..., None]
        bar, q = box.fields(padded, FIELDS["weak"])
        radial = {"bar":inward(bar), "weak":inward(q)}
        del bar, q
        bar, q = box.fields(padded, FIELDS["strong"])
        radial["jump"] = inward(q)
        del bar, q, padded
        d = np.interp(np.hypot(box.r[..., None], box.z), *halo.T, right=0.)
        radial["periodic"] = inward(box.solve(d))+radial["bar"]
        del d
        s = np.hypot(ref.r[..., None], ref.z)
        radial["isolated"] = radial["bar"]+SI*enclosed(halo, s)*ref.r[..., None]/s**3
        rows = []
        for r in R:
            mask = abs(ref.r*BOX_KPC-r)<RING_WIDTH/2
            row = dict(box_kpc=width, radius_kpc=r)
            for name, f in radial.items():
                row[name] = np.average(f[mask], weights=rho[mask])
            row["halo_ratio"] = (row["periodic"]-row["bar"])/(row["isolated"]-row["bar"])
            rows.append(row)
        if n == N:
            for tag in ("weak", "jump"):
                expected = [v for v in control if v["model"]==tag]
                np.testing.assert_allclose([v[tag] for v in rows], [float(v["total_layer"]) for v in expected],
                                           rtol=2.e-7, atol=0)
        all_rows.extend(rows)
        def col(k):
            return np.array([v[k] for v in rows])
        stats = {k:difference(R,R[:3],R[4:],col("bar"),col(k))["D_dex"] for k in radial if k!="bar"}
        stats["halo_ratio_last"] = rows[-1]["halo_ratio"]
        for k in ("jump", "periodic", "isolated"):
            stats[k+"_minus_weak"] = stats[k]-stats["weak"]
        stats["isolated_minus_jump"] = stats["isolated"]-stats["jump"]
        stats["periodic_minus_jump"] = stats["periodic"]-stats["jump"]
        print(stats, flush=True)
        summary[width] = stats
        del box
    with open("profiles.csv", "x", newline="") as f:
        w = csv.DictWriter(f, fieldnames=all_rows[0], lineterminator="\n")
        w.writeheader()
        w.writerows(all_rows)
    Path("summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
