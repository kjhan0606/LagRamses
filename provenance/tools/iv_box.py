"""Check periodic image sensitivity at fixed cell size, with and without gas redistribution."""
import csv
import json
from pathlib import Path

import numpy as np
from scipy import fft

from analyze_qumond_spherical_reference import simple_nu_excess_factor
from iv_live import (N, DX, BOX_KPC, R, RING_WIDTH, UNIT_L, UNIT_T, A0, FIELDS,
                     stellar_density, read_grafic, difference)
from iv_equilibrium import potential

HALF = N//2
FLOOR = float(np.float32(1.e-9))
SI = UNIT_L/UNIT_T**2/100.


def quarter(a):
    np.testing.assert_allclose(a, a[::-1], rtol=2.e-6, atol=1.e-13)
    np.testing.assert_allclose(a, a[:, ::-1], rtol=2.e-6, atol=1.e-13)
    return a[HALF:, HALF:].copy()


def shift(a, i, d, odd=False):
    # Evaluate a(i+d) at centres, with reflection in x/y and periodic z.
    if i == 2:
        return np.roll(a, -d, axis=i)
    n = a.shape[i]
    j = np.arange(n)+d
    mask = (j < 0) | (j >= n)
    out = np.take(a, np.minimum(j % (2*n), 2*n-1-j % (2*n)), axis=i)
    if odd:
        out.swapaxes(0, i)[mask] *= -1
    return out


def force(phi, i, dx=DX):
    return (8*(shift(phi, i, -1)-shift(phi, i, 1)) -
            (shift(phi, i, -2)-shift(phi, i, 2)))/(12*dx)


class Mesh:
    def __init__(self, n, dx=DX):
        self.dx = dx
        # Length, time and mass units stay fixed, including on a refined mesh.
        self.n = n
        self.h = h = n//2
        k = -4*np.sin(np.pi*np.arange(h+1)/n)**2/dx**2
        lap = k[:-1, None, None]+k[None, :-1, None]+k[None, None, :]
        lap[0, 0, 0] = 1.
        self.inverse = 4*np.pi/lap
        self.inverse[0, 0, 0] = 0.
        self.a = (np.arange(h)+.5)*dx
        self.z = (np.arange(n)+.5-h)*dx
        self.r = np.hypot(self.a[:, None], self.a[None, :])

    def solve(self, rho):
        modes = fft.dctn(rho, axes=(0, 1), type=2, workers=2)
        spec = fft.rfft(modes, axis=2, workers=2)
        spec *= self.inverse
        z = fft.irfft(spec, axis=2, workers=2)
        return fft.idctn(z, axes=(0, 1), type=2, workers=2, overwrite_x=True)

    def fields(self, rho, ext):
        pn = self.solve(rho)
        g = [force(pn, i, self.dx) for i in range(3)]
        g[2] += ext*A0
        nu = simple_nu_excess_factor(np.sqrt(sum(t*t for t in g)), A0)
        ph = np.zeros_like(rho)
        for i, component in enumerate(g):
            flux = component*nu
            ph -= (shift(flux, i, 1, True)-shift(flux, i, -1, True))/(8*np.pi*self.dx)
        assert abs(ph.sum()) < 1.e-11*np.abs(ph).sum()
        return pn, self.solve(rho+ph)

    def pad(self, a, base=0.):
        return np.pad(a, ((0, self.h-HALF), (0, self.h-HALF),
                          (self.h-HALF, self.h-HALF)), constant_values=base)

    def relax(self, gas, stars, cs2, mass, tag):
        # Only the central columns contain gas above the uniform floor.
        # Update the full vertical extent and use the original column masses.
        active = np.s_[:HALF, :HALF, :]
        region = self.r[:HALF, :HALF]*BOX_KPC
        annulus = (region >= R[0]-RING_WIDTH/2) & (region <= R[-1]+RING_WIDTH/2)
        history = []
        for it in range(301):
            pn, phi = self.fields(gas+stars, FIELDS[tag])
            p = phi[active]
            w = np.exp(-(p-p.min(2, keepdims=True))/cs2)
            target = mass*w/w.sum(2, keepdims=True)
            current = gas[active]-FLOOR
            delta = np.abs(current-target).sum(2, keepdims=True)
            err = delta.sum()/mass.sum()
            local = (delta[annulus]/mass[annulus]).max()
            if it % 10 == 0:
                print(self.n, tag, it, err, local, flush=True)
            if err < 1.e-6 and local < 5.e-6:
                np.testing.assert_allclose(current.sum(2, keepdims=True), mass,
                                           rtol=1.e-10, atol=1.e-18)
                return pn, phi, it, err, local
            # Anderson mixing with positivity and exact renormalization.
            history.append((target-current, .25*current+.75*target))
            history = history[-5:]
            a = np.array([pair[0].ravel() for pair in history])
            gram = a@a.T
            u = np.linalg.solve(gram+np.eye(len(a))*1.e-12*np.trace(gram), np.ones(len(a)))
            weights = u/u.sum()
            candidate = history[-1][1]
            if np.abs(weights).sum() < 25:
                candidate = np.maximum(sum(v*q[1] for v, q in zip(weights, history)), 0.)
            norm = candidate.sum(2, keepdims=True)
            assert not np.any((norm == 0) & (mass > 0))
            gas[active] = FLOOR+candidate*mass/np.where(norm > 0, norm, 1.)
        raise RuntimeError("Column iteration did not converge")


def measure(mesh, tag, mode, rho, stars, pn, phi, rows, report, checks=None):
    out = []
    fz = force(phi, 2)
    for radius in R:
        mask = abs(mesh.r*BOX_KPC-radius) < RING_WIDTH/2
        w = rho[mask]
        z = mesh.z[None, :]*BOX_KPC
        centre = (z*w).sum()/w.sum()
        out.append(dict(box_kpc=mesh.n*DX*BOX_KPC, model=tag, mode=mode, radius_kpc=radius,
                        centroid_kpc=centre, height_kpc=np.sqrt(((z-centre)**2*w).sum()/w.sum()),
                        boundary_fraction=w[:, [0, -1]].sum()/w.sum()))
    for name, field in (("bar", pn), ("total", phi)):
        g = [force(field, i) for i in (0, 1)]
        for row, radius in zip(out, R):
            mask = abs(mesh.r*BOX_KPC-radius) < RING_WIDTH/2
            x, y = np.where(mask)
            w = rho[mask]
            inward = -(mesh.a[x, None]*g[0][mask]+mesh.a[y, None]*g[1][mask])*SI/mesh.r[mask, None]
            row[name+"_layer"] = np.average(inward, weights=w)
            row[name+"_plane"] = np.average(inward[:, mesh.h-1:mesh.h+1].mean(1), weights=w.sum(1))
    rows.extend(out)
    summary = dict(z_kpc=out[-1]["centroid_kpc"], thickness_kpc=out[-1]["height_kpc"])
    for key in ("plane", "layer"):
        d = difference(R, R[:3], R[4:], [r["bar_"+key] for r in out], [r["total_"+key] for r in out])
        assert d["D_dex"] is not None
        summary["D_"+key] = d["D_dex"]
    if checks is not None:
        summary["sweeps"], summary["mass_error"], summary["column_error"] = checks
    for name, m in (("gas", rho-FLOOR), ("stars", stars), ("baryons", stars+rho-FLOOR)):
        summary["mean_gz_"+name+"_a0"] = np.average(fz, weights=m)/A0
    report[tag+"_"+mode] = summary
    return out


def main():
    assert N == 128
    seed = json.loads(Path("seed.json").read_text())
    stars = stellar_density(N, seed)
    with open("reference.csv") as f:
        ref = list(csv.DictReader(f))
    start, pressure = [quarter(read_grafic(Path("original", "ic_"+k), N)) for k in "dp"]
    cs2 = pressure.sum(2, keepdims=True)/start.sum(2, keepdims=True)
    mass = (start-FLOOR).sum(2, keepdims=True)
    assert mass.min() == 0 and cs2.min() > 0
    rows, report = [], {}
    for n in (128, 192, 256):
        box = Mesh(n)
        key = int(n*DX*BOX_KPC)
        results = report[key] = {}
        star = box.pad(quarter(stars))
        for tag in ("strong", "weak"):
            root = Path(tag, "ic/ic_d")
            disk = read_grafic(root, N)
            gas = box.pad(quarter(disk), FLOOR)
            pn, phi = box.fields(gas+star, FIELDS[tag])
            table = measure(box, tag, "fixed", gas, star, pn, phi, rows, results)
            if n == N:
                full = potential(disk+stars, FIELDS[tag])
                error = np.linalg.norm(phi-full[HALF:, HALF:])/np.linalg.norm(full[HALF:, HALF:])
                results[tag+"_full_l2"] = error
                assert error < 1.e-8
                expected = [r for r in ref if r["model"] == tag]
                for k in ("radius_kpc", "centroid_kpc", "bar_plane", "bar_layer", "total_plane", "total_layer"):
                    np.testing.assert_allclose([r[k] for r in table], [float(r[k]) for r in expected],
                                               rtol=2.e-7, atol=1.e-23)
            pn, phi, *checks = box.relax(gas, star, cs2, mass, tag)
            measure(box, tag, "adjusted", gas, star, pn, phi, rows, results, checks)
            if tag == "weak":
                # Isolate a change in external field using one gas distribution.
                _, new = box.fields(gas+star, FIELDS["strong"])
                measure(box, "jump", "adjusted", gas, star, pn, new, rows, results)
                grid = np.loadtxt("halo_density_code.dat", skiprows=1)
                r3 = np.hypot(box.r[:, :, None], box.z[None, None, :])
                halo = np.interp(r3, *grid.T, right=0.)
                new = box.solve(star+gas+halo)
                measure(box, "nfw", "adjusted", gas, star, pn, new, rows, results)
                del halo, r3, new
        for mode in ("plane", "layer"):
            for tag in ("jump", "nfw"):
                results[tag+"_minus_weak_"+mode] = (results[tag+"_adjusted"]["D_"+mode] -
                                                      results["weak_adjusted"]["D_"+mode])
        print(key, json.dumps(results), flush=True)
        Path(f"box{key}.json").write_text(json.dumps(results, indent=2, allow_nan=False)+"\n")
    with open("rings.csv", "x", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    Path("summary.json").write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
