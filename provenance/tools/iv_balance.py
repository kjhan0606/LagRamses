"""Measure the mean vertical acceleration at fixed gas and stellar mass distributions."""
import csv
import json
from pathlib import Path

import numpy as np
from iv_box import Mesh, HALF, force, shift, quarter, A0, DX, FIELDS, N, FLOOR
from iv_live import read_grafic, stellar_density, R, RING_WIDTH, BOX_KPC
from analyze_qumond_spherical_reference import simple_nu_excess_factor


def refine(a, factor):
    for axis in range(3):
        a = a.repeat(factor, axis=axis)
    return a


def run(factor, initial, stars, fixed):
    n = N*factor
    mesh = Mesh(n, DX/factor)
    star = refine(stars, factor)
    gas = refine(initial, factor)
    total = gas+star
    mass = total.sum()
    np.testing.assert_allclose(mass/factor**3, (initial+stars).sum(), rtol=2.e-13)
    pn = mesh.solve(total)
    gnz = force(pn, 2, mesh.dx)
    newton = np.average(gnz, weights=total)/A0
    assert abs(newton) < 1.e-12
    rows = []
    for tag in ("weak", "jump"):
        ext = FIELDS["weak" if tag == "weak" else "strong"]
        g = [force(pn, i, mesh.dx) for i in (0, 1)]+[gnz+ext*A0]
        nu = simple_nu_excess_factor(np.sqrt(sum(x*x for x in g)), A0)
        ph = np.zeros_like(total)
        for i, component in enumerate(g):
            flux = component*nu
            ph -= (shift(flux, i, 1, True)-shift(flux, i, -1, True))/(8*np.pi*mesh.dx)
        del component, g, nu, flux
        assert abs(ph.sum()) < 1.e-11*np.abs(ph).sum()
        phi = mesh.solve(total+ph)
        # Periodic antisymmetry: the force of the phantom source on the
        # baryons equals minus the Newtonian baryon force on that source.
        reaction = -np.sum(gnz*ph)/(mass*A0)
        del ph
        gz = force(phi, 2, mesh.dx)
        mean = np.average(gz, weights=total)/A0
        np.testing.assert_allclose(mean, reaction, atol=1.e-12, rtol=0)
        sg, gg = [np.average(gz, weights=w)/A0 for w in (star, gas)]
        if factor == 1:
            key = "strong" if tag == "jump" else "weak"
            _, q = mesh.fields(total+FLOOR, FIELDS[key])
            # Same input as the 20 kpc calculation, including the uniform floor.
            np.testing.assert_allclose(np.average(force(q, 2), weights=total)/A0, mean,
                                       atol=1.e-12, rtol=0)
            if tag == "weak":
                np.testing.assert_allclose(mean, fixed["weak_fixed"]["mean_gz_baryons_a0"],
                                           atol=1.e-12, rtol=0)
        gx, gy = [force(phi, i, mesh.dx) for i in (0, 1)]
        for r in R:
            # Identical parent cell membership for every level of subdivision.
            pos = (np.arange(HALF)+.5)*DX
            coarse = abs(np.hypot(pos[:, None],pos[None, :])*BOX_KPC-r)<RING_WIDTH/2
            mask = coarse.repeat(factor, axis=0).repeat(factor, axis=1)
            i, j = np.where(mask)
            radial = (gx[mask]*mesh.a[i,None]+gy[mask]*mesh.a[j,None])/mesh.r[mask,None]
            rows.append(dict(n=n, branch=tag, r_kpc=r, newton=newton, baryons=mean, gas=gg,
                             stars=sg, gas_minus_stars=gg-sg, reaction=reaction,
                             ring_z=np.average(gz[mask],weights=gas[mask])/A0,
                             ring_r=np.average(radial,weights=gas[mask])/A0))
        print(tag, n, mean, gg, sg, flush=True)
        del phi, gx, gy, gz
    return rows


def main():
    seed = json.loads(Path("seed.json").read_text())
    fixed = json.loads(Path("box20.json").read_text())
    stars = quarter(stellar_density(N, seed))
    gas = quarter(read_grafic(Path("weak/ic/ic_d"), N))-FLOOR
    assert N==128 and gas.min()>=0
    rows, summary = [], {}
    for factor in (1, 2, 4):
        data = run(factor, gas, stars, fixed)
        rows.extend(data)
        w, j = data[0], data[len(R)]
        diff = {k:j[k]-w[k] for k in ("baryons","gas","stars","gas_minus_stars")}
        for key in ("ring_r","ring_z"):
            diff[key] = [v[key]-u[key] for u,v in zip(data[:len(R)],data[len(R):])]
        summary[N*factor] = diff
        Path(f"delta{N*factor}.json").write_text(json.dumps(diff, indent=2, allow_nan=False)+"\n")
    with open("forces.csv","x",newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    for i in (128,256):
        for k in ("ring_r","ring_z"):
            a,b = [np.array(summary[n][k]) for n in (i,2*i)]
            summary[i][k+"_change_to_finer"] = np.linalg.norm(a-b)/np.linalg.norm(b)
    Path("summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
