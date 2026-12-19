"""Compare static peculiar gravity on each of two evolved gas maps at six fixed sites."""
import csv
import json
from pathlib import Path

import h5py
import numpy as np
from scipy.special import ndtr
from scipy.stats import ncx2

from g434_matched_density import snapshot_density
from peak_reference_aperture_evolution import rows, stencil
from peak_uniform_force import forces
from ramses_snapshot_units import physical_units, M_PER_KPC


N = 256
RADII = (2, 4, 6, 8)
WIDTHS = (1., 1.5, 2.)
CUT = max(RADII) + int(10*max(WIDTHS))
SAMPLES = [(s, r) for s in WIDTHS for r in RADII]


def enclosed(distance, r, sigma):
    """Integral over a sphere of a normalized Gaussian centred at distance d."""
    u, v = distance/sigma, r/sigma
    z = np.maximum(u, 1e-7)
    return (ndtr(v-u)-ndtr(-v-u) +
            np.exp(-.5*(v-z)**2)*np.expm1(-2*v*z)/(np.sqrt(2*np.pi)*z))


def kernels():
    offsets = np.indices((2*CUT+1,)*3).reshape(3, -1)-CUT
    d2 = (offsets**2).sum(axis=0)
    dist = np.sqrt(np.arange(d2.max()+1))
    test = np.array([0., 1.e-10, .1, .5, 1., 3., 7., 12., 24.])
    weights = []
    for s, r in SAMPLES:
        np.testing.assert_allclose(enclosed(test, r, s), ncx2.cdf((r/s)**2, 3, (test/s)**2),
                                   rtol=1.e-12, atol=2.e-14)
        weights.append(ncx2.cdf((r/s)**2, 3, (dist/s)**2))
    return offsets, d2, np.asarray(weights)


def cdm(path, centres, meta, unit):
    """Direct particle monopoles, without a mesh deposition window."""
    inside = np.zeros((len(centres), len(SAMPLES)))
    mass = 0.
    with h5py.File(path) as h:
        p = h["particles"]
        assert len(p["mass"]) == N**3
        for start in range(0, N**3, 262144):
            chunk = slice(start, start+262144)
            x = np.column_stack([p[f"x_{j}"][chunk] for j in (1, 2, 3)]).astype(float)
            m = p["mass"][chunk].astype(float)
            assert (p["ptypep"][chunk] == 0).all() and m.min() > 0
            assert x.min() >= 0 and x.max() <= 1
            mass += m.sum()
            x = x*N-.5
            for i, centre in enumerate(centres):
                dx = x-centre
                dx -= N*np.rint(dx/N)
                d2 = np.einsum("ij,ij->i", dx, dx)
                keep = d2 <= CUT**2
                if keep.any():
                    d, weight = np.sqrt(d2[keep]), m[keep]
                    for k, (s, r) in enumerate(SAMPLES):
                        inside[i, k] += enclosed(d, r, s)@weight
    np.testing.assert_allclose(mass, 1-meta["omega_b"]/meta["omega_m"], rtol=2.e-6, atol=0)
    radius = np.array([r/N for s, r in SAMPLES])
    excess = inside - mass*(4*np.pi/3)*radius**3
    return excess*(1.5*meta["omega_m"]*meta["aexp"]*unit)/(4*np.pi*radius**2)


def fields(model, sites, epoch, reference, window):
    path = Path(model, "output_00001/data_00001.h5")
    delta, meta = snapshot_density(path)
    assert meta == json.loads(Path(model, "summary.json").read_text())["saved"]
    np.testing.assert_allclose(meta["aexp"], epoch, rtol=1e-10, atol=0)
    np.testing.assert_allclose([meta[k] for k in ("h0","omega_b","omega_m","boxlen_ini")],
                               [67.36, .0493017, .0493017 if model == "q" else .315, 100], rtol=1e-6)
    u = physical_units(path, meta["aexp"], meta["boxlen_ini"], meta["h0"], meta["omega_m"])
    unit = u.box_kpc*M_PER_KPC/u.time_seconds**2
    # This analysis only covers gas as the baryonic mass component.
    if model == "q":
        with h5py.File(path) as f:
            assert "particles/mass" not in f or len(f["particles/mass"]) == 0
    for name, centre in sites.items():
        for r in RADII:
            idx = tuple(((centre+stencil(r)) % N).T)
            np.testing.assert_allclose(delta[idx].mean(), reference[name, model, r], rtol=1e-11, atol=1e-15)
    rhs = (delta-delta.mean())*(1.5*meta["omega_m"]*meta["aexp"]*meta["gas_mass_code"])
    del delta
    gn, gq, en, eq, extra = forces(rhs, 1.2e-10/unit, return_extra=True)
    del gn, gq
    offsets, d2, weights = window
    result = []
    for centre in sites.values():
        idx = tuple((centre[:, None]+offsets) % N)
        masses = np.stack([np.bincount(d2, weights=x[idx]) for x in (rhs, extra)], axis=1)/N**3
        area = 4*np.pi*np.array([r/N for s, r in SAMPLES])**2
        result.append((weights@masses)*unit/area[:,None])
    del rhs, extra
    dark = cdm(path, list(sites.values()), meta, unit) if model == "l" else None
    return np.array(result), dark, dict(newton_residual=en, qumond_residual=eq, cell_kpc=u.box_kpc/N,
                                        acceleration_unit=unit, **meta)


def main():
    mode = Path("mode.txt").read_text().strip()
    epoch = {"replay": .02000715729523397, "late": .10003091600664463}[mode]
    sites = {p["sample_signs"]: np.array([int(p["i"+k]) for k in "xyz"]) for p in rows("pilot.tsv")}
    assert len(sites) == 6
    np.testing.assert_array_equal(sites["l_PP"], [210,232,191])
    np.testing.assert_array_equal(sites["q_PP"], [244,168,81])
    with open("apertures.csv") as stream:
        ref = {(p["site"], p["model"], int(p["radius_cells"])): float(p["final_delta"])
               for p in csv.DictReader(stream)}
    assert len(ref) == 48
    window = kernels()
    q, _, qm = fields("q", sites, epoch, ref, window)
    l, dark, lm = fields("l", sites, epoch, ref, window)
    for key in ("cell_kpc", "acceleration_unit"):
        np.testing.assert_allclose(qm[key], lm[key], rtol=1e-9, atol=0)
    # First index of the name is the force model, second the gas map.
    qq, ql = q.sum(axis=-1), l.sum(axis=-1)
    lq, ll = q[:,:,0]+dark, l[:,:,0]+dark
    fixed_q, fixed_l, native = qq-lq, ql-ll, qq-ll
    np.testing.assert_allclose(fixed_q, q[:,:,1]-dark, rtol=1e-11, atol=1e-26)
    np.testing.assert_allclose(fixed_l, l[:,:,1]-dark, rtol=1e-11, atol=1e-26)
    np.testing.assert_allclose(native, fixed_q+(lq-ll), rtol=1e-11, atol=1e-26)
    np.testing.assert_allclose(native, fixed_l+(qq-ql), rtol=1e-11, atol=1e-26)
    assert np.isfinite([qq, ql, lq, ll]).all()
    output = []
    for i, name in enumerate(sites):
        for j, (s, r) in enumerate(SAMPLES):
            output.append(dict(site=name, sigma_cells=s, radius_cells=r, radius_kpc=r*qm["cell_kpc"],
                gas_q=q[i,j,0], gas_l=l[i,j,0], cdm=dark[i,j], qq=qq[i,j], lq=lq[i,j],
                ql=ql[i,j], ll=ll[i,j], fixed_q=fixed_q[i,j], fixed_l=fixed_l[i,j],
                evolved=native[i,j], interaction=fixed_q[i,j]-fixed_l[i,j]))
    with open("exchange.csv", "x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(output[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(output)
    changes = (fixed_q*fixed_l < 0).reshape(len(sites),len(WIDTHS),len(RADII))
    report = dict(aexp=epoch, q=qm, l=lm, rows=len(output), units="m/s^2", widths_cells=WIDTHS,
                  radii_cells=RADII, sign_flips_by_width=changes.sum(axis=(0,2)).tolist(),
                  flips_at_all_widths={name:[r for r, flip in zip(RADII, c.all(axis=0)) if flip]
                                       for name,c in zip(sites, changes)})
    Path("summary.json").write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
