"""Measure radial peculiar velocity on identical spheres in the two G451 zooms."""
import json
from pathlib import Path

import h5py
import numpy as np

from ramses_snapshot_units import M_PER_KPC, expansion_rate_kms_per_kpc, physical_units
from rar_zoom_gas_rotation import read_gas
from rar_zoom_ring_forces import leaf_forces, take_cells
from zoom_paired_ages import read_info


RADII = np.array([.25, .5, 1., 2., 4., 8.])


def quadrature(n):
    """Gauss-Legendre in cos(theta), uniform in longitude. Integrate dOmega/(4 pi)."""
    mu, w = np.polynomial.legendre.leggauss(n)
    phi = 2*np.pi*(np.arange(2*n)+.25)/(2*n)
    mu = np.repeat(mu, 2*n)
    phi = np.tile(phi, n)
    s = np.sqrt(1-mu**2)
    unit = np.column_stack([s*np.cos(phi), s*np.sin(phi), mu])
    weight = np.repeat(w/(4*n), 2*n)
    np.testing.assert_allclose(weight.sum(), 1., atol=1.e-14, rtol=0)
    np.testing.assert_allclose(weight @ unit, 0., atol=1.e-14)
    np.testing.assert_allclose((weight*unit.T) @ unit, np.eye(3)/3, atol=1.e-14, rtol=0)
    return unit, weight


def velocity_means(velocity, rho, unit, weight, bulk):
    radial = np.einsum("...ij,ij->...i", velocity - bulk, unit)
    mass_weight = rho*weight
    return ((radial*weight).sum(axis=-1),
            (radial*mass_weight).sum(axis=-1)/mass_weight.sum(axis=-1))


def test_integral():
    # Uniform translation and solid-body rotation do not change the area mean.
    for n in (12,24):
        u,w = quadrature(n)
        translation = np.array([2., 3., -1.])
        v = np.cross([1., -3., .2], u) - .75*u + translation
        area, mass = velocity_means(v, 1.+.3*u[:,0], u, w, translation)
        np.testing.assert_allclose([area,mass], -.75, atol=1.e-14, rtol=0)
        area, mass = velocity_means(v, 1.+.3*u[:,0], u, w, np.zeros(3))
        np.testing.assert_allclose([area,mass], [-.75,-.55], atol=1.e-14, rtol=0)


def measure(path, stage, m, centres, region, *, own_only=False):
    r = region[stage]["models"][m]
    meta = read_info(path.with_name("info_"+path.stem[-5:]+".txt"))
    with h5py.File(path) as f:
        h = f["header"].attrs
        a, h0, om, box = [h[k].item() for k in ("aexp","h0","omega_m","boxlen_ini")]
    np.testing.assert_allclose([a,h0,om], [meta["aexp"],meta["H0"],meta["omega_m"]],
                               rtol=1.e-12, atol=0)
    np.testing.assert_allclose(box, 25., rtol=1.e-6, atol=0)
    ol, ok = meta["omega_l"], meta["omega_k"]
    hubble = expansion_rate_kms_per_kpc(a, h0, om, ol, ok)
    units = physical_units(path, a, box, h0, om)
    np.testing.assert_allclose([a,units.box_kpc], [r["aexp"],r["box_kpc"]], rtol=1.e-12)
    velocity_unit = units.box_kpc*M_PER_KPC/units.time_seconds/1000
    fields, samples = {}, []
    angular = {n: quadrature(n) for n in (12,24)}
    sources = (m,) if own_only else ("l","q")
    unavailable = {}
    for source in sources:
        role = "full" if m == source else "partner_full"
        lookup = centres[stage][m]
        control = lookup["profiles"][lookup["selections"][role]]
        x = np.asarray(control["xyz_box"])
        np.testing.assert_array_equal(x, region[stage]["models"][source]["peaks"]["full"]["xyz_box"])
        if control["bulk_kms"] is None:
            assert control["status"] == "unresolved_spin" and control["local_gas_cells"] == 0
            unavailable[source] = "no_local_gas_velocity"
            continue
        for n,(u,w) in angular.items():
            offsets = RADII[:,None,None]*u[None,:,:]
            samples.append((x+offsets.reshape(-1,3)/units.box_kpc) % 1.)
            fields[source,n] = (u,w,np.asarray(control["bulk_kms"]))
    report = {"H_kms_per_kpc":float(hubble), "epoch":a, "box_cmpc_h":box,
              "velocity_unit_kms":velocity_unit, **{s:{} for s in sources}}
    if unavailable:
        report["unavailable"] = unavailable
    if not samples:
        return report
    with h5py.File(path) as f:
        h = f["header"].attrs
        assert h["nstep_coarse"].item() == r["step"] and h["levelmin"].item() == 8
        np.testing.assert_array_equal([h[k].item() for k in ("aexp","h0","omega_m","boxlen_ini")],
                                      [a,h0,om,box])
        levels, rows, _ = leaf_forces(f, np.concatenate(samples), 8, h["nlevelmax"].item())
        density, velocity, _, _ = read_gas(f, levels, rows, take_cells)
    start = 0
    for (source,n),(u,w,bulk) in fields.items():
        shape = (len(RADII),len(u))
        stop = start+np.prod(shape)
        sl = slice(start,stop)
        v = velocity[sl].reshape(*shape,3)*velocity_unit
        rho = density[sl].reshape(shape)
        area, mass = velocity_means(v, rho, u, w, bulk)
        rest, _ = velocity_means(v, rho, u, w, np.zeros(3))
        np.testing.assert_allclose(area, rest, rtol=0, atol=1.e-12)
        addresses = np.stack([levels[sl],rows[sl]], axis=-1).reshape(*shape,2)
        out = []
        for i,radius in enumerate(RADII):
            out.append(dict(radius_kpc=float(radius), distinct_cells=len(np.unique(addresses[i], axis=0)),
                max_cell_kpc=float(units.box_kpc/2**addresses[i,:,0].min()),
                area_peculiar_kms=float(area[i]), density_peculiar_kms=float(mass[i]),
                area_proper_kms=float(area[i]+hubble*radius),
                density_proper_kms=float(mass[i]+hubble*radius)))
        report[source][str(len(u))] = out
        start = stop
    assert start == len(rows)
    return report


def main():
    test_integral()
    centres = json.loads(Path("centre_rings.json").read_text())
    region = json.loads(Path("region_history.json").read_text())
    results = {}
    for line in Path("snapshots.txt").read_text().splitlines():
        stage, *paths = line.split()
        results[stage] = {}
        for m, path in zip(("l", "q"),paths, strict=True):
            results[stage][m] = measure(Path(path), stage, m, centres, region)
            print(stage,m,"complete",flush=True)
    assert list(results) == ["epoch","resume","extend"]
    with open("spheres.json","x") as output:
        json.dump(results,output,allow_nan=False,indent=2)
        output.write("\n")


if __name__ == "__main__":
    main()
