"""Separate peculiar kinetic and thermal energy in paired G451 outputs."""
import json
from pathlib import Path

import h5py
import numpy as np

from lcdm_g205_spatial_refinement_z49 import CHILD_BITS, grid_parent_coordinates
from ramses_snapshot_units import M_PER_KPC, physical_units


def selection():
    cells = np.genfromtxt("parent_cells.csv.gz", names=True, delimiter=",")
    xyz = np.column_stack([cells[k] for k in ("ix", "iy", "iz")]).astype(int)
    assert len(cells) == 2015 and np.all((xyz >= 0) & (xyz < 256))
    lookup = np.zeros((256,)*3, dtype=np.int8)
    lookup[tuple(xyz.T)] = 1 + cells["intersection"]
    assert np.count_nonzero(lookup) == 2015 and (lookup == 2).sum() == 175
    return lookup


def summary(moment, gamma, velocity_unit):
    vol, mass, px, py, pz, kinetic, thermal, energy = moment.tolist()
    np.testing.assert_allclose(energy, kinetic+thermal, rtol=2.e-12, atol=0)
    bulk_square = (px**2+py**2+pz**2)/mass**2
    variance = 2*kinetic/mass - bulk_square
    assert variance > 0 and thermal > 0
    cs_square = gamma*(gamma-1)*thermal/mass
    return dict(volume_code=vol, mass_code=mass, energy_code=energy,
                thermal_code=thermal, kinetic_code=kinetic, thermal_fraction=thermal/energy,
                bulk_kms=bulk_square**.5*velocity_unit, rms_peculiar_kms=(2*kinetic/mass)**.5*velocity_unit,
                rms_relative_kms=variance**.5*velocity_unit,
                rms_sound_kms=cs_square**.5*velocity_unit,
                relative_to_sound=(variance/cs_square)**.5)


def measure(path, lookup, model, expected):
    root = path.parents[1]
    gamma, = [float(line.split("=")[1].replace("d", "e"))
              for line in (root/"effective.nml").read_text().splitlines()
              if line.strip().startswith("gamma=")]
    np.testing.assert_allclose(gamma, 5/3, rtol=1.e-14, atol=0)
    given = json.loads((root/"summary.json").read_text())
    assert given["model"] == model and not any(given[k] for k in ("active_stars","sinks","cumulative_births"))
    sums = np.zeros((3,8))
    leaf_count = 0
    min_specific = np.inf
    with h5py.File(path, "r") as f:
        h = f["header"].attrs
        a, width, h0, om, ob = [h[k].item() for k in ("aexp","boxlen_ini","h0","omega_m","omega_b")]
        assert h["nstep_coarse"].item() == given["step"] and h["levelmin"].item() == 8
        np.testing.assert_allclose(a, given["aexp"], rtol=1.e-12, atol=0)
        units = physical_units(path, a, width, h0, om)
        velocity_unit = units.box_kpc*M_PER_KPC/units.time_seconds/1000
        for lev in range(8, h["nlevelmax"].item()+1):
            key = f"level_{lev}"
            if key not in f["amr"]:
                continue
            mesh, gas = f["amr"][key], f["hydro"][key]
            for i in range(0, len(mesh["xg_1"]), 32768):
                octs, sl = slice(i, i+32768), slice(i*8, (i+32768)*8)
                flag = mesh["son_flag"][sl]
                assert np.all((flag == 0) | (flag == 1))
                ids = np.flatnonzero(flag == 0)
                if not len(ids):
                    continue
                leaf_count += len(ids)
                parent = grid_parent_coordinates(np.column_stack(
                    [mesh[f"xg_{j}"][octs] for j in (1,2,3)]), lev)
                base = (2*parent[ids//8] + CHILD_BITS[ids%8]) >> (lev-8)
                label = lookup[tuple(base.T)]
                d, px, py, pz, e = [gas[f"uold_{j}"][sl][ids] for j in range(1,6)]
                assert np.all(d > 0)
                k = .5*(px**2+py**2+pz**2)/d
                thermal = e-k
                assert np.isfinite(e).all() and np.all(thermal > 0)
                min_specific = min(min_specific, float((thermal/d).min()))
                for n, values in enumerate((None,d,px,py,pz,k,thermal,e)):
                    sums[:,n] += np.bincount(label, weights=values, minlength=3)/8**lev
        header = {k:h[k].item() for k in ("const","epot_tot_old","epot_tot_int")}
    assert leaf_count == given["leaves"]
    result = dict(z=1/a-1, aexp=a, step=given["step"], leaves=leaf_count, header=header,
                  min_specific_thermal_km2_s2=min_specific*velocity_unit**2)
    for n, (name, count) in enumerate((("box", 256**3), ("full", 2015), ("intersection", 175))):
        row = summary(sums[n:].sum(axis=0), gamma, velocity_unit)
        assert row["volume_code"] == count/256**3
        if name == "box":
            np.testing.assert_allclose(row["mass_code"], given["gas_mass_box"], rtol=1.e-11, atol=0)
        else:
            ratio = row["mass_code"] / row["volume_code"] * (om/ob)
            np.testing.assert_allclose(ratio, expected[name]["density_over_mean"], rtol=1.e-11, atol=0)
        result[name] = row
    return result
