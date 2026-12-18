"""Mass-weighted gas energy split on native 2x2x2 groups at a common epoch."""
from pathlib import Path
import json

import h5py
import numpy as np
from ramses_snapshot_units import physical_units, M_PER_KPC


def energy(key):
    root = Path(key)
    report = json.loads((root/"summary.json").read_text())
    saved = report["saved"]
    path = root/"output_00001/data_00001.h5"
    a = saved["aexp"]
    np.testing.assert_allclose(a, .020007157295234, rtol=1e-11)
    units = physical_units(path, a, saved["boxlen_ini"], saved["h0"], saved["omega_m"])
    speed = units.box_kpc*M_PER_KPC/units.time_seconds/1000
    assert "gamma=1.6666666666666667" in (root/"effective.nml").read_text()
    size = 256**3
    totals = np.zeros(7)
    with h5py.File(path) as h:
        flags = h["amr/level_8/son_flag"]
        assert flags.size == size and not np.any(flags[:])
        gas = h["hydro/level_8"]
        for start in range(0,size,2**18):
            state = np.stack([gas[f"uold_{j}"][start:start+2**18].reshape(-1,8) for j in range(1,6)])
            assert state.dtype.itemsize == 8 and np.isfinite(state).all()
            rho, p, total = state[0], state[1:4], state[4]
            assert rho.min()>0
            v = p/rho
            kinetic = .5*np.sum(p*v,axis=0)
            thermal = total-kinetic
            assert thermal.min()>0
            m = rho.sum(axis=1)
            bulk = p.sum(axis=2)/m
            coherent = .5*m*np.sum(bulk**2,axis=0)
            internal = .5*np.sum(rho*(v-bulk[:,:,None])**2,axis=(0,2))
            np.testing.assert_allclose(coherent+internal,kinetic.sum(axis=1),rtol=1e-12,atol=0)
            heat = thermal.sum(axis=1)
            fast = 2*internal > (10/9)*heat
            totals += np.array([m.sum(), total.sum(), kinetic.sum(), heat.sum(), coherent.sum(),
                                internal.sum(), m[fast].sum()])/size
    mass, total, kin, heat, aligned, small, fast_mass = totals
    expected = report["energy"] if key.startswith("l") else report["energy_code"]
    np.testing.assert_allclose([mass,total],[saved["gas_mass_code"],expected],rtol=1e-9,atol=0)
    np.testing.assert_allclose(total,aligned+small+heat,rtol=1e-12,atol=0)
    return dict(steps=report["steps"],a=a,oct_width_kpc=units.box_kpc/128,
                rms_kms=speed*np.sqrt(2*kin/mass),within_oct_rms_kms=speed*np.sqrt(2*small/mass),
                sound_rms_kms=speed*np.sqrt(10/9*heat/mass),within_fraction_kinetic=small/kin,
                mass_fraction_above_sound=fast_mass/mass,
                energy_km2_s2={k:e*speed**2/mass for k,e in zip(("total","bulk","within","thermal"),
                                                               (total,aligned,small,heat),strict=True)})


if __name__ == "__main__":
    data = {key:energy(key) for key in ("q","n","l","qfine","lfine")}
    for key, row in data.items():
        np.testing.assert_allclose(row["oct_width_kpc"],data["q"]["oct_width_kpc"],rtol=1e-10)
    print(json.dumps(data,indent=2,allow_nan=False))
