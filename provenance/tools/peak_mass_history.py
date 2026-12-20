"""Gas mass change inside the same comoving volume, with a paired baryon control."""
import json
from pathlib import Path
import sys

import h5py
import numpy as np

from peak_common_volume import R, VOLUME
from peak_density_growth import snapshot
from peak_eint_gate import reject_negative_internal_energy
from peak_mass_weights import weights
from peak_paired_shells import target, vertex
from peak_seed_force_audit import read
from ramses_snapshot_units import physical_units


def measure(site, mode):
    reference = json.loads(Path("reference.json").read_text())
    assert reference["site"] == site and reference["mode"] == "early"
    centre = vertex(site)
    np.testing.assert_array_equal(centre, reference["centre_l14"])
    assert reference["volume_l14"] == VOLUME and reference["cdm"]["fixed_inside_clear"]
    step, epoch = {"early": (8, target), "late": (160, .011699877790578905),
                   "320": (320, .01387312356273937)}[mode]
    data = {m+"_ic": read(m, site, centre).astype(float) for m in "ql"}
    scale = {}
    for m in "qnl":
        root = Path(site, m)
        reject_negative_internal_energy((root/f"rank_{i}.log").read_text()
                                        for i in range(8 if m == "l" else 16))
        index = 2 if step == 160 and m == "q" else 1
        if step == 320:
            index = {"q": 3, "n": 2, "l": 1}[m]
        from peak_density_growth import snapshot_number
        index = snapshot_number(site, m, step, index)
        a, data[m] = snapshot(m, index, step, root=root, centre=centre)
        np.testing.assert_allclose(a, epoch, rtol=1e-10, atol=0)
        path = root/f"output_{index:05d}"/f"data_{index:05d}.h5"
        with h5py.File(path) as f:
            header = f["header"].attrs
            box,h0,om,ob = [header[k].item() for k in ("boxlen_ini","h0","omega_m","omega_b")]
            units = physical_units(path, a, box, h0, om)
            scale[m] = units.mass_msun*(ob/om)*VOLUME/8**14
        seed = "l" if m == "l" else "q"
        np.testing.assert_allclose(scale[m],reference["gas"][seed]["mean_density_mass_msun"],
                                   rtol=1e-10,atol=0)
    np.testing.assert_allclose(scale["q"],scale["n"],rtol=1e-13,atol=0)

    def integrate(order):
        w, error = weights(R, 64, order)
        assert w.min() >= 0 and abs(error) < 1.e-4
        np.testing.assert_allclose(w.sum(),1,rtol=1.e-13)
        def avg(x):
            return (w*x).sum()
        d = {k: avg(v) for k,v in data.items()}
        if step == 8:
            for k in "ql":
                entry = reference["gas"][k]
                # The reference stores d16 and d16 - d8.
                value = entry["contrast"] - (entry["quadrature_shift"] if order == 8 else 0.)
                np.testing.assert_allclose(d[k],value,atol=1e-15,rtol=0)
        seed = {m: scale[m]*(1+d[m+"_ic"]) for m in "ql"}
        final = {m: scale[m]*(1+d[m]) for m in "qnl"}
        # Subtract the fields before integrating small differences.
        change = {m: scale[m]*avg(data[m]-data[("l" if m=="l" else "q")+"_ic"]) for m in "qnl"}
        gravity = scale["q"]*avg(data["q"]-data["n"])
        gap = final["l"]-final["q"]
        initial = seed["l"]-seed["q"]
        other = change["l"]-change["n"]
        np.testing.assert_allclose([gravity,gap],[change["q"]-change["n"],initial+other-gravity],
                                   rtol=1.e-12,atol=1.e-5)
        return dict(initial_msun=seed, final_msun=final, change_msun=change,
                    lcdm_minus_q_msun=gap, initial_gap_msun=initial,
                    lcdm_minus_newton_change_msun=other, q_minus_newton_msun=gravity,
                    numerical_mean_mass_difference_msun=scale["l"]-scale["q"])
    return dict(site=site,aexp=epoch,step=step,radius_ckpc_h=R*100000/2**14,
                coarse=integrate(8),fine=integrate(16))


if __name__ == "__main__":
    print(json.dumps(measure(*sys.argv[1:]),indent=2,allow_nan=False))
