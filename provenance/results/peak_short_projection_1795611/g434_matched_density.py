"""Compare conserved gas density on a shared periodic mesh at the same scale factor."""
import argparse
import json
from pathlib import Path

import h5py
import numpy as np
from scipy.fft import rfftn
from scipy.io import FortranFile

from lcdm_g434_mode_pairs import EDGES, N, gas_zero_mode, metrics, parent_modes
from rar_zoom_source import leaf_grid


def grafic_density(path):
    """Read GRAFIC z-planes and transpose them to the native HDF5 x-y-z order."""
    with FortranFile(path, "r") as stream:
        header = stream.read_record(np.uint8)
        if header.size != 48 or tuple(header[:12].view("<i4")) != (N, N, N):
            raise ValueError("Expected the registered GRAFIC level-8 box")
        dx, x, y, z, a, om, ol, h0, ob = map(float, header[12:].view("<f4"))
        if (not np.isfinite([dx, x, y, z, a, om, ol, h0, ob]).all()
                or not 0 < ob <= om or not np.isclose(a, .01, rtol=1.e-7)):
            raise ValueError("Invalid early GRAFIC epoch or background")
        planes = np.empty((N, N, N), dtype=np.float64)
        for plane in planes:
            plane[:] = stream.read_reals("<f4").reshape(N, N)
    mean = gas_zero_mode(planes)
    if not mean["consistent_with_zero"]:
        raise ValueError(f"Parent GRAFIC mean does not close: {path}")
    return planes.T.copy(), dict(aexp=a, omega_m=om, omega_b=ob, h0=h0,
                                 cell_mpc=dx, origin_mpc=[x,y,z], mean=mean["mean_delta"])


def snapshot_density(path):
    with h5py.File(path) as h:
        attrs = h["header"].attrs
        a, om, ob, box, code_box, h0 = (
            float(np.asarray(attrs[key]).item())
            for key in ("aexp","omega_m","omega_b","boxlen_ini","boxlen","h0"))
        level, boundary = (int(np.asarray(attrs[key]).item()) for key in ("levelmin","nboundary"))
        if level != 8 or code_box != 1 or boundary != 0 or not 0 < ob <= om*(1.+1.e-6):
            raise ValueError("Expected the same full periodic level-8 box and hydro units")
        mass = leaf_grid(h, np.zeros(3,dtype=int), level, N)
        gas_mass = float(mass.sum())
        np.testing.assert_allclose(gas_mass, ob/om, rtol=3.e-6, atol=0)
    return mass/(gas_mass/N**3)-1., dict(aexp=a, omega_m=om, omega_b=ob,
                                         boxlen_ini=box, h0=h0, gas_mass_code=gas_mass)


def report(standard_ic, qumond_ic, standard_snap, qumond_snap,
           *, expected_aexp=.0101527461384041):
    initial = [grafic_density(path) for path in (standard_ic, qumond_ic)]
    evolved = [snapshot_density(path) for path in (standard_snap, qumond_snap)]
    for (_, raw), (_, saved) in zip(initial, evolved, strict=True):
        for key in ("omega_m","omega_b","h0"):
            np.testing.assert_allclose(raw[key], saved[key], rtol=2.e-6, atol=0)
    for key in ("origin_mpc","cell_mpc","h0"):
        np.testing.assert_allclose(initial[0][1][key], initial[1][1][key], rtol=2.e-6, atol=0)
    for key in ("aexp","boxlen_ini","h0"):
        np.testing.assert_allclose(evolved[0][1][key], evolved[1][1][key], rtol=1.e-9, atol=0)
    if not np.isclose(evolved[0][1]["aexp"], expected_aexp, rtol=1.e-10, atol=0):
        raise ValueError("Unexpected endpoint for the matched Group 434 comparison")
    mask, weights, radius, _, _ = parent_modes()

    def transform(pair):
        return [rfftn(field,workers=1)[mask]/N**3 for field, _ in pair]

    si, qi = transform(initial)
    se, qe = transform(evolved)
    rows = []
    for low, high in zip(EDGES[:-1], EDGES[1:]):
        use = (radius >= low) & (radius < high)
        pairings = dict(initial_qumond_over_lcdm=(qi,si), endpoint_qumond_over_lcdm=(qe,se),
                        lcdm_endpoint_over_parent_ic=(se,si), qumond_endpoint_over_parent_ic=(qe,qi))
        summary = {label:metrics(a[use],b[use],weights[use]) for label,(a,b) in pairings.items()}
        rows.append(dict(mode_radius=[int(low),int(high)], full_modes=int(weights[use].sum()), **summary))
    return dict(grid=N, initial=[x[1] for x in initial], endpoint=[x[1] for x in evolved],
                order=["LCDM","QUMOND"], shells=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("lcdm_ic","qumond_ic","lcdm_snapshot","qumond_snapshot","output"):
        parser.add_argument(name,type=Path)
    parser.add_argument("--expected-aexp", type=float, default=.0101527461384041)
    args = parser.parse_args()
    data = report(args.lcdm_ic,args.qumond_ic,args.lcdm_snapshot,args.qumond_snapshot,
                  expected_aexp=args.expected_aexp)
    with args.output.open("x") as target:
        json.dump(data,target,indent=2,allow_nan=False)
        target.write("\n")
