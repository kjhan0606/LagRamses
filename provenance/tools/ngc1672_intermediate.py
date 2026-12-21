"""Predict the speeds between the three rings used to fit the fixed NFW halo."""
import csv
import json
from pathlib import Path

import numpy as np
from ngc1672_warp import I0, tilt
from ngc2403_external_halo import dm_v2, halo_structure, M_PER_KPC


def load(case):
    with Path(case, "ring_fields.csv").open() as stream:
        rows = list(csv.DictReader(stream))
    radii = np.array([int(row["radius_arcsec"]) for row in rows])
    np.testing.assert_array_equal(radii, [120,136,152,168,184])
    return [np.array([float(row[key]) for row in rows])
            for key in ("newton_ms2", "qumond_ms2")]


reference = json.loads(Path("witness.json").read_text())
fitted = reference["cases"]["candidate"]
mass = fitted["witness_m200_msun"]
concentration = fitted["witness_c200"]
arcsec = np.arange(120,185,16)
r = arcsec * np.pi/(180*3600)*19400
flat_b, flat_q = load("flat")
warped_b, _ = load("warped")
v2_unit = r*M_PER_KPC/1.e6
q = np.sqrt(flat_q*v2_unit)*np.sin(I0)
r200, _ = halo_structure(mass,0.)
halo = np.sqrt(warped_b*v2_unit + dm_v2(r,mass,r200,concentration))
h = halo*np.sin(I0 + tilt(arcsec,.6175))
with Path("flat/forces.csv").open() as stream:
    mesh = int(next(csv.DictReader(stream))["mesh"])
if mesh==512:
    with Path("flat_reference.csv").open() as stream:
        row, = (t for t in csv.DictReader(stream) if t["case"]=="measured"
                and float(t["stellar_offset"])==0 and float(t["concentration_offset"])==0)
    assert int(row["mesh"])==mesh
    for field,prefix in [(flat_b,"b"),(flat_q,"q")]:
        np.testing.assert_allclose(field[::2],[float(row[f"{prefix}_{a}_ms2"]) for a in arcsec[::2]],
                                   atol=0,rtol=1.e-10)
else:
    assert mesh==768
    np.testing.assert_allclose(q[::2], reference["reference_q_los_kms"], atol=1.e-6, rtol=0)
    np.testing.assert_allclose(h[::2], fitted["witness_los_kms"], atol=1.e-6, rtol=0)
assert np.isfinite([q,h]).all()
print(json.dumps(dict(mesh=mesh,mass_msun=mass, c200=concentration, distance_mpc=19.4,
    angles_arcsec=arcsec.tolist(), original_rings_arcsec=arcsec[::2].tolist(),
    intermediate_rings_arcsec=arcsec[1::2].tolist(), qumond_kms=q.tolist(),
    warped_nfw_kms=h.tolist(), nfw_minus_qumond_kms=(h-q).tolist(),
    scope="Fixed halo, two fixed source geometries, projected equivalent circular speeds"),
    indent=2, allow_nan=False))
