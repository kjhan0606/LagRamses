"""Mass transport in the same union of initial parent cells before and after zooming."""
import csv
import json
from pathlib import Path

import numpy as np

from qumond_peak_zoom_registration import cube, FIELDS
from ramses_snapshot_units import M_PER_KPC, CRITICAL_DENSITY_H1

zoom = Path("zoom")
registration = json.loads((zoom/"summary.json").read_text())
with open("apertures.tsv") as f:
    reference = {int(a["radius_cells"]): a for a in csv.DictReader(f, delimiter="\t")
                 if a["sample_signs"] == registration["site"]}
target = np.array(registration["original_xyz"])
shift = np.array(registration["shift_xyz"])


def flux(data, centre, step, radius, h, marker):
    # Integrate over all subcells of each selected parent voxel, without changing its boundary.
    offsets = np.indices((2*radius+1,)*3).reshape(3,-1).T-radius
    inside = offsets[np.sum(offsets**2, axis=1)<=radius**2]
    sub = np.indices((step,)*3).reshape(3,-1).T
    index = ((inside[:,None,:]*step + sub) + centre).reshape(-1,3)
    assert np.all(index>=1) and np.all(index<np.array(data.shape[:3])-1)
    local = data[tuple(index.T)]
    density = 1+local[:,0]
    velocity = local[:,1:]
    bulk = density @ velocity / density.sum()
    boundary = np.zeros(data.shape[:3], bool)
    boundary[tuple(index.T)] = True
    sums = np.zeros(2)
    for axis in range(3):
        for sign in (-1,1):
            nb = index.copy()
            nb[:,axis] += sign
            if marker is not None:
                assert np.all(marker[tuple(nb.T)] == 1) and np.all(marker[tuple(index.T)] == 1)
            other = data[tuple(nb.T)]
            # Centred divergence and independent sum of external face fluxes.
            v = (1+other[:,0])*(other[:,axis+1]-bulk[axis])
            u = density*(velocity[:,axis]-bulk[axis])
            external = ~boundary[tuple(nb.T)]
            sums -= sign*.5*np.array([v.sum(), (u+v)[external].sum()])
    np.testing.assert_allclose(*sums, atol=1e-10, rtol=1e-11)
    cell = h[3]*h[7]
    mass = density.sum()*CRITICAL_DENSITY_H1*(h[10]/100)**2*h[11]*h[3]**3
    rate = sums[0]/len(index)*365.25*86400*1e6/(cell*M_PER_KPC)
    # Use physical kpc and peculiar km/s. Offsets relative to the aperture
    # centre exclude a large arbitrary origin from the angular momentum.
    x = (index-centre+.5-step/2) * (cell*1000)
    dx = x-np.average(x, axis=0, weights=density)
    j = np.average(np.cross(dx, velocity-bulk), axis=0, weights=density)
    assert np.isfinite(j).all()
    return float(mass), float(rate), j


compact = max(map(int,registration["levels"])) == 14
if compact:
    assert registration["radius_parent_cells"] == 3
    sites = {"l_PP": [210, 232, 191], "q_PP": [244, 168, 81]}
    np.testing.assert_array_equal(target, sites[registration["site"]])
    np.testing.assert_array_equal(((target+shift)%256+.5)/256, registration["shifted_box"])
    assert registration["levels"]["14"]["inner_cells"] == 33*64**3
radii = (2,) if compact else (2,4)
report = []
for model in "ql":
    for level in [0, *sorted(map(int, registration["levels"]))]:
        root = zoom/"parent" if level==0 else zoom
        folder = root/model/f"ics/level_{max(level,8):03d}"
        gas = []
        for name in FIELDS:
            field, h = cube(folder/name)
            gas.append(field.T)
        data = np.stack(gas, axis=-1).astype(float)
        marker = cube(folder/"ic_refmap")[0].T if level else None
        step = 2**(max(8,level)-8)
        start = ((target+(shift if level else 0))%256)*step - np.rint(np.array(h[4:7])/h[3]).astype(int)
        for radius in radii:
            mass, rate, j = flux(data, start, step, radius, h, marker)
            ref = reference[radius]
            initial = [float(ref[f"gas_{model}_msun"]), float(ref[f"rate_{model}_per_myr"])]
            if not level:
                np.testing.assert_allclose([mass,rate], initial, rtol=2e-7, atol=0)
            report.append(dict(model=model, level=level or "parent", radius=radius,
                               mass_msun=mass, mean_contrast_rate_per_myr=rate,
                               ratio_to_parent=rate/initial[1], j_kpc_kms=j.tolist(),
                               j_norm=float(np.linalg.norm(j))))
        del data, gas
if Path("prior.json").exists():
    before = json.loads(Path("prior.json").read_text())
    old = {(x["model"],x["level"],x["radius"]):x for x in before}
    if compact:
        assert len(old)==len(before)==28 and len(report)==16
        old = {k:v for k,v in old.items() if k[-1]==2}
        assert len(old)==14
    else:
        assert len(old)==16 and len(report)==28
    for entry in report:
        match = old.pop((entry["model"],entry["level"],entry["radius"]),None)
        if match is not None:
            entry["rate_over_shallow"] = entry["mean_contrast_rate_per_myr"]/match["mean_contrast_rate_per_myr"]
            if entry["level"] == "parent":
                np.testing.assert_allclose(entry["rate_over_shallow"],1,rtol=0,atol=1e-12)
    assert not old
print(json.dumps(report, indent=2, allow_nan=False))
