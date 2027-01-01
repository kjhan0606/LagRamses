"""Separate local spin, shear and physical expansion in G451 on a common mesh."""
from multiprocessing import get_context
from pathlib import Path
import json
import sys

import numpy as np

from g451_strain import STEPS, neighbor_map, principal, read, restrict, test, usable

# Each fork reads the same closed-file field buffers. Only compact tables return.
_SHARED = None


def split(v, near, step, h, valid):
    rates, convergence, curl = principal(v, near, step, h, valid, with_curl=True)
    div = 3. - convergence
    # Frobenius norms squared of the antisymmetric, traceless symmetric
    # and isotropic parts of the proper gradient divided by H.
    rotation = .5*np.einsum("ij,ij->i", curl, curl)
    shear = ((rates - div[:, None]/3.)**2).sum(axis=1)
    dilation = div**2/3.
    np.testing.assert_allclose(shear+dilation, (rates**2).sum(axis=1), rtol=1.e-11, atol=1.e-14)
    return rates, div, curl, rotation, shear, dilation


def manufactured():
    test()
    parents = np.indices((2, 2, 2)).reshape(3, -1).T
    _, near = neighbor_map(parents)
    z, y, x = np.indices((16,)*3, dtype=float)
    xyz = np.array([p+16*parents[:, i, None, None, None] for i, p in enumerate((x, y, z))])
    valid = usable(xyz[0], near)
    for a, omega, expansion, squared in [
        (np.zeros((3, 3)), [0, 0, 0], 3, [0, 0, 3]),
        (np.array([[0,-2,3], [2,0,-4], [-3,4,0]]), [8,6,4], 3, [58,0,3]),
        (np.diag([-2.,-2.,-2.]), [0,0,0], -3, [0,0,3]),
        (np.array([[0,4,0], [0,0,0], [0,0,0]]), [0,0,-4], 3, [8,8,3]),
        (np.array([[0,4,0], [4,0,0], [0,0,0]]), [0,0,0], 3, [0,32,3]),
    ]:
        for step in STEPS:
            v = 2*np.einsum("ij,j...->i...", a, xyz) + 7.
            _, div, curl, *parts = split(v, near, step, 2., valid)
            np.testing.assert_allclose(curl, np.broadcast_to(omega, curl.shape))
            np.testing.assert_allclose(div, expansion)
            for p, expected in zip(parts, squared):
                np.testing.assert_allclose(p, expected, atol=1.e-14)
    print("PASS proper expansion, curl signs, simple shear, pure strain, translation", flush=True)


def worker(step):
    fields, near, valid = _SHARED
    result = {}
    for model, row in fields.items():
        density = row["gas"][0][valid]
        rates, div, curl, rot, shear, iso = split(row["gas"][1:], near, step, row["h"]*row["dx"], valid)
        n = len(density)
        assert n and np.isfinite(density).all() and np.all(density > 0)
        weight = density / density.sum()
        volume = div < 0
        compress = rates[:, 0] < 0
        excess = rot > shear+iso
        rec = dict(min_rates=rates.min(axis=0).tolist(), min_trace=float(div.min()),
                   counts=np.bincount((rates<0).sum(axis=1), minlength=4).tolist(),
                   volume_contracting=int(volume.sum()), one_or_more_contracting=int(compress.sum()),
                   rotation_above_total_strain=int(excess.sum()),
                   contracting_with_rotation_excess=int((volume & excess).sum()),
                   rms_spin_over_H=float(np.sqrt(weight @ rot / 2.)),
                   rms_shear_frobenius_over_H=float(np.sqrt(weight @ shear)),
                   rms_isotropic_frobenius_over_H=float(np.sqrt(weight @ iso)),
                   max_spin_over_H=float(np.sqrt(rot.max()/2.)),
                   mass_fraction_volume_contracting=float(weight[volume].sum()),
                   mass_fraction_rotation_above_total_strain=float(weight[excess].sum()))
        result[model] = rec
        del rates, div, curl, rot, shear, iso
    return str(step), result


def main(mode):
    global _SHARED
    assert mode in ("early", "z39") and __debug__
    manufactured()
    parents = np.genfromtxt("parent_cells.csv.gz", delimiter=",", names=True)
    prior = read("matched.json")
    xyz = np.column_stack([parents[k] for k in ("ix", "iy", "iz")]).astype(int)
    xyz = xyz[~np.isin(parents["parent_id"], prior["excluded"])]
    assert len(xyz) == prior["common_parents"] == 2014
    lookup, near = neighbor_map(xyz)
    ref = read("reference.json")["step621"]
    results = {}
    for line in Path("pairs.txt").read_text().splitlines():
        stage, left, right = line.split()
        assert stage not in results and stage in ("step621", "z39")
        assert (left == "q_only") == (mode == "early" and stage == "z39")
        fields, metadata = {}, {}
        for model, source in [('l', left), ('q', right)]:
            if source == "q_only":
                continue
            p = Path(source)
            state = read(p.parents[1]/"summary.json")
            row = restrict(p, model, lookup, len(xyz))
            np.testing.assert_allclose(row['a'], .025 if stage == 'z39' else ref['q']['a'],
                                       rtol=1.e-11, atol=0.)
            metadata[model] = {k:v for k,v in row.items() if k != 'gas'}
            metadata[model].update({k:state[k] for k in ('active_stars','sinks','step')})
            fields[model] = row
        valid = np.logical_and.reduce([usable(f["gas"][0], near) for f in fields.values()])
        _SHARED = (fields, near, valid)
        with get_context('fork').Pool(3) as pool:
            scales = dict(pool.map(worker, STEPS))
        _SHARED = None
        if stage == 'step621':
            assert int(valid.sum()) == ref['centres']
            for step, pair in scales.items():
                for model, data in pair.items():
                    base = ref[model]['scales'][step]
                    for key in ('counts','min_rates','min_trace','volume_contracting'):
                        np.testing.assert_allclose(data[key], base[key], rtol=1.e-12, atol=1.e-14)
        results[stage] = dict(centres=int(valid.sum()), models=metadata, scales=scales)
        print(stage, valid.sum(), [(m, d['min_rates'][0], d['rms_spin_over_H'])
                                   for m,d in scales['1'].items()], flush=True)
        del fields, row
    assert list(results) == (['step621', 'z39'] if mode == 'early' else ['z39'])
    Path('rates.json').write_text(json.dumps(results, indent=2, allow_nan=False)+'\n')


if __name__ == "__main__":
    main(sys.argv[1])
