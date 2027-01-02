"""Measure the symmetric velocity gradient at the z29 gas contraction site."""
import gzip
import json
from pathlib import Path

import numpy as np

from g451_gas_wells import N, lattice
from g451_local_gas import fixed_site
from g451_well_history import load


def strain(block, dx, hubble, unit, radius):
    """Mass-weighted affine fit to proper velocity with a free bulk velocity."""
    xyz, d2, _ = lattice(4)
    sel = d2 <= radius**2
    gas = block[sel, :4]
    m = gas[:, 0]
    if min(dx, hubble, unit) <= 0 or not np.isfinite(gas).all() or (m <= 0).any():
        raise ValueError("bad gas or units")
    x = xyz[sel]*dx
    v = gas[:, 1:4]*unit/m[:, None]/hubble + x
    x -= np.average(x, weights=m, axis=0)
    v -= np.average(v, weights=m, axis=0)
    weight = np.sqrt(m/m.sum())[:, None]
    gradient, _, rank, _ = np.linalg.lstsq(x*weight, v*weight, rcond=None)
    if rank != 3:
        raise ValueError("singular spatial fit")
    values = np.linalg.eigvalsh((gradient+gradient.T)/2)
    scatter = np.linalg.norm((v-x@gradient)*weight)*hubble
    return dict(rates_over_H=values.tolist(), trace_over_H=float(values.sum()),
                residual_rms_kms=float(scatter), radius_kpc=radius*dx)


def main():
    with gzip.open("peaks.json.gz","rt") as f:
        site, = [r for r in json.load(f)["l"] if r["common"] and max(r["rates"]) < 0]
    xyz = site["xyz"]
    assert xyz == [2066,2019,2000]
    result = {}
    for epoch in (39,29):
        for line in Path(f"z{epoch}.txt").read_text().splitlines():
            model, name = line.split()
            origin = np.asarray(xyz)-5
            shape = (11,)*3
            data, meta = load(Path(name), model, origin, shape)
            np.testing.assert_allclose(meta["aexp"],1/(1+epoch),rtol=1.e-11,atol=0)
            row = fixed_site(data,origin,np.ones(shape,bool),meta,xyz)
            if not row["covered"]:
                raise ValueError("site not fully covered")
            if epoch == 29 and model == "l":
                for k in ("rates","density"):
                    np.testing.assert_allclose(row[k],site[k],rtol=1.e-11,atol=0)
            row["fits"] = [strain(data[1:-1,1:-1,1:-1],meta["box_kpc"]/N,
                                  meta["H_kms_kpc"],meta["velocity_unit_kms"],r) for r in (2,4)]
            row["meta"] = meta
            result[f"{model}{epoch}"] = row
    assert set(result) == {"l39","q39","l29","q29"}
    Path("strain.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
