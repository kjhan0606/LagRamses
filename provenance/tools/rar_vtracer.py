"""Check how tracer weighting changes the NGC 2403 vertical force test."""
from itertools import product
from pathlib import Path
import csv
import json

import numpy as np
from scipy.special import roots_legendre

from rar_isoquad import Sphere, input_disc, points, write
from rar_vwindow import limit

WIDTH = 0.5
SCALES = ((np.inf, np.inf), *product((1., 2., 4.), (.15, .30, .60, 1.20)))
DISC_MODELS = list(product((.8, .9, 1., 1.1, 1.2), (.1, .2, .4, .8), (.5, .6, .7)))
BARYON_MODELS = np.array([model[2] != .6 for model in DISC_MODELS])


def aperture(r_center, z_center, order):
    nodes, weights = roots_legendre(order)
    offsets = nodes * WIDTH / 2.
    radius, height = np.broadcast_arrays(r_center+offsets[:, None], z_center+offsets[None, :])
    volume = (weights[:, None]*weights[None, :]*radius).ravel()
    radius, height = radius.ravel(), height.ravel()
    tracer = np.stack([volume*np.exp(-(radius-r_center)/hr-(height-z_center)/hz)
                       for hr, hz in SCALES])
    # The statistic is mean restoring acceleration divided by mean height.
    tracer /= (tracer @ height)[:, None]
    np.testing.assert_allclose(tracer @ height, 1., rtol=0., atol=2e-14)
    return radius, height, tracer


def metric(total, bar, pairs, family):
    qp, qq = pairs
    tp, tq = total[:, 0, qp], total[:, 1, qq]
    bp, bq = bar[BARYON_MODELS, 0, qp], bar[BARYON_MODELS, 1, qq]
    yp, yq = tp[:, None]-bp[None, :], tq[:, None]-bq[None, :]
    signed = yp-yq
    if min(yp.min(), yq.min(), total.min()) <= 0.:
        raise ValueError("Nonpositive vertical force or excess")
    return dict(family=family, outer_weight=qp, inner_weight=qq, comparisons=len(yp)*len(yq[0]),
                signed_min=float(signed.min()),
                least_fraction=float(np.min(signed/yp)),
                fractional_force_shift=float(np.min(signed/(tp[:, None]+tq[:, None]))))


def main():
    tags, radii, heights = points()
    i = 2*tags.index("0.6")
    r, z = radii[i:i+2], heights[i:i+2]
    # For arbitrary positive tracer distributions on the two supports,
    # impose the pointwise ordering at every same-azimuth pair.
    support_floor = np.sqrt(((z[1]+WIDTH/2.)**2-(z[0]-WIDTH/2.)**2) /
                            ((r[0]-WIDTH/2.)**2-(r[1]+WIDTH/2.)**2))
    uniform_floor = limit(*r, *z, WIDTH)
    make = input_disc()
    cfg = Path("provenance/results/rar_ngc2403_fr02_recovery_20261108/gate512/source_contract.json")
    hstar = json.loads(cfg.read_text())["stellar_scaleheight_kpc"]
    with Path("reference_bounds.csv").open() as stream:
        prior = {int(row["setting"]): row for row in csv.DictReader(stream)
                 if row["tag"]=="0.6" and row["width"]=="0.5" and row["order"]=="32"
                 and row["stars"]=="True"}
    rows = []
    for setting, lmax, nmu in ((3, 256, 384), (2, 512, 768)):
        solver = Sphere(lmax, nmu, 1024)
        orders = (16, 32)
        apertures = {order: [aperture(R, Z, order) for R, Z in zip(r,z)] for order in orders}
        shape = (len(DISC_MODELS), 2, len(SCALES))
        total = {order: np.empty(shape) for order in orders}
        bar = {order: np.empty(shape) for order in orders}
        for j, (factor,h,ml) in enumerate(DISC_MODELS):
            baryons = solver.newton(make(h,ml,factor*hstar))
            excess = solver.excess(baryons)
            for order, windows in apertures.items():
                for k, (R,Z,weights) in enumerate(windows):
                    b = solver.force(baryons,R,Z)[1]
                    t = b+solver.force(excess,R,Z)[1]
                    bar[order][j,k], total[order][j,k] = weights @ b, weights @ t
        for order in orders:
            families = [((0,0),"uniform")]
            families += [(pair,"same_tracer") for pair in zip(range(1,len(SCALES)),range(1,len(SCALES)))]
            families += [(pair,"independent_tracers") for pair in product(range(1,len(SCALES)),repeat=2)]
            for pair,family in families:
                row = metric(total[order],bar[order],pair,family)
                if family=="uniform" and order==32:
                    ref = prior[setting]
                    np.testing.assert_allclose(row["least_fraction"],float(ref["fraction"]),
                                               rtol=0.,atol=2e-10)
                    np.testing.assert_allclose(100.*row["fractional_force_shift"],float(ref["precision_pct"]),
                                               rtol=0.,atol=2e-8)
                rows.append(dict(setting=setting,order=order,**row))
        print("Finished angular setting",setting,flush=True)
    write("bounds",rows)
    summary = {"annulus_centres_kpc": list(zip(r.tolist(),z.tolist())),
               "full_width_kpc":WIDTH, "uniform_q_floor":float(uniform_floor),
               "arbitrary_support_q_floor":float(support_floor),
               "tracer_length_pairs_kpc": [list(s) for s in SCALES[1:]],"worst":{}}
    for setting, order in product((2,3),(16,32)):
        for family in ("uniform","same_tracer","independent_tracers"):
            subset = [row for row in rows if (row["setting"],row["order"],row["family"])==(setting,order,family)]
            summary["worst"][f"{setting}_{order}_{family}"] = min(
                subset,key=lambda row:row["fractional_force_shift"])
    Path("summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
