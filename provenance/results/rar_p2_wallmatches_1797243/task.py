"""Photometric feasibility of a differential RAR test in seven WALLABY fields."""
import json
from itertools import combinations
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, ".")
from fixed import KPC, ARCSEC, PRIORS, nfw, read, write


def contrast(vel, a, b):
    return 2*np.log10(vel[:, b]/vel[:, a])+np.log10((a+.5)/(b+.5))


with np.load("force.npz", allow_pickle=False) as z:
    forces = {k: z[k] for k in z.files}
op = np.load("operator.npz", allow_pickle=False)
selection = read("selection")
x = np.r_[0., forces["radius"]]
details, summary, fields = [], [], []
for i in range(7):
    meta = [t for t in selection if int(t["index"]) == i]
    assert {t["prior"] for t in meta} == set(PRIORS)
    name, tag, n = meta[0]["name"], meta[0]["batch"], int(meta[0]["rings"])
    assert all((t["name"], t["batch"], int(t["rings"])) == (name, tag, n) for t in meta)
    order = json.loads(Path(tag+"-contract.json").read_text())["candidate_order"]
    raw = np.load(tag+"-draws.npz", allow_pickle=False)
    radial, radius, view, adj = [op[k+str(i)] for k in ("radial", "radius", "view", "adj")]
    assert radial.min() > 0 and radial.max() <= x[-1]
    beam = np.median(radius/radial)
    np.testing.assert_allclose(radius, radial*beam)
    centers = np.arange(n)+.5
    assert centers[-1] <= x[-1] and adj.shape == (n, len(radius))
    nominal = op["ref"+str(i)]
    previous = [v for v in read("response") if v["name"] == name]
    np.testing.assert_array_equal([int(t["ring"]) for t in previous], np.arange(n))
    np.testing.assert_allclose(nominal.sum(axis=1), 0., atol=1.e-10)
    np.testing.assert_allclose(adj.sum(axis=1), [float(t["monopole"]) for t in previous], atol=1.e-10)
    np.testing.assert_allclose((adj@view)/(nominal@view), [float(t["gain"]) for t in previous], atol=1.e-10)
    # Assume a known systemic velocity. Normalize each dipole by its response to flat rotation.
    assert min(adj@view) > 0 and min(nominal@view) > 0
    W = adj*view/(adj@view)[:, None]
    W0 = nominal*view/(nominal@view)[:, None]
    np.testing.assert_allclose(W.sum(axis=1), 1., atol=1.e-10)
    grid = {}
    for prior in PRIORS:
        key = str(i)+"_"+prior
        prefix = f"candidate{order.index(name)}_{prior}_"
        d, mass, conc = [raw[prefix+k] for k in ("distance_mpc", "halo_mass_msun", "concentration")]
        assert len(d) == 4096
        R = raw[prefix+"radius_kpc"]
        np.testing.assert_allclose(R, d[:, None]*centers*beam*1.e3/ARCSEC, rtol=1.e-10)
        for mesh in ("base", "fine"):
            vals = [np.r_[0., v] for v in forces[key+"_"+mesh]]
            b, q = [np.interp(centers, x, v) for v in vals]
            radial_b, radial_q = [np.interp(radial, x, v)*KPC/1.e6 for v in vals]
            assert min(b.min(), q.min(), radial_b.min(), radial_q.min()) > 0
            vcQ = np.sqrt(R*q*KPC/1.e6)
            vcL = np.sqrt(R*b*KPC/1.e6+nfw(mass, conc, R))
            fitQ, fitL = np.empty_like(vcQ), np.empty_like(vcL)
            for j in range(0, len(d), 64):
                sl = slice(j, j+64)
                r = d[sl, None]*radius*1.e3/ARCSEC
                fitQ[sl] = np.sqrt(r*radial_q)@W.T
                fitL[sl] = np.sqrt(r*radial_b+nfw(mass[sl], conc[sl], r))@W.T
            assert min(fitQ.min(), fitL.min()) > 0
            altQ = np.sqrt(radial*radial_q)@W0.T
            for a, c in combinations(range(n), 2):
                bar = np.log10(b[c]/b[a])
                physical = R[:, c]-R[:, a] >= 2.
                outer = physical & (R[:, a] > 7.)
                usable = physical & (abs(bar) <= .03)
                Dq, Dl, Pq, Pl = [contrast(v, a, c) for v in (vcQ, vcL, fitQ, fitL)]
                np.testing.assert_allclose(Dq, np.log10(q[c]/q[a]), atol=1.e-12)
                assert np.ptp(Pq) < 1.e-10
                record = dict(name=name, prior=prior, mesh=mesh, inner=a+.5, outer=c+.5,
                              kpc_a=np.median(R[:, a]), kpc_b=np.median(R[:, c]),
                              separated=physical.mean(), external=outer.mean(), bar=bar,
                              Q=np.median(Dq), NFW=np.median(Dl), proj_Q=np.median(Pq),
                              smooth_light_Q=contrast(altQ[None, :], a, c)[0],
                              proj_NFW=np.median(Pl), proj_NFW16=np.quantile(Pl, .16),
                              proj_NFW84=np.quantile(Pl, .84), Q_positive=int(Pq[0]>0),
                              opposite=np.mean(usable & outer & (Pq > 0) & (Pl < 0)))
                grid.setdefault((a, c), []).append(record)
                details.append(record)
    local = []
    for (a, c), group in grid.items():
        assert len(group) == 4
        matches = max(abs(t["bar"]) for t in group)
        local.append(dict(name=name, inner=a+.5, outer=c+.5, gap=c-a, limit=matches,
                          best=min(abs(t["bar"]) for t in group), matches=int(matches <= .03),
                          separated_min=min(t["separated"] for t in group),
                          outer_min=min(t["external"] for t in group),
                          opposite_min=min(t["opposite"] for t in group),
                          Q_min=min(t["proj_Q"] for t in group), Q_max=max(t["proj_Q"] for t in group),
                          L_min=min(t["proj_NFW"] for t in group), L_max=max(t["proj_NFW"] for t in group)))
    summary.extend(local)
    fields.append(dict(name=name, beam=beam, rings=n, pairs=len(local),
                       any_match=sum(t["best"] <= .03 for t in local),
                       both_match=sum(t["matches"] for t in local),
                       min_limit=min(t["limit"] for t in local),
                       min_limit_2beam=min(t["limit"] for t in local if t["gap"] >= 2)))
    print(name, fields[-1], flush=True)
    raw.close()
write("predictions", details)
write("summary", summary)
write("selection_check", fields)
print("WALLABY_PHOTOMETRY_VERIFIED")
