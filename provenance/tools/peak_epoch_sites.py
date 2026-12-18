"""Signed radial acceleration and vector alignment at frozen Eulerian sites."""
import csv
import json
from pathlib import Path
import runpy
import numpy as np
from g434_matched_density import snapshot_density
from peak_uniform_force import forces

# Replay the LCDM reconstruction and the two native energy checks.
def lcdm():
    state = runpy.run_path(str(Path(__file__).with_name("peak_lcdm_tidal.py")))
    return state["t"], state["b"], state["scale"], state["ref"], state["epoch"]


l, lb, unit, ref, epoch = lcdm()
d, meta = snapshot_density(Path("q.h5"))
np.testing.assert_allclose(meta["aexp"], epoch["aexp"], rtol=1e-10, atol=0)
rhs = (d-d.mean())*1.5*meta["omega_m"]*meta["aexp"]*meta["gas_mass_code"]
qb, q, _, _ = forces(rhs, ref["a0_code"])
np.testing.assert_allclose(np.sqrt((q*q).sum(0).mean()), ref["logged"], rtol=1e-6, atol=0)
assert l.shape == q.shape == (3, 256, 256, 256)
del d, rhs
sites = dict(np.load("sites.npz", allow_pickle=False))
assert {k:len(v) for k,v in sites.items()} == dict(q=54,l=13610,random=8192)
np.testing.assert_array_equal(sites["q"], epoch["sites_xyz"])
with open("pilot.tsv") as stream:
    pilots = list(csv.DictReader(stream, delimiter="\t"))
sites["pilot"] = np.array([[int(row["i"+a]) for a in "xyz"] for row in pilots])
with open("sites.tsv") as stream:
    checks = {(row["site"], int(row["radius"])):row for row in csv.DictReader(stream, delimiter="\t")}

rows = []
support = []


def distinct_pairs(a,b,tol):
    """Maximum count with distinct cells on each side, ignoring location."""
    i = j = count = 0
    a, b = np.sort(a), np.sort(b)
    while i<len(a) and j<len(b):
        if abs(a[i]-b[j]) <= tol:
            count += 1
            i += 1
            j += 1
        elif a[i] < b[j]:
            i += 1
        else:
            j += 1
    return count


assert distinct_pairs([1,2,3],[4,1.04,1.97],.05)==2

for radius in (2,4):
    off = np.indices((2*radius+1,)*3).reshape(3,-1)-radius
    off = off[:, (off**2).sum(0)<=radius**2]
    assert off.shape[1] == {2:33,4:257}[radius]
    # Positive under isotropic inward compression. Exclude the central point
    # from the radial average. Keep it in the RMS for the earlier pilot check.
    use = np.any(off!=0,axis=0)
    direction = off[:,use]/np.linalg.norm(off[:,use],axis=0)
    for key, xyz in sites.items():
        result = []
        for first in range(0,len(xyz),512):
            indices = (slice(None),)+tuple((xyz[first:first+512].T[:,:,None]+off[:,None,:])%256)
            u,v = (a[indices]*unit for a in (q,l))
            u -= u.mean(2,keepdims=True)
            v -= v.mean(2,keepdims=True)
            qu, lu = (np.sqrt((a*a).sum(0).mean(1)) for a in (u,v))
            cos = (u*v).sum(0).mean(1)/(qu*lu)
            iq, il = (-(a[:,:,use]*direction[:,None,:]).sum(0).mean(1) for a in (u,v))
            def gas_rms(g):
                local = g[indices]*unit
                local -= local.mean(2,keepdims=True)
                return np.sqrt((local*local).sum(0).mean(1))
            result.append(np.column_stack((qu,lu,cos,iq,il,gas_rms(qb),gas_rms(lb))))
        z = np.vstack(result)
        assert np.isfinite(z).all() and max(abs(z[:,2]))<=1+1e-12
        if key=="pilot":
            for pilot, row in zip(pilots,z,strict=True):
                check = checks[pilot["sample_signs"],radius]
                np.testing.assert_allclose(row[:2],[float(check[k+"_total_m_s2"]) for k in ("q","lcdm")],
                                           rtol=1e-9,atol=0)
                np.testing.assert_allclose(row[5:],[float(check[k+"_gas_m_s2"]) for k in ("q","lcdm")],
                                           rtol=1e-9,atol=0)
            continue
        qu, lu, cos, iq, il, bq, bl = z.T
        assert min(bq)>0 and min(bl)>0
        for tol in (.05,.1,.2):
            a, b = np.log10(bq), np.log10(bl)
            same = int(np.sum(abs(a-b)<=tol))
            bound = distinct_pairs(a,b,tol)
            assert same<=bound<=len(xyz)
            support.append([key,radius,len(xyz),tol,same,bound,*np.percentile(bq,[5,50,95]),
                            *np.percentile(bl,[5,50,95]),np.median(qu/bq),np.median(lu/bl)])
        rows.append([key,radius,len(xyz),*np.percentile(qu/lu,[10,50,90]),np.median(cos),
                     np.median(iq),np.median(il),sum(iq>0),sum(il>0),sum(iq*il<0)])
with open("groups.tsv","x") as stream:
    w = csv.writer(stream, delimiter="\t", lineterminator="\n")
    w.writerow("selection radius n ratio10 ratio50 ratio90 median_cos median_q_inward_ms2 median_l_inward_ms2 q_inward l_inward opposite".split())
    w.writerows(rows)
with open("support.tsv","x") as stream:
    w = csv.writer(stream, delimiter="\t", lineterminator="\n")
    w.writerow("selection radius n tolerance_dex same_position max_pairs q05 q50 q95 l05 l50 l95 median_q_boost median_l_boost".split())
    w.writerows(support)
