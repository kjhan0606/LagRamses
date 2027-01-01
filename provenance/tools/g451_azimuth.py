"""Compare G451 acceleration samples at the same angle, centre and proper radius."""
from concurrent.futures import ProcessPoolExecutor
import csv
import json
from pathlib import Path
import sys

import numpy as np

from g451_force_clock_check import collect
from g451_force_points import frame_directions

RADII = np.array([.25, .5, 1., 2., 4., 8.])
N = 64


def read(path):
    return json.loads(Path(path).read_text())


def check_leaves(points, addresses):
    """The AMR key is the parent grid address followed by three child bits."""
    levels, keys = addresses.T
    if (points.shape != (len(keys), 3) or not np.isfinite(points).all()
            or (levels < 8).any() or (levels > 20).any()
            or (points < 0.).any() or (points >= 1.).any()):
        raise ValueError("Invalid AMR samples")
    n = 2**(levels-1)
    cell = np.floor(points*(2*n[:, None])).astype(np.int64)
    x, y, z = (cell//2).T
    actual = 8*((x*n+y)*n+z) + (cell % 2) @ np.array([1, 2, 4])
    if not np.array_equal(keys, actual):
        raise ValueError("Ray does not lie in the recorded AMR leaf")


def directions(meta, name, keys):
    frame = meta["frames"][name]
    np.testing.assert_array_equal([r["r_kpc"] for r in frame["rings"]], RADII)
    assert meta["azimuths"] == N and meta["force_si"] > 0
    e, _ = frame_directions(frame, N)
    np.testing.assert_allclose(e[:N//2], -e[N//2:], atol=1.e-14, rtol=0.)
    centre = frame["xyz_box"]
    pos = np.minimum((centre+(RADII[:, None, None]*e).reshape(-1,3)/meta["box_kpc"]) % 1.,
                     np.nextafter(1., 0.))
    index = np.asarray(frame["index"])
    if (index < 0).any() or (index >= len(keys)).any():
        raise ValueError("Bad frame index")
    check_leaves(np.vstack((centre,pos)), keys[index])
    return e, index


def inward(values, scale, e, index):
    g = values[index, :3]
    if not np.isfinite(g).all():
        raise ValueError("Nonfinite gravity")
    return -((g[1:]-g[0]).reshape(-1, len(e), 3)*scale*e).sum(axis=2)


def diameters(delta):
    """The two opposite projections cancel a constant reference acceleration."""
    x = np.asarray(delta)
    if x.ndim != 1 or not len(x) or len(x) % 2 or not np.isfinite(x).all():
        raise ValueError("Expected a complete set of antipodal rays")
    a, b = np.split(x, 2)
    return (a+b)/2


def describe(x):
    return dict(minimum=float(x.min()), median=float(np.median(x)), maximum=float(x.max()),
                positive=int((x>0).sum()), negative=int((x<0).sum()), zero=int((x==0).sum()))


def contrast(left, right, bg):
    """Compute the directional difference before taking its median."""
    if left.shape != right.shape or not np.isfinite(bg):
        raise ValueError("Incompatible ring geometry or expansion")
    d = left-right
    line = diameters(d)
    return dict(difference_of_medians=float(np.median(left)-np.median(right)),
                rays=describe(d), diameters=describe(line), proper_rays=describe(d+bg),
                proper_diameters=describe(line+bg))


def validate(field, ref):
    np.testing.assert_allclose(np.median(field), ref["peculiar_m_s2"], rtol=1.e-10, atol=1.e-26)
    assert (field <= 0.).sum() == ref["nonpositive_peculiar_samples"]


def run(low, high, qroot):
    data = read(qroot/"comparison.json")
    lm, qm = read(low/"geometry.json"), read(qroot/"geometry.json")
    assert lm == read(high/"geometry.json") == read(qroot/"lcdm_geometry.json")
    assert (lm["step"], qm["step"]) == (572, 480)
    np.testing.assert_allclose([lm["a"],qm["a"]],data["aexp"],rtol=1.e-13,atol=0)
    assert lm["box_kpc"] == qm["box_kpc"]
    with ProcessPoolExecutor(max_workers=2) as pool:
        a, b = [pool.submit(collect, path, lm, ranks) for path,ranks in ((low,8),(high,32))]
        saved, low_g, dt, lkeys = a.result()
        other, high_g, dt32, keys32 = b.result()
    for x,y in ((saved,other),(dt,dt32),(lkeys,keys32)):
        np.testing.assert_array_equal(x,y)
    qvalues = np.load(qroot/"checkpoint_sample.npy", allow_pickle=False)
    qkeys = np.loadtxt(qroot/"clock_cells.txt",dtype=np.int64,skiprows=1)
    epoch,n = map(int,(qroot/"clock_cells.txt").read_text().splitlines()[0].split())
    assert epoch == qm["step"] and qvalues.shape == (n,8) and qkeys.shape == (n,2)
    result = dict(redshift=data["redshift"], rays=N, units="m s^-2", rows=[])
    with open("angles.csv","x",newline="") as stream:
        table = csv.writer(stream,lineterminator="\n")
        table.writerow("peak radius_kpc azimuth_index l_saved l8 l32 q_common delta_peculiar delta_proper".split())
        for peak, label in (("l","tag"), ("q","partner_full")):
            name = peak+"_common"
            entry = data["peaks"][peak]
            assert lm["frames"][label]["xyz_box"] == qm["frames"][name]["xyz_box"] == entry["centre_box"]
            e, il = directions(lm,label,lkeys)
            eq, iq = directions(qm,name,qkeys)
            np.testing.assert_array_equal(e,eq)
            old, l8, l32 = [inward(v,lm["force_si"],e,il) for v in (saved,low_g,high_g)]
            q = inward(qvalues,qm["force_si"],eq,iq)
            for i,(r,ref) in enumerate(zip(RADII,entry["rings"],strict=True)):
                assert r == ref["radius_kpc"]
                for f,k in ((old,"lcdm_saved"),(l8,"lcdm_refreshed"),(q,"qumond_common_plane")):
                    validate(f[i],ref[k])
                jl,jq = [ix[1:].reshape(-1,N)[i] for ix in (il,iq)]
                assert len(set(jl)) == ref["l_cells"] and len(set(jq)) == ref["q_cells"]
                widest = lm["box_kpc"]/2**min(lkeys[jl,0].min(),qkeys[jq,0].min())
                resolved = bool(il[0] not in jl and iq[0] not in jq and r >= 2*widest)
                assert resolved == ref["passes_two_cell_cut"]
                bg = float((data["expansion"]["l"][1]-data["expansion"]["q"][1])*r)
                d = l8[i]-q[i]
                rec = contrast(l8[i],q[i],bg)
                np.testing.assert_allclose(rec["difference_of_medians"],ref["lcdm_minus_qumond_peculiar_m_s2"],
                                           rtol=1.e-10,atol=1.e-26)
                rec.update(peak=peak,radius_kpc=float(r),resolved=resolved,background_difference=bg,
                           distinct_leaf_pairs=len(set(zip(jl,jq,strict=True))),
                           max_abs_rank_change=float(np.abs(l8[i]-l32[i]).max()),
                           rank_sign_changes=int((np.sign(d)!=np.sign(l32[i]-q[i])).sum()),
                           refresh_sign_changes=int((np.sign(d)!=np.sign(old[i]-q[i])).sum()))
                result["rows"].append(rec)
                for j in range(N):
                    table.writerow((peak,r,j,old[i,j],l8[i,j],l32[i,j],q[i,j],d[j],d[j]+bg))
    return result


if __name__ == "__main__":
    assert __debug__
    print(json.dumps(run(*map(Path,sys.argv[1:])),indent=2,allow_nan=False))
