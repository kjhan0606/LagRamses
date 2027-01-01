"""Count contracting apertures over the whole z~9 parent, without selecting density maxima."""
import csv
import json
from pathlib import Path
import sys

import numpy as np
from scipy.fft import rfftn, irfftn

from g434_matched_density import grafic_density
from g451_box_expansion import census, selftest
from peak_z9_flow import N, read_mesh, sample
from peak_z9_peaks import EPOCH, locate, sphere


def environment(key):
    # Same long-wave band as the archived gas spectra. Use the actual IC, not the final gas.
    field, info = grafic_density(Path(key, "ic8/ic_deltab"))
    np.testing.assert_allclose([info["aexp"], info["cell_mpc"]*N*info["h0"]/100], [.01,100],
                               rtol=2e-6, atol=0)
    modes = rfftn(field)
    j2 = np.minimum(np.arange(N), N-np.arange(N))**2
    k2 = j2[:,None,None]+j2[None,:,None]+j2[None,None,:N//2+1]
    modes[(k2==0)|(k2>=16)] = 0.
    long = irfftn(modes,overwrite_x=True)
    with open("modes.csv") as stream:
        ref, = (r for r in csv.DictReader(stream) if r["model"]==("q" if key in ("n", "coarse", "half") else key)
                and r["field"]=="delta" and r["epoch"]=="0" and (r["n_min"],r["n_stop"])==("1","4"))
    assert int(ref["modes"]) == 250
    np.testing.assert_allclose(long.std(),float(ref["rms"]),rtol=2e-9,atol=0)
    return long


def translated_counts(a, b):
    """Count common centres when shifting b relative to a by each periodic lattice vector."""
    assert a.shape == b.shape and a.dtype == b.dtype == np.dtype(bool)
    x = irfftn(rfftn(a).conj()*rfftn(b),s=a.shape,overwrite_x=True)
    nearest = np.rint(x)
    assert np.max(np.abs(x-nearest)) < 1.e-5
    counts = nearest.astype(np.int32)
    assert counts.min()>=0 and counts.max()<=min(a.sum(),b.sum())
    assert int(counts.sum()) == int(a.sum())*int(b.sum())
    for shift in [(0,0,0),(1,-1,2),(-3,2,1)]:
        assert counts[shift] == np.count_nonzero(a & np.roll(b,tuple(-s for s in shift),axis=(0,1,2)))
    return counts


def association(flag, high):
    n = int(flag.sum())
    if not n:
        return None
    translated = translated_counts(flag,high)
    at_zero = int(translated[0,0,0])
    other = translated.ravel()[1:]
    return dict(overlap=at_zero, fraction_in_upper_decile=at_zero/n,
                expected_under_translation=n*float(high.mean()),
                shifted_95_counts=np.quantile(other,[.025,.975],method="nearest").tolist(),
                nonzero_shifts_at_least_observed=int(np.count_nonzero(other>=at_zero)),
                nonzero_shifts=len(other))


def aperture(key, cube, meta, r, prior):
    field = np.moveaxis(cube[...,:4],-1,0)
    rho, rate = census(field,meta["proper_cell_mpc"],meta["hubble_kms_mpc"],offsets=sphere(r))
    assert np.isfinite(rate).all()
    # Compare to direct sums at wraps, extrema, the closest point to zero and random positions.
    probe = [np.unravel_index(i,rate.shape) for i in (rate.argmin(),rate.argmax(),abs(rate).argmin(),rho.argmax())]
    pts = np.vstack(([0,0,0],[N-1]*3,probe,np.random.default_rng(451+r).integers(N,size=(128,3))))
    y = sample(cube,meta,pts,r)
    idx = tuple(pts.T)
    np.testing.assert_allclose(rho[idx],y[:,0]+1,rtol=5e-10,atol=2e-11)
    np.testing.assert_allclose(rate[idx],1-y[:,1],rtol=5e-10,atol=2e-10)
    if key in ("q", "l", "failed"):
        for src in (("q","failed") if key=="failed" else ("q","l")):
            xyz = tuple(prior[src+"_xyz"].T)
            ref = prior[src+"_at_"+key][r//2-1]
            np.testing.assert_allclose(rho[xyz],ref[:,0],rtol=5e-10,atol=2e-11)
            np.testing.assert_allclose(rate[xyz],1-ref[:,1],rtol=5e-10,atol=2e-10)
    near = abs(rate)<1.e-8
    if near.any():
        rate[near] = 1-sample(cube,meta,np.argwhere(near),r)[:,1]
    row = dict(min_D=float(rate.min()),median_D=float(np.median(rate)),
               slower_than_H=int((rate<1).sum()),near_zero_rechecked=int(near.sum()),
               contracting=int((rate<0).sum()),contracting_and_dense=int(((rate<0)&(rho>1)).sum()))
    return rho,rate,row


def analyse(key, prior):
    cube, meta = read_mesh(key,EPOCH)
    long = environment(key)
    cutoff = np.quantile(long,.9)
    high = long>=cutoff
    assert abs(high.mean()-.1)<1.e-6
    rows = dict(meta=meta,initial_rms=float(long.std()),initial_p90=float(cutoff),
                initial_upper_decile_count=int(high.sum()))
    rho2,d2,rows["r2"] = aperture(key,cube,meta,2,prior)
    rho4,d4,rows["r4"] = aperture(key,cube,meta,4,prior)
    both = (d2<0)&(d4<0)
    core = both & (rho2>1) & (rho2>rho4)
    rows.update(both=int(both.sum()),fraction_both=float(both.mean()),
                dense_core_both=int(core.sum()),central_mass_fraction=float(cube[...,0][both].sum()/cube[...,0].sum()),
                long_wave_association=association(both,high),core_association=association(core,high))
    for src in "ql":
        xyz = tuple(prior[src+"_xyz"].T)
        rows[src+"_catalogue"] = dict(centres=len(xyz[0]),both=int(both[xyz].sum()),dense_core=int(core[xyz].sum()))
    if key in ("coarse", "half"):
        centres, _ = locate(cube[..., 0])
        xyz = tuple(centres.T)
        rows["density_peaks"] = dict(centres=len(centres), both=int(both[xyz].sum()), dense_core=int(core[xyz].sum()))
    return rows,both,high


def main(timestep=False):
    selftest()
    rng = np.random.default_rng(451)
    a,b = rng.random((2,7,8,9))<.25
    counts = translated_counts(a,b)
    for s in np.ndindex(a.shape):
        assert counts[s]==(a & np.roll(b,tuple(-i for i in s),axis=(0,1,2))).sum()
    assert association(a&False,b) is None
    prior = np.load("catalogue.npz",allow_pickle=False)
    report = dict(centres=N**3,initial_band="1 <= |j| < 4",radii_cells=[2,4])
    keys = ("q", "l", "n") if Path("n").is_dir() else ("q", "l")
    if timestep:
        keys = ("q", "coarse", "half")
    for key in keys:
        print("Evaluating",key,flush=True)
        row,flag,high = analyse(key,prior)
        report[key] = row
        if key=="q":
            q, q_high = flag,high
            assert row["q_catalogue"]==dict(centres=56,both=44,dense_core=44)
        elif timestep:
            np.testing.assert_array_equal(high, q_high)
            report["q_vs_"+key] = dict(shared=int((flag & q).sum()), q_only=int((q & ~flag).sum()),
                                       other_only=int((flag & ~q).sum()))
            if key == "coarse":
                coarse = flag
            else:
                shared = int((coarse & flag).sum())
                union = int((coarse | flag).sum())
                report["coarse_vs_half"] = dict(shared=shared, coarse_only=int((coarse & ~flag).sum()),
                                                half_only=int((flag & ~coarse).sum()), union=union,
                                                shared_fraction=shared / union if union else None,
                                                fraction_change=row["fraction_both"] - report["coarse"]["fraction_both"])
        else:
            if key=="l":
                assert row["l_catalogue"]["centres"]==7649 and row["l_catalogue"]["both"]==0
            else:
                np.testing.assert_array_equal(high,q_high)
            report["q_vs_"+key] = dict(shared=int((flag&q).sum()),q_only=int((q&~flag).sum()),
                                        other_only=int((flag&~q).sum()),neither=int((~flag&~q).sum()),
                                        shared_high=int((high&q_high).sum()))
    Path("volume.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    if sys.argv[1:] not in ([], ["timestep"]):
        raise ValueError("Use the optional timestep argument to compare audited QUMOND runs")
    main(timestep=bool(sys.argv[1:]))
