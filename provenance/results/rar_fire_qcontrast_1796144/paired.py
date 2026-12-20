"""What survives removing the constant and linear terms of a projected rotation profile?"""
from scipy.special import ndtr
import csv
import json
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, ".")
import forecast as fc
from mixture import signals
from shape import controls, write

TRUTHS = ("Q", "NFW", "m11q")
SETS = ("frozen", "local")


def main():
    prior = fc.PRIORS[0]
    z = np.load("observed.npz",allow_pickle=False)
    common, orig = signals(z)
    covs, windows = controls(z)
    src, stars, gas, field, response, _, _ = fc.setup()
    donors = fc.halo_inputs()
    draws = np.load("draws.npz", allow_pickle=False)
    order = json.loads(Path("contract.json").read_text())["candidate_order"]
    tag = f"candidate{order.index(fc.NAME)}_{prior}_"
    rng = np.random.default_rng(fc.SEED)
    sigma = rng.choice(fc.ins.SIGMAS,4096)
    delta = rng.normal(0.,5.,4096)
    # Append the same signal before spectral truncation. Beam, map,
    # pressure treatment and sky geometry stay fixed.
    project = fc.project
    def compare_projection(field, response, speed2, sigma, delta, pressure):
        measured = project(field, response, speed2, sigma, delta, pressure)
        v2 = speed2 + (sigma[:,None]**2*field["slope"] if pressure else 0.)
        linear = (np.sqrt(np.maximum(0.,v2))*field["cosine"]*np.sqrt(1-field["q"]**2)
                  +delta[:,None]) @ field["adjoint"].T
        return (*measured,linear)
    fc.project = compare_projection
    try:
        series, support = fc.forecasts(src,stars,gas,field,response,
               {"m11q":donors["m11q"]},draws,tag,prior,sigma,delta)
    finally:
        fc.project = project
    pred = {("Q" if k=="QUMOND" else k):vals[0] for (k,p),vals in series.items() if p}
    for k,p in zip(("Q","NFW"),orig[:2],strict=True):
        np.testing.assert_allclose(pred[k][common],p,rtol=0,atol=1.e-9)
    split = json.loads(Path("split.json").read_text())
    tests = {k:np.array(split[prior+"_"+k]["test"]) for k in SETS}
    refs = {k:np.array(split[prior+"_"+k]["ref"]) for k in SETS}
    test = np.intersect1d(*tests.values())
    assert len(test)==754 and support["m11q"][test].all()
    for r in refs.values():
        assert not np.intersect1d(test,r).size
    previous = json.loads(Path("previous.json").read_text())
    np.testing.assert_array_equal(test, previous["indices"])
    radius = field["radius"]/field["beam"]
    adj = field["adjoint"]
    projected = field["cosine"]*np.sqrt(1-field["q"]**2)
    basis = np.array([projected,projected*radius])
    design = adj@basis.T
    direct = np.column_stack([(field["weights"]*field["convolve_emission"](u)).sum((1,2))
                               for u in basis])
    np.testing.assert_allclose(design,direct,atol=1.e-10)
    assert np.linalg.matrix_rank(design)==2
    w = np.cross(*design.T)
    w /= w[1]
    np.testing.assert_allclose(w@design,0.,atol=1.e-12)
    raw = np.array([-.5,1.,-.5])
    kernel = (w@adj)*projected
    np.testing.assert_allclose([kernel.sum(),kernel@radius],0.,atol=1.e-12)
    edges = np.arange(0.,5.01,.125)
    assert radius.min()>=0 and radius.max()<5.
    write("kernel.csv",[dict(radius_lo=l,radius_hi=h,
                             response=kernel[(radius>=l)&(radius<h)].sum())
                        for l,h in zip(edges[:-1],edges[1:],strict=True)])
    rows, amp, info = [],[],dict(weights=w.tolist(),response=design.tolist(),
                           raw_leakage=(raw@design).tolist(),test_count=len(test))
    for pressure in (True,False):
        q,_,_,ideal = series["QUMOND",pressure]
        for alt in ("NFW","m11q"):
            halo,_,_,other = series[alt,pressure]
            diff = (q-halo)[test]
            full_band = (ideal-other)[test]
            dv = diff@w
            amp.append(dict(halo=alt,pressure=int(pressure),
                       median_signed=np.median(dv),median_abs=np.median(abs(dv)),
                       p95_abs=np.percentile(abs(dv),95),positive=(dv>0).mean(),
                       raw_abs=np.median(abs(diff@raw)),p95_channel=np.percentile(abs((diff-full_band)@w),95),
                       max_channel=abs((diff-full_band)@w).max()))
            for name,errors in windows.items():
                c = np.mean([a for t,a in covs.items() if t!=name],axis=0)
                L = np.linalg.cholesky(c)
                white = np.linalg.solve(L,diff.T)
                full = np.linalg.norm(white,axis=0)
                scale = np.sqrt(w@c@w)
                local = abs(dv)/scale
                # Independent least-squares residual after removing both templates.
                B = np.linalg.solve(L,design)
                beta = np.linalg.lstsq(B,white,rcond=None)[0]
                np.testing.assert_allclose(local,np.linalg.norm(white-B@beta,axis=0),atol=1.e-11)
                assert full.min()>0 and np.all(local<=full+1.e-10)
                # With equal priors, known sign and exact draw, the equal-covariance
                # Gaussian success probability is Phi(d/2). Also use withheld noise
                # windows directly with the same decision axis and midpoint.
                def score(axis):
                    distance = np.sum(diff*axis,axis=1)
                    proj = axis@errors.T
                    threshold = .5*distance[:,None]
                    return .5 + .5*np.mean(abs(proj)<threshold) + .25*np.mean((abs(proj)==threshold)&(threshold>0))
                all_axis = np.linalg.solve(c,diff.T).T
                rows.append(dict(field=name,halo=alt,pressure=int(pressure),
                     sigma=scale,held_rms=np.mean((errors@w)**2)**.5,windows=len(errors),
                     local_median=np.median(local),local_p95=np.percentile(local,95),
                     full_median=np.median(full),ratio_squared_median=np.median((local/full)**2),
                     full_gauss=ndtr(full/2).mean(),local_gauss=ndtr(local/2).mean(),
                     full_sky=score(all_axis),local_sky=score(np.sign(dv[:,None])*w)))
    write("contrast.csv",amp)
    write("separation.csv",rows)
    Path("design.json").write_text(json.dumps(info,indent=2,allow_nan=False)+"\n")
    print("J124433_CONTRAST_VERIFIED",len(rows))


if __name__=="__main__":
    main()
