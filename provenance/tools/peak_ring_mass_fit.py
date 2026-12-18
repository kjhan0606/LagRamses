"""Allow the Newtonian model to move a different mass fraction into the same ring."""
import csv
from scipy.optimize import minimize_scalar
from peak_ring_precision import np, r, e, rr, t, X, project, ring_covariances, PchipInterpolator

with open("mass.tsv", "x") as stream:
    out = csv.writer(stream, delimiter="\t", lineterminator="\n")
    out.writerow("interpolation corr_kpc statistic prior_fractional_width f_best separation_fixed separation_profiled max_raw_gap_kms".split())
    for method in ("linear", "pchip"):
        def interp(v):
            return np.interp(r,rr,v) if method=="linear" else PchipInterpolator(rr,v)(r)
        target = interp(t["ring_Q"])
        slope = (t["ring_N"]**2-t["smooth_N"]**2)/.05
        def model(f):
            return interp(np.sqrt(t["smooth_Q"]**2+f*slope))
        np.testing.assert_allclose(model(0), interp(t["smooth_Q"]), atol=1e-10, rtol=0)
        for length, cov in ring_covariances(r, e).items():
            L = np.linalg.cholesky(cov)
            J = 2/(np.log(10)*target)
            C = J[:,None]*cov*J[None,:]
            for mode in ("speed","shape"):
                def distance(f):
                    v = model(f)
                    if mode == "speed":
                        return np.linalg.norm(np.linalg.solve(L, target-v))
                    return project(2*np.log10(target/v), C, X)
                old = np.genfromtxt("precision.tsv", delimiter="\t", names=True, dtype=None, encoding="utf8")
                row, = old[(old["scenario"]=="ring_vs_fixed")&(old["interpolation"]==method)&(old["corr_kpc"]==length)]
                base = distance(.05)
                np.testing.assert_allclose(base,row["raw_distance" if mode=="speed" else "local_distance"],rtol=1e-10)
                for width in (.02, .05, .1, .2, np.inf):
                    def objective(f):
                        return distance(f)**2+((f-.05)/(.05*width))**2
                    fit = minimize_scalar(objective, bounds=(0,.1), method="bounded", options={"xatol":1e-12})
                    assert fit.success and fit.fun <= base**2+1e-12
                    assert min(objective(f) for f in np.linspace(0,.1,201)) >= fit.fun-1e-10
                    out.writerow([method, length, mode, width, fit.x, base, np.sqrt(fit.fun),
                                  np.max(abs(target-model(fit.x)))])
